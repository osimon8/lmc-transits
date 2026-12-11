"""Worker node: pulls tasks from the coordinator and runs them in local processes.

Run on any machine that can reach the coordinator (orion over Tailscale):

    lmc worker --coordinator http://<coordinator-host>:8770

Resilience:
- Results are written to a local *outbox* before upload and deleted only after the
  coordinator accepts them, so a coordinator outage or worker restart never loses
  finished work.
- Leases are kept alive by a heartbeat thread; if this worker dies, the coordinator
  requeues its tasks.
- Ctrl-C / SIGTERM once: drain (finish running tasks, upload, exit). Twice: give running
  tasks back to the queue and exit immediately.
"""

from __future__ import annotations

import errno
import json
import multiprocessing as mp
import os
import platform
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
import traceback
import zipfile
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path

import psutil

from ..version import code_version
from .client import Coordinator, Unavailable
from .tasks import HANDLERS

EXIT_UPDATE = 75   # exit code asking the wrapper script to reinstall and restart
EXIT_PARKED = 3    # drained/stopped from the dashboard or `lmc node`: service managers must not restart
                   # us (the systemd units set RestartPreventExitStatus=3); start the service to rejoin
LOG_PREFIX = "[worker]"

# Wall-clock limit per task. A network read with no timeout (astroquery's MAST portal) once
# held every slot on orion for 6+ hours while the heartbeat kept the leases alive. Overridable
# per job (config "task_timeout_s") or for all kinds with LMC_TASK_TIMEOUT_S.
TASK_TIMEOUT_S = {"tess_inventory": 1200.0, "sleep": None}
DEFAULT_TASK_TIMEOUT_S = float(os.environ.get("LMC_TASK_TIMEOUT_S", 3600))


class TaskTimeout(BaseException):
    """BaseException, so handlers' per-star `except Exception` can't swallow it."""


def task_timeout(kind, job_config):
    t = (job_config or {}).get("task_timeout_s")
    if t is None:
        t = TASK_TIMEOUT_S.get(kind, DEFAULT_TASK_TIMEOUT_S)
    return float(t) if t else None


def _on_alarm(signum, frame):
    raise TaskTimeout("task exceeded its wall-clock limit")


def log(*a):
    print(time.strftime("%H:%M:%S"), LOG_PREFIX, *a, flush=True)


# ---------------------------------------------------------------- hardware

def detect_gpus():
    """Names of usable NVIDIA GPUs (needs nvidia-smi and CuPy)."""
    import importlib.util
    if importlib.util.find_spec("cupy") is None or shutil.which("nvidia-smi") is None:
        return []
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                             capture_output=True, text=True, timeout=10).stdout
        names = [x.strip() for x in out.splitlines() if x.strip()]
    except (OSError, subprocess.SubprocessError):
        return []
    if not names:
        return []
    # Compile and run the search kernel once, in a separate process, before offering GPU
    # slots: a GPU that can't compile it (e.g. CuPy without CUDA headers) would otherwise
    # fail every GPU task it claims.
    try:
        r = subprocess.run([sys.executable, "-c", "from lmc_transits.detect.gpu import self_test; self_test()"],
                           capture_output=True, text=True, timeout=300)
    except (OSError, subprocess.SubprocessError) as e:
        log(f"GPU self-test could not run ({e}); using CPU only")
        return []
    if r.returncode != 0:
        err = (r.stderr.strip().splitlines() or ["?"])[-1]
        log(f"GPU self-test failed, using CPU only: {err[:200]}")
        return []
    return names


def gpu_stats():
    if shutil.which("nvidia-smi") is None:
        return None
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=utilization.gpu,memory.used,memory.total,temperature.gpu",
                              "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10).stdout
        u, mu, mt, temp = [float(x) for x in out.splitlines()[0].split(",")]
        return {"util": u, "mem_used_mb": mu, "mem_total_mb": mt, "temp_c": temp}
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None


def dir_size(p):
    total = 0
    for root, _, files in os.walk(p):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


class DiskGuard:
    """Keeps the worker's download cache within limits.

    - ``max_gb``: the cache (light curves, TESScut cutouts, simulated data) is trimmed back to
      this size by deleting the least recently used files. 0 keeps nothing beyond the tasks
      in flight.
    - ``min_free_gb``: if the disk holding the cache has less free space than this, cache
      files are deleted first; if that is not enough, the worker stops claiming tasks until
      space is back.

    The outbox (finished results waiting to upload) is never touched. Files in use can't be
    deleted on Windows and are skipped. Cached files count as "used" when a task reads them
    (halo/tess.py refreshes their modification time on a cache hit).
    """

    SKIP = ("outbox",)

    def __init__(self, cache_dir, max_gb=20.0, min_free_gb=10.0):
        self.cache_dir = Path(cache_dir)
        self.max_bytes = max(0.0, float(max_gb)) * 2**30
        self.min_free = max(0.0, float(min_free_gb)) * 2**30
        self.low = False          # True while free space is below min_free even after eviction
        self.last_size = 0

    def free_bytes(self):
        try:
            return shutil.disk_usage(self.cache_dir).free
        except OSError:
            return float("inf")

    def _files(self):
        out = []
        for root, dirs, files in os.walk(self.cache_dir):
            if Path(root) == self.cache_dir:
                dirs[:] = [d for d in dirs if d not in self.SKIP]
            dirs[:] = [d for d in dirs if not d.startswith(".")]
            for f in files:
                if f.endswith((".part", ".lock")):
                    continue
                fp = os.path.join(root, f)
                try:
                    st = os.stat(fp)
                except OSError:
                    continue
                out.append((st.st_mtime, st.st_size, fp))
        return out

    def enforce(self):
        """Trim the cache; returns bytes deleted. Sets ``self.low``."""
        files = self._files()
        size = sum(f[1] for f in files)
        free = self.free_bytes()
        need = max(size - self.max_bytes * 0.9 if size > self.max_bytes else 0.0,
                   (self.min_free + 2**30) - free if free < self.min_free else 0.0)
        freed = 0
        if need > 0:
            for _, sz, fp in sorted(files):              # oldest first
                if freed >= need:
                    break
                try:
                    os.remove(fp)
                    freed += sz
                except OSError:                            # in use (Windows) or already gone
                    pass
            if freed:
                log(f"disk: freed {freed / 2**30:.2f} GB of cache (cache {size / 2**30:.1f} GB, "
                    f"limit {self.max_bytes / 2**30:.0f} GB; free {free / 2**30:.1f} GB, minimum {self.min_free / 2**30:.0f} GB)")
        self.last_size = size - freed
        low = self.free_bytes() < self.min_free
        if low != self.low:
            log(f"disk: free space {'below' if low else 'back above'} {self.min_free / 2**30:.0f} GB: "
                f"{'not taking new tasks' if low else 'taking tasks again'}")
        self.low = low
        return freed


# ---------------------------------------------------------------- task execution (child process)

def _child_init(gpu_index):
    # One numba / BLAS thread per process: parallelism comes from running many tasks.
    for v in ("NUMBA_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[v] = "1"
    if gpu_index is not None:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu_index)
    signal.signal(signal.SIGINT, signal.SIG_IGN)   # the parent handles Ctrl-C


def run_task(task, cache_dir, outbox, coord_url, token, job_config):
    """Run one task and write its result bundle (or failure record) into the outbox."""
    import pyarrow.parquet as pq

    from .tasks import PermanentError, TaskContext, resolve
    tid = task["id"]
    t0 = time.time()
    ctx = TaskContext(task_id=tid, job_id=task["job_id"], job_config=job_config,
                      cache_dir=Path(cache_dir), gpu=bool(task.get("gpu")),
                      coordinator=Coordinator(coord_url, token))
    limit = task_timeout(task["kind"], job_config)
    alarm = bool(limit) and hasattr(signal, "SIGALRM")
    if alarm:                          # raises TaskTimeout in this process, even inside a blocked recv()
        signal.signal(signal.SIGALRM, _on_alarm)
        signal.setitimer(signal.ITIMER_REAL, limit)
    elif limit:                        # Windows: no SIGALRM; a hung task kills its process (the pool is replaced)
        timer = threading.Timer(limit, os._exit, args=(70,))
        timer.daemon = True
        timer.start()
    try:
        res = resolve(task["kind"])(task["payload"], ctx)
    except (Exception, TaskTimeout) as e:
        if isinstance(e, OSError) and e.errno == errno.ENOSPC:
            raise                     # not the task's fault: the parent hands it back
        rec = {"task_id": tid, "error": traceback.format_exc(), "retryable": not isinstance(e, PermanentError)}
        _atomic_write(Path(outbox) / f"{tid}.fail.json", json.dumps(rec).encode())
        return tid, False
    finally:
        if alarm:
            signal.setitimer(signal.ITIMER_REAL, 0)
        elif limit:
            timer.cancel()
    runtime = time.time() - t0
    tmp = Path(outbox) / f"{tid}.zip.tmp"
    try:
        _write_bundle(tmp, res, runtime)
    except OSError:
        tmp.unlink(missing_ok=True)
        raise                         # the parent sees it and hands the task back (disk full)
    os.replace(tmp, Path(outbox) / f"{tid}.zip")
    return tid, True


def _write_bundle(tmp, res, runtime):
    import pyarrow.parquet as pq
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as z:
        if res.table is not None:
            import io
            buf = io.BytesIO()
            pq.write_table(res.table, buf, compression="zstd")
            z.writestr("result.parquet", buf.getvalue())
        z.writestr("results.json", json.dumps(res.results, default=_json_default))
        summary = {"runtime_s": runtime, "code_version": code_version(), **res.summary}
        z.writestr("summary.json", json.dumps(summary, default=_json_default))
        for name, data in res.files.items():
            z.writestr(f"files/{name}", data)


def _atomic_write(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _json_default(x):
    import numpy as np
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return None if x != x else float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    return str(x)


class MemoryGuard:
    """Claims only as many new tasks as memory allows: (available - min_free_gb) / task_gb.
    orion (which also runs the coordinator and home-server services) ran out of memory on
    2026-10-18 with 10 slots: swap full, the OOM killer firing from NetworkManager, and
    Tailscale stalling, i.e. dropped connections for everyone using the machine."""

    def __init__(self, min_free_gb=4.0, task_gb=1.0):
        self.min_free = max(0.0, float(min_free_gb)) * 2**30
        self.task = max(0.1, float(task_gb)) * 2**30
        self.low = False

    def allowed(self, want, log=print):
        try:
            avail = psutil.virtual_memory().available
        except Exception:
            return want
        n = int(max(0.0, avail - self.min_free) // self.task)
        low = n < want and n == 0
        if low != self.low:
            log(f"memory: {avail / 2**30:.1f} GB available, reserve {self.min_free / 2**30:.0f} GB: "
                + ("not taking new tasks" if low else "taking tasks again"))
            self.low = low
        return min(want, n)


# Longest an update drain waits for running tasks before handing them back (seconds).
DRAIN_GRACE_S = float(os.environ.get("LMC_DRAIN_GRACE_S", 90))


# ---------------------------------------------------------------- worker main

class Worker:
    def __init__(self, coordinator_url, slots=None, gpu="auto", cache_dir=None, name=None,
                 kinds=None, exit_when_idle=None, auto_update=False, claim_interval=2.0,
                 cache_max_gb=None, min_free_gb=None, min_free_mem_gb=None):
        self.coord = Coordinator(coordinator_url)
        self.hostname = socket.gethostname()
        self.worker_id = f"{self.hostname}-{name}" if name else self.hostname
        self.n_cpu = slots if slots is not None else max(1, (os.cpu_count() or 2) - 1)
        gpus = detect_gpus() if gpu in ("auto", "yes") else []
        if gpu == "yes" and not gpus:
            raise SystemExit("--gpu yes but no usable GPU (need nvidia-smi and cupy)")
        self.gpus = gpus
        self.n_gpu = len(gpus)
        self.cache_dir = Path(cache_dir or os.environ.get("LMC_CACHE_DIR", Path.home() / ".cache" / "lmc-transits"))
        self.outbox = self.cache_dir / "outbox" / self.worker_id
        self.outbox.mkdir(parents=True, exist_ok=True)
        self.disk = DiskGuard(
            self.cache_dir,
            cache_max_gb if cache_max_gb is not None else float(os.environ.get("LMC_CACHE_MAX_GB", 20)),
            min_free_gb if min_free_gb is not None else float(os.environ.get("LMC_MIN_FREE_GB", 10)))
        self.last_disk_check = 0.0
        self.mem = MemoryGuard(
            min_free_mem_gb if min_free_mem_gb is not None else float(os.environ.get("LMC_MIN_FREE_MEM_GB", 4)),
            float(os.environ.get("LMC_TASK_MEM_GB", 1.0)))
        (self.outbox / "rejected").mkdir(exist_ok=True)
        self.kinds = kinds or list(HANDLERS)
        self.exit_when_idle = exit_when_idle
        self.auto_update = auto_update
        self.claim_interval = claim_interval
        self.running = {}          # task_id -> (future, task, gpu_index)
        self.job_configs = {}
        self.draining = False
        self.stop_now = False
        self.exit_code = 0
        self.done = self.failed = 0
        self.last_activity = time.time()
        self.lock = threading.Lock()

    # -- signals
    def _on_signal(self, signum, frame):
        if not self.draining:
            log("draining: finishing running tasks, then exiting (signal again to stop now)")
            self.draining = True
        else:
            log("stopping now: returning running tasks to the queue")
            self.stop_now = True

    def info(self):
        import psutil
        return {"slots": self.n_cpu, "gpu_slots": self.n_gpu, "gpu": ", ".join(self.gpus) or None,
                "cpus": os.cpu_count(), "mem_gb": round(psutil.virtual_memory().total / 2**30, 1),
                "platform": f"{platform.system()} {platform.release()}", "python": platform.python_version(),
                "code_version": code_version(), "kinds": self.kinds, "pid": os.getpid()}

    def stats(self):
        import psutil
        vm = psutil.virtual_memory()
        return {"cpu_percent": psutil.cpu_percent(interval=None), "mem_percent": vm.percent,
                "load": os.getloadavg()[0] if hasattr(os, "getloadavg") else None,
                "running": len(self.running), "done": self.done, "failed": self.failed,
                "draining": self.draining, "outbox": len(list(self.outbox.glob("*.zip"))),
                "cache_gb": round(self.disk.last_size / 2**30, 2),
                "cache_max_gb": round(self.disk.max_bytes / 2**30, 1),
                "disk_free_gb": round(self.disk.free_bytes() / 2**30, 1),
                "disk_low": self.disk.low, "mem_low": self.mem.low,
                "gpu": gpu_stats() if self.n_gpu else None}

    # -- loops
    def heartbeat_loop(self):
        while not self.stop_now:
            try:
                with self.lock:
                    running = list(self.running)
                r = self.coord.heartbeat(self.worker_id, running, self.stats())
                cmd = r.get("command")
                if cmd in ("drain", "stop") and not self.draining:
                    log(f"coordinator requested {cmd}")
                    self.draining = True
                    self.exit_code = EXIT_PARKED
                    if cmd == "stop":
                        self.stop_now = True
                if self.auto_update and r.get("code_version") not in (None, code_version()) and not self.draining:
                    log(f"coordinator runs {r['code_version']}, we run {code_version()}: draining to update "
                        f"(up to {DRAIN_GRACE_S:.0f} s, then running tasks go back to the queue)")
                    self.draining = True
                    self.drain_started = time.time()
                    self.exit_code = EXIT_UPDATE
                for tid in r.get("lost", []):
                    log(f"task {tid} is no longer ours (cancelled or reassigned); its result will be ignored")
            except Unavailable as e:
                log(f"heartbeat failed: {e}")
            except Exception as e:   # never let the heartbeat thread die
                log(f"heartbeat error: {e!r}")
            for _ in range(20):
                if self.stop_now:
                    return
                time.sleep(1)

    def flush_outbox(self):
        """Upload finished bundles and failure records; keep them if the coordinator is down."""
        for p in sorted(self.outbox.glob("*.fail.json")):
            rec = json.loads(p.read_text())
            try:
                self.coord.fail(rec["task_id"], self.worker_id, rec["error"], rec.get("retryable", True))
                p.unlink()
            except Unavailable:
                return
        for p in sorted(self.outbox.glob("*.zip")):
            tid = p.name[:-4]
            try:
                self.coord.complete(tid, self.worker_id, p)
                p.unlink()
            except Unavailable:
                return
            except Exception as e:   # 4xx: the coordinator won't take it; keep for inspection
                log(f"upload of {tid} rejected: {e}")
                p.rename(self.outbox / "rejected" / p.name)

    def _job_config(self, job_id):
        if job_id not in self.job_configs:
            self.job_configs[job_id] = self.coord.job_config(job_id)
        return self.job_configs[job_id]

    def run(self):
        signal.signal(signal.SIGINT, self._on_signal)
        signal.signal(signal.SIGTERM, self._on_signal)
        reg = self.coord.register(self.worker_id, self.hostname, self.info())
        log(f"registered as {self.worker_id}: {self.n_cpu} CPU slots, {self.n_gpu} GPU slots"
            f"{' (' + ', '.join(self.gpus) + ')' if self.gpus else ''}; coordinator {self.coord.url}"
            f" runs {reg.get('code_version')}, we run {code_version()}")
        if self.auto_update and reg.get("code_version") not in (None, code_version()):
            log("code version differs from coordinator: exiting for update")
            return EXIT_UPDATE
        ctx = mp.get_context("spawn")

        def make_pool(gpu_index):
            n = 1 if gpu_index is not None else self.n_cpu
            return ProcessPoolExecutor(n, mp_context=ctx, initializer=_child_init, initargs=(gpu_index,),
                                       max_tasks_per_child=50)
        cpu_pool = make_pool(None) if self.n_cpu else None
        gpu_pools = [make_pool(i) for i in range(self.n_gpu)]
        hb = threading.Thread(target=self.heartbeat_loop, daemon=True)
        hb.start()
        try:
            while not self.stop_now:
                self.flush_outbox()
                self._reap_finished()
                if time.time() - self.last_disk_check > 60:
                    self.last_disk_check = time.time()
                    try:
                        self.disk.enforce()
                    except Exception as e:      # never let housekeeping stop the worker
                        log(f"disk check failed: {e}")
                if self.draining and not self.running:
                    break
                # An update drain waits at most DRAIN_GRACE_S: tasks are idempotent, and one slow
                # task (a several-minute MAST inventory) once kept every slot idle for 11+ min.
                if (self.draining and self.exit_code == EXIT_UPDATE and self.running
                        and time.time() - getattr(self, "drain_started", time.time()) > DRAIN_GRACE_S):
                    log(f"update drain: {len(self.running)} task(s) still running after {DRAIN_GRACE_S:.0f} s: "
                        "returning them to the queue and updating now")
                    self.stop_now = True
                    break
                free_cpu = self.n_cpu - sum(1 for _, _, g in self.running.values() if g is None)
                busy_gpu = {g for _, _, g in self.running.values() if g is not None}
                free_gpu = [i for i in range(self.n_gpu) if i not in busy_gpu]
                free_cpu = self.mem.allowed(free_cpu, log=log) if free_cpu > 0 else free_cpu
                if free_gpu and self.mem.allowed(1, log=lambda *a: None) == 0:
                    free_gpu = []
                if not self.draining and not self.disk.low and (free_cpu > 0 or free_gpu):
                    try:
                        tasks = self.coord.claim(self.worker_id, self.kinds, free_cpu, len(free_gpu))
                    except Unavailable as e:
                        log(f"claim failed: {e}")
                        tasks = []
                    for t in tasks:
                        try:
                            cfg = self._job_config(t["job_id"])
                        except Unavailable:
                            self.coord.release([t["id"]], self.worker_id)
                            continue
                        gi = free_gpu.pop(0) if t["gpu"] and free_gpu else None
                        pool = gpu_pools[gi] if gi is not None else cpu_pool
                        args = (run_task, t, str(self.cache_dir), str(self.outbox), self.coord.url, self.coord.token, cfg)
                        try:
                            fut = pool.submit(*args)
                        except BrokenProcessPool:
                            # A task process died (OOM kill, segfault). The pool's in-flight tasks
                            # come back as retryable failures via _reap_finished; start a new pool.
                            log("a task process died; replacing its process pool")
                            pool.shutdown(wait=False, cancel_futures=True)
                            pool = make_pool(gi)
                            if gi is None:
                                cpu_pool = pool
                            else:
                                gpu_pools[gi] = pool
                            fut = pool.submit(*args)
                        with self.lock:
                            self.running[t["id"]] = (fut, t, gi)
                        log(f"started {t['kind']} {t['id']} (job {t['job_id']}, attempt {t['attempts']}"
                            f"{', GPU' if gi is not None else ''})")
                    if tasks:
                        self.last_activity = time.time()
                if self.running:
                    self.last_activity = time.time()
                if (self.exit_when_idle is not None and not self.running
                        and time.time() - self.last_activity > self.exit_when_idle * 60):
                    log(f"idle for {self.exit_when_idle} min: exiting")
                    break
                time.sleep(self.claim_interval)
        finally:
            if self.stop_now and self.running:
                with self.lock:
                    ids = list(self.running)
                try:
                    self.coord.release(ids, self.worker_id)
                except Unavailable:
                    pass   # their leases will expire and be requeued
                for pool in [cpu_pool, *gpu_pools]:
                    if pool:
                        for p in list(getattr(pool, "_processes", {}).values()):
                            p.terminate()
                        pool.shutdown(wait=False, cancel_futures=True)
            else:
                for pool in [cpu_pool, *gpu_pools]:
                    if pool:
                        pool.shutdown(wait=True)
                self.flush_outbox()
            self.stop_now = True
        log(f"exiting: {self.done} tasks done, {self.failed} failed")
        return self.exit_code

    def _reap_finished(self):
        with self.lock:
            finished = [(tid, v) for tid, v in self.running.items() if v[0].done()]
            for tid, _ in finished:
                del self.running[tid]
        for tid, (fut, task, _) in finished:
            try:
                _, ok = fut.result()
            except OSError as e:
                if e.errno != errno.ENOSPC:
                    ok = self._record_failure(tid)
                else:
                    # Disk full: not the task's fault. Hand it back (no attempt used up), free
                    # cache space, and pause claiming if that's not enough.
                    log(f"disk full while running {tid}: handing it back")
                    try:
                        self.coord.release([tid], self.worker_id)
                    except Exception:
                        pass        # its lease will expire and it will be requeued
                    self.disk.enforce()
                    continue
            except Exception:   # the child process died (OOM, segfault): record a retryable failure
                ok = self._record_failure(tid)
            if ok:
                self.done += 1
                log(f"finished {task['kind']} {tid}")
            else:
                self.failed += 1
                log(f"FAILED {task['kind']} {tid}")
        if finished:
            self.flush_outbox()

    def _record_failure(self, tid):
        """Queue a retryable failure record; if even that can't be written, report it directly."""
        rec = {"task_id": tid, "error": traceback.format_exc(), "retryable": True}
        try:
            _atomic_write(self.outbox / f"{tid}.fail.json", json.dumps(rec).encode())
        except OSError:
            try:
                self.coord.fail(tid, self.worker_id, rec["error"], True)
            except Exception:
                pass        # the lease expires and the task is requeued
        return False


def main(args):
    w = Worker(args.coordinator, slots=args.slots, gpu=args.gpu, cache_dir=args.cache_dir, name=args.name,
               kinds=args.kinds.split(",") if args.kinds else None, exit_when_idle=args.exit_when_idle,
               auto_update=args.auto_update, cache_max_gb=args.cache_max_gb, min_free_gb=args.min_free_gb,
               min_free_mem_gb=getattr(args, "min_free_mem_gb", None))
    return w.run()

