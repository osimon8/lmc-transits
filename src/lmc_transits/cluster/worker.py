"""Worker node: pulls tasks from the coordinator and runs them in local processes.

Run on any machine that can reach the coordinator (orion over Tailscale):

    lmc worker --coordinator http://100.115.244.62:8770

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

from ..version import code_version
from .client import Coordinator, Unavailable
from .tasks import HANDLERS

EXIT_UPDATE = 75   # exit code asking the wrapper script to reinstall and restart
EXIT_PARKED = 3    # drained/stopped from the dashboard or `lmc node`: service managers must not restart
                   # us (the systemd units set RestartPreventExitStatus=3); start the service to rejoin
LOG_PREFIX = "[worker]"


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
    try:
        res = resolve(task["kind"])(task["payload"], ctx)
    except Exception as e:
        rec = {"task_id": tid, "error": traceback.format_exc(), "retryable": not isinstance(e, PermanentError)}
        _atomic_write(Path(outbox) / f"{tid}.fail.json", json.dumps(rec).encode())
        return tid, False
    runtime = time.time() - t0
    tmp = Path(outbox) / f"{tid}.zip.tmp"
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
    os.replace(tmp, Path(outbox) / f"{tid}.zip")
    return tid, True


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


# ---------------------------------------------------------------- worker main

class Worker:
    def __init__(self, coordinator_url, slots=None, gpu="auto", cache_dir=None, name=None,
                 kinds=None, exit_when_idle=None, auto_update=False, claim_interval=2.0):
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
                "cache_gb": round(dir_size(self.cache_dir) / 2**30, 2) if time.time() % 600 < 30 else None,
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
                    log(f"coordinator runs {r['code_version']}, we run {code_version()}: draining to update")
                    self.draining = True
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
                if self.draining and not self.running:
                    break
                free_cpu = self.n_cpu - sum(1 for _, _, g in self.running.values() if g is None)
                busy_gpu = {g for _, _, g in self.running.values() if g is not None}
                free_gpu = [i for i in range(self.n_gpu) if i not in busy_gpu]
                if not self.draining and (free_cpu > 0 or free_gpu):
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
            except Exception:   # the child process died (OOM, segfault): record a retryable failure
                ok = False
                rec = {"task_id": tid, "error": traceback.format_exc(), "retryable": True}
                _atomic_write(self.outbox / f"{tid}.fail.json", json.dumps(rec).encode())
            if ok:
                self.done += 1
                log(f"finished {task['kind']} {tid}")
            else:
                self.failed += 1
                log(f"FAILED {task['kind']} {tid}")
        if finished:
            self.flush_outbox()


def main(args):
    w = Worker(args.coordinator, slots=args.slots, gpu=args.gpu, cache_dir=args.cache_dir, name=args.name,
               kinds=args.kinds.split(",") if args.kinds else None, exit_when_idle=args.exit_when_idle,
               auto_update=args.auto_update)
    return w.run()

