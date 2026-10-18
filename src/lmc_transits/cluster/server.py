"""Coordinator: task queue API for workers, admin API, and the monitoring dashboard.

    lmc coordinator serve            # on orion; state in DATA_DIR/cluster/

Reads (dashboard, GET endpoints) are open to anyone who can reach the port, i.e. the LAN
and the tailnet (UFW blocks everything else). Every write and every worker call needs the
bearer token from ~/.config/lmc-transits/token.
"""

from __future__ import annotations

import io
import json
import os
import re
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zipfile
from pathlib import Path

import pyarrow.dataset as ds
import pyarrow.parquet as pq
from fastapi import Depends, FastAPI, File, Header, HTTPException, Query, Request, UploadFile
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, PlainTextResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from .. import config
from ..version import code_version
from .client import CONFIG_DIR, load_token
from .db import Store
from .tasks import HANDLERS

LEASE_S = float(os.environ.get("LMC_LEASE_S", 600))   # requeue a task if its worker is silent this long
WORKER_ONLINE_S = 90   # dashboard shows a worker offline after this
STATIC = Path(__file__).parent / "static"
DOCS = Path(__file__).resolve().parents[3] / "docs"


def _no_nan(x):
    """NaN/inf -> None, recursively: JSON responses can't carry them (stored results sometimes do)."""
    import math
    if isinstance(x, dict):
        return {k: _no_nan(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_no_nan(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


class SafeJSONResponse(JSONResponse):
    """Default response class: NaN/inf anywhere in a payload become null instead of a 500."""
    def render(self, content) -> bytes:
        return json.dumps(_no_nan(content), ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def payload_summary(kind, payload):
    """One line on what a task works on, for the dashboard ("TIC 123 · accreted · 5 sectors")."""
    try:
        return _payload_summary(kind, json.loads(payload) if isinstance(payload, str) else payload)
    except Exception:
        return ""


def _payload_summary(kind, p):
    if kind == "tess_search":
        st = p.get("stars") or []
        if len(st) == 1:
            s = st[0]
            tm = f" · T={s['Tmag']:.1f}" if isinstance(s.get("Tmag"), (int, float)) else ""
            return f"TIC {s.get('tic')} · {s.get('population', '?')} · {len(s.get('sectors') or [])} sectors{tm}"
        return f"{len(st)} stars"
    if kind == "tess_vet":
        s, c = p.get("star", {}), p.get("cand", {})
        return (f"TIC {s.get('tic')} · P={c.get('period', 0):.4f} d · SNR {c.get('snr', 0):.1f} · known: {c.get('known_status', '?')}"
                f" · {len(p.get('neighbours') or [])} Gaia neighbours")
    if kind == "tess_inventory":
        return f"{len(p.get('stars') or [])} Gaia stars → TIC + TESS light curves"
    if kind == "sim_search":
        return f"{p.get('dataset', '')} objects {p.get('lo', '')}–{p.get('hi', '')}"
    return ", ".join(f"{k}={v}" for k, v in list(p.items())[:3] if not isinstance(v, (list, dict)))
REPO_ROOT = Path(__file__).resolve().parents[3]
SAFE = re.compile(r"^[A-Za-z0-9._-]+$")


class State:
    store: Store
    data_dir: Path
    token: str | None


S = State()


def create_app(data_dir=None, token=None, start_reaper=True):
    S.data_dir = Path(data_dir or config.DATA_DIR)
    S.store = Store(S.data_dir / "cluster" / "coordinator.sqlite")
    S.token = token if token is not None else load_token()
    if not S.token:
        raise SystemExit(f"no token: run `lmc coordinator init` (writes {CONFIG_DIR / 'token'})")
    app = FastAPI(title="lmc-transits coordinator", docs_url="/api/docs", default_response_class=SafeJSONResponse)
    app.add_middleware(GZipMiddleware, minimum_size=2048)
    app.mount("/static", StaticFiles(directory=STATIC), name="static")
    _routes(app)
    if start_reaper:
        threading.Thread(target=_reaper, daemon=True).start()
    S.store.event(f"coordinator started ({code_version()})")
    return app


def _reaper():
    while True:
        try:
            S.store.reap()
        except Exception as e:   # keep reaping even if one pass hits a locked db
            print("reaper:", e, file=sys.stderr)
        time.sleep(max(1.0, min(30.0, LEASE_S / 2)))


def require_token(authorization: str | None = Header(None)):
    if not authorization or not authorization.startswith("Bearer ") or \
            not secrets.compare_digest(authorization[7:].strip(), S.token):
        raise HTTPException(401, "missing or bad token")


def _job_dir(job_id):
    if not SAFE.match(job_id):
        raise HTTPException(400, "bad job id")
    return S.data_dir / "jobs" / job_id


# ---------------------------------------------------------------- request bodies

class Register(BaseModel):
    worker_id: str
    hostname: str
    info: dict


class Heartbeat(BaseModel):
    worker_id: str
    running: list[str] = []
    stats: dict = {}


class Claim(BaseModel):
    worker_id: str
    kinds: list[str]
    n_cpu: int = 1
    n_gpu: int = 0


class Fail(BaseModel):
    worker_id: str
    error: str
    retryable: bool = True


class Release(BaseModel):
    worker_id: str
    task_ids: list[str]


class Submit(BaseModel):
    job_id: str
    kind: str
    payloads: list[dict]
    description: str = ""
    config: dict = {}
    priority: int = 0
    requires_gpu: bool = False
    prefers_gpu: bool = False
    max_attempts: int = 3


class Action(BaseModel):
    action: str
    tasks: list[str] | None = None      # for "rerun": ids of finished tasks to run again
    priority: int | None = None         # for "priority": the job's new priority (higher runs first)


class Command(BaseModel):
    command: str | None


class Annotations(BaseModel):
    kind: str
    rows: list[dict]     # {"object_id", "status", "detail"}


def _routes(app):
    auth = [Depends(require_token)]

    # ------------------------------------------------------------ worker API
    @app.post("/api/workers/register", dependencies=auth)
    def register(b: Register):
        S.store.register_worker(b.worker_id, b.hostname, b.info)
        return {"code_version": code_version(), "lease_s": LEASE_S}

    @app.post("/api/workers/heartbeat", dependencies=auth)
    def heartbeat(b: Heartbeat):
        cmd, lost = S.store.heartbeat(b.worker_id, b.running, b.stats, LEASE_S)
        return {"command": cmd, "lost": lost, "code_version": code_version()}

    @app.post("/api/tasks/claim", dependencies=auth)
    def claim(b: Claim):
        tasks = S.store.claim(b.worker_id, b.kinds, b.n_cpu, b.n_gpu, LEASE_S)
        return {"tasks": tasks}

    @app.post("/api/tasks/{task_id}/complete", dependencies=auth)
    def complete(task_id: str, worker_id: str = Query(...), bundle: UploadFile = File(...)):
        rows = S.store.query("SELECT job_id, status FROM tasks WHERE id=?", (task_id,))
        if not rows:
            raise HTTPException(404, "unknown task")
        if rows[0]["status"] in ("done", "cancelled"):
            return {"accepted": False, "reason": rows[0]["status"]}
        job_dir = _job_dir(rows[0]["job_id"])
        with tempfile.SpooledTemporaryFile(max_size=64 * 2**20) as tmp:
            shutil.copyfileobj(bundle.file, tmp)
            tmp.seek(0)
            try:
                z = zipfile.ZipFile(tmp)
            except zipfile.BadZipFile:
                raise HTTPException(400, "bundle is not a zip")
            names = set(z.namelist())
            summary = json.loads(z.read("summary.json")) if "summary.json" in names else {}
            results = json.loads(z.read("results.json")) if "results.json" in names else []
            result_path = None
            if "result.parquet" in names:
                out = job_dir / "results" / f"{task_id}.parquet"
                out.parent.mkdir(parents=True, exist_ok=True)
                _atomic(out, z.read("result.parquet"))
                result_path = str(out.relative_to(S.data_dir))
            for n in names:
                if n.startswith("files/") and not n.endswith("/"):
                    fname = n[6:]
                    if not SAFE.match(fname):
                        continue
                    out = job_dir / "files" / fname
                    out.parent.mkdir(parents=True, exist_ok=True)
                    _atomic(out, z.read(n))
        ok = S.store.complete(task_id, worker_id, result_path, summary, results,
                              summary.get("runtime_s"), summary.get("code_version"))
        return {"accepted": ok}

    @app.post("/api/tasks/{task_id}/fail", dependencies=auth)
    def fail(task_id: str, b: Fail):
        S.store.fail(task_id, b.worker_id, b.error, b.retryable)
        return {"ok": True}

    @app.post("/api/tasks/release", dependencies=auth)
    def release(b: Release):
        S.store.release(b.task_ids, b.worker_id)
        return {"ok": True}

    @app.get("/api/jobs/{job_id}/config", dependencies=auth)
    def job_config(job_id: str):
        cfg = S.store.job_config(job_id)
        if cfg is None:
            raise HTTPException(404, "unknown job")
        return cfg

    @app.get("/api/data/{dataset}/lightcurves", dependencies=auth)
    def data_lightcurves(dataset: str, lo: int, hi: int):
        """Light curves of objects lo..hi (inclusive) of a dataset under DATA_DIR, as parquet."""
        if not SAFE.match(dataset):
            raise HTTPException(400, "bad dataset")
        path = S.data_dir / dataset / "lightcurves.parquet"
        if not path.exists():
            raise HTTPException(404, "no such dataset")
        f = (ds.field("object_id") >= lo) & (ds.field("object_id") <= hi)
        tab = ds.dataset(path, format="parquet").to_table(filter=f)
        buf = io.BytesIO()
        pq.write_table(tab, buf, compression="zstd")
        return Response(buf.getvalue(), media_type="application/vnd.apache.parquet")

    @app.get("/api/data/{dataset}/objects", dependencies=auth)
    def data_objects(dataset: str):
        if not SAFE.match(dataset):
            raise HTTPException(400, "bad dataset")
        path = S.data_dir / dataset / "objects.parquet"
        if not path.exists():
            raise HTTPException(404, "no such dataset")
        return FileResponse(path, media_type="application/vnd.apache.parquet")

    # ------------------------------------------------------------ admin API
    @app.post("/api/jobs", dependencies=auth)
    def submit(b: Submit):
        if b.kind not in HANDLERS:
            raise HTTPException(400, f"unknown task kind {b.kind}")
        if not SAFE.match(b.job_id):
            raise HTTPException(400, "job id may only contain letters, digits, . _ -")
        existing = S.store.job_config(b.job_id)
        if existing is not None and existing != json.loads(json.dumps(b.config, sort_keys=True)):
            raise HTTPException(409, "job exists with a different config; use a new job id")
        added = S.store.submit(b.job_id, b.kind, b.payloads, b.description, b.config, b.priority,
                               b.requires_gpu, b.prefers_gpu, b.max_attempts)
        return {"job_id": b.job_id, "submitted": len(b.payloads), "added": added}

    @app.post("/api/jobs/{job_id}/action", dependencies=auth)
    def job_action(job_id: str, b: Action):
        if b.action == "pause":
            S.store.set_job_status(job_id, "paused")
        elif b.action == "resume":
            S.store.set_job_status(job_id, "active")
        elif b.action == "cancel":
            S.store.set_job_status(job_id, "cancelled")
        elif b.action == "retry":
            return {"requeued": S.store.retry_failed(job_id)}
        elif b.action == "rerun":
            return {"requeued": S.store.rerun_tasks(job_id, b.tasks or [])}
        elif b.action == "priority" and b.priority is not None:
            S.store.set_job_priority(job_id, b.priority)
        else:
            raise HTTPException(400, "action must be pause | resume | cancel | retry | rerun | priority")
        return {"ok": True}

    @app.post("/api/workers/{worker_id}/command", dependencies=auth)
    def worker_command(worker_id: str, b: Command):
        if b.command not in (None, "drain", "stop"):
            raise HTTPException(400, "command must be drain | stop | null")
        S.store.set_worker_command(worker_id, b.command)
        return {"ok": True}

    @app.delete("/api/workers/{worker_id}", dependencies=auth)
    def forget_worker(worker_id: str):
        err = S.store.forget_worker(worker_id, WORKER_ONLINE_S)
        if err:
            raise HTTPException(409, err)
        return {"ok": True}

    @app.post("/api/jobs/{job_id}/annotations", dependencies=auth)
    def annotate(job_id: str, b: Annotations):
        if not SAFE.match(b.kind):
            raise HTTPException(400, "bad kind")
        if S.store.job_config(job_id) is None:
            raise HTTPException(404, "unknown job")
        S.store.annotate(job_id, b.kind, [(r["object_id"], r.get("status"), r.get("detail") or {}) for r in b.rows])
        return {"ok": True, "n": len(b.rows)}

    @app.get("/api/auth/check", dependencies=auth)
    def auth_check():
        return {"ok": True}

    # ------------------------------------------------------------ dashboard (read-only)
    @app.get("/", response_class=HTMLResponse)
    def index():
        return (STATIC / "index.html").read_text()

    @app.get("/api/overview")
    def overview():
        now = time.time()
        workers = S.store.query("SELECT * FROM workers ORDER BY last_seen DESC")
        running = S.store.query("SELECT worker_id, COUNT(*) AS n FROM tasks WHERE status='leased' GROUP BY worker_id")
        rmap = {r["worker_id"]: r["n"] for r in running}
        done24 = S.store.query("SELECT worker_id, COUNT(*) AS n, SUM(runtime_s) AS s FROM tasks"
                               " WHERE status='done' AND finished > ? GROUP BY worker_id", (now - 86400,))
        dmap = {r["worker_id"]: r for r in done24}
        for w in workers:
            w["info"] = json.loads(w["info"])
            w["stats"] = json.loads(w["stats"] or "{}")
            w["online"] = now - w["last_seen"] < WORKER_ONLINE_S
            w["leased"] = rmap.get(w["id"], 0)
            w["done_24h"] = (dmap.get(w["id"]) or {}).get("n", 0)
            w["stale_code"] = w["info"].get("code_version") != code_version()
        totals = {r["status"]: r["n"] for r in S.store.query("SELECT status, COUNT(*) AS n FROM tasks GROUP BY status")}
        events = S.store.query("SELECT * FROM events ORDER BY id DESC LIMIT 60")
        return {"now": now, "code_version": code_version(), "workers": workers, "jobs": S.store.job_summaries(),
                "totals": totals, "events": events,
                "throughput": S.store.throughput(now - 86400, 600)}

    @app.get("/api/jobs/{job_id}")
    def job_detail(job_id: str):
        jobs = [j for j in S.store.job_summaries() if j["id"] == job_id]
        if not jobs:
            raise HTTPException(404, "unknown job")
        job = jobs[0]
        job["failures"] = S.store.query("SELECT id, worker_id, attempts, error, finished FROM tasks"
                                        " WHERE job_id=? AND status='failed' ORDER BY finished DESC LIMIT 50", (job_id,))
        job["retrying"] = S.store.query("SELECT id, attempts, error FROM tasks WHERE job_id=? AND status='pending'"
                                        " AND error IS NOT NULL LIMIT 50", (job_id,))
        job["running"] = S.store.query("SELECT id, worker_id, started, attempts, payload FROM tasks WHERE job_id=?"
                                       " AND status='leased' ORDER BY started", (job_id,))
        for r in job["running"]:
            r["what"] = payload_summary(job["kind"], r.pop("payload"))
        # The most recently finished tasks, with what they found.
        recent = S.store.query("SELECT t.id, t.worker_id, t.finished, t.runtime_s, t.payload FROM tasks t"
                               " WHERE t.job_id=? AND t.status='done' ORDER BY t.finished DESC LIMIT 12", (job_id,))
        for r in recent:
            r["what"] = payload_summary(job["kind"], r.pop("payload"))
            res = S.store.query("SELECT object_id, disposition, snr, period FROM results WHERE task_id=? LIMIT 3", (r["id"],))
            r["results"] = res
        job["recent"] = recent
        st = S.store.query("SELECT COUNT(*) AS n, AVG(runtime_s) AS mean, MIN(started) AS t0, MAX(finished) AS t1,"
                           " SUM(json_extract(summary,'$.n_objects')) AS objs FROM tasks WHERE job_id=? AND status='done'",
                           (job_id,))[0]
        job["stats"] = st
        return job

    @app.get("/api/findings/{job_id}")
    def findings(job_id: str):
        """Non-planet findings of a search job: halo EBs and few-transit events
        (notable.parquet) and the stars behind rejected signals (byproducts.json)."""

        import pandas as pd
        d = _job_dir(job_id)
        out = {"notable": [], "byproducts": []}
        if (d / "notable.parquet").exists():
            df = pd.read_parquet(d / "notable.parquet")
            out["notable"] = json.loads(df.to_json(orient="records"))
        if (d / "byproducts.json").exists():
            out["byproducts"] = json.loads((d / "byproducts.json").read_text())
        for k in ("notable.parquet", "byproducts.json"):
            f = d / k
            out[f"{k.split('.')[0]}_updated"] = f.stat().st_mtime if f.exists() else None
        return out

    @app.get("/api/followup/{job_id}")
    def followup_list(job_id: str):
        d = _job_dir(job_id) / "followup"
        return {"plans": [json.loads(f.read_text()) for f in sorted(d.glob("*.json"))] if d.exists() else []}

    @app.get("/api/followup/{job_id}/{name}")
    def followup_file(job_id: str, name: str):
        if not SAFE.match(name):
            raise HTTPException(400, "bad name")
        p = _job_dir(job_id) / "followup" / name
        if not p.exists():
            raise HTTPException(404, "no follow-up plan")
        return FileResponse(p)

    @app.get("/api/guide")
    def docs_index():
        return {"docs": sorted(p.stem for p in DOCS.glob("*.md"))}

    @app.get("/api/guide/{name}", response_class=PlainTextResponse)
    def docs(name: str):
        """The project's documentation (docs/*.md), for the dashboard's Guide page."""
        p = DOCS / f"{name}.md"
        if not SAFE.match(name) or not p.exists():
            raise HTTPException(404, "no such document")
        return p.read_text()

    @app.get("/api/results")
    def results(job: str | None = None, disposition: str | None = None, min_snr: float | None = None,
                q: str | None = None, known: str | None = None, vet: str | None = None, sort: str = "snr",
                limit: int = Query(200, le=5000), offset: int = 0):
        """Result rows, with the known-object check (``known``, ``known_detail``) and the deep
        vetting (``vet``, ``vet_detail``) joined in. ``known`` / ``vet`` filter on their
        status; "unchecked" selects rows the check hasn't seen."""
        where, args = [], []
        if job:
            where.append("r.job_id=?"); args.append(job)
        if disposition:
            where.append("r.disposition=?"); args.append(disposition)
        if min_snr is not None:
            where.append("r.snr>=?"); args.append(min_snr)
        if q:
            where.append("(CAST(r.object_id AS TEXT) LIKE ? OR r.flags LIKE ? OR a.detail LIKE ?)")
            args += [f"%{q}%"] * 3
        if known == "unchecked":
            where.append("a.status IS NULL")
        elif known:
            where.append("a.status=?"); args.append(known)
        if vet == "unchecked":
            where.append("v.status IS NULL")
        elif vet:
            where.append("v.status=?"); args.append(vet)
        col = {"snr": "r.snr DESC", "period": "r.period", "depth": "r.depth DESC",
               "object_id": "r.object_id",
               "vet": "CASE v.status WHEN 'pass' THEN 0 WHEN 'warn' THEN 1 WHEN 'fail' THEN 2 ELSE 3 END, r.snr DESC",
               }.get(sort, "r.snr DESC")
        frm = (" FROM results r LEFT JOIN annotations a ON a.job_id=r.job_id AND a.object_id=r.object_id"
               " AND a.kind='known' LEFT JOIN annotations v ON v.job_id=r.job_id AND v.object_id=r.object_id"
               " AND v.kind='vet' LEFT JOIN annotations h ON h.job_id=r.job_id AND h.object_id=r.object_id"
               " AND h.kind='review'" + (" WHERE " + " AND ".join(where) if where else ""))
        total = S.store.query("SELECT COUNT(*) AS n" + frm, args)[0]["n"]
        rows = S.store.query("SELECT r.*, a.status AS known, a.detail AS known_detail, v.status AS vet,"
                             " v.detail AS vet_detail, h.status AS review, h.detail AS review_detail" + frm +
                             f" ORDER BY {col} NULLS LAST LIMIT ? OFFSET ?", (*args, limit, offset))
        for r in rows:
            r["extra"] = _no_nan(json.loads(r["extra"] or "{}"))
            r["known_detail"] = _no_nan(json.loads(r["known_detail"])) if r["known_detail"] else None
            r["vet_detail"] = _no_nan(json.loads(r["vet_detail"])) if r["vet_detail"] else None
            r["review_detail"] = _no_nan(json.loads(r["review_detail"])) if r["review_detail"] else None
            for k in ("snr", "period", "depth", "duration"):
                if isinstance(r.get(k), float) and r[k] != r[k]:
                    r[k] = None
            if r["extra"].get("gaia_dr3") is not None:
                r["extra"]["gaia_dr3"] = str(r["extra"]["gaia_dr3"])     # > 2**53: keep exact in JS
            if r["extra"].get("source_id") is not None:
                r["extra"]["source_id"] = str(r["extra"]["source_id"])
        return {"total": total, "rows": rows}

    # ------------------------------------------------------------ sky / galaxy views (Track A)
    @app.get("/api/sky/{job_id}")
    def sky(job_id: str):
        from ..halo import sky as hs
        return hs.sky_payload(S.store, S.data_dir, job_id)

    @app.get("/api/sky/{job_id}/live")
    def sky_live(job_id: str, since: float = 0):
        from ..halo import sky as hs
        return {"now": time.time(), **hs.live(S.store, job_id, since)}

    @app.get("/api/star/{source_id}")
    def star(source_id: str):
        from ..halo import sky as hs
        if not source_id.isdigit():
            raise HTTPException(400, "Gaia source ids are digits")
        return hs.star(S.store, S.data_dir, source_id)

    @app.get("/api/orbit/{source_id}")
    def orbit(source_id: str, gyr: float = Query(1.0, gt=0, le=5)):
        from ..halo import sky as hs
        if not source_id.isdigit():
            raise HTTPException(400, "Gaia source ids are digits")
        o = hs.orbit(S.data_dir, source_id, gyr)
        if o is None:
            raise HTTPException(404, "not in the halo target list")
        return o

    @app.get("/api/files/{job_id}/{name}")
    def files(job_id: str, name: str):
        if not SAFE.match(name):
            raise HTTPException(400, "bad name")
        p = _job_dir(job_id) / "files" / name
        if not p.exists():
            raise HTTPException(404, "no such file")
        return FileResponse(p)

    # ------------------------------------------------------------ worker bootstrap
    @app.get("/dist/info")
    def dist_info():
        return {"code_version": code_version(), "wheel": _build_wheel().name}

    @app.get("/dist/{name}")
    def dist(name: str):
        w = _build_wheel()
        if name not in (w.name, "latest.whl"):
            raise HTTPException(404, "no such wheel")
        return FileResponse(w, filename=w.name)

    @app.get("/bootstrap/{name}", response_class=PlainTextResponse)
    def bootstrap(name: str, request: Request):
        scripts = {"worker.sh": "linux/worker.sh", "worker.ps1": "windows/worker.ps1",
                   "lmc-worker-remote.service": "systemd/lmc-worker-remote.service",
                   "com.lmc-transits.worker.plist": "macos/com.lmc-transits.worker.plist"}
        if name not in scripts:
            raise HTTPException(404, "no such script")
        text = (REPO_ROOT / "deploy" / scripts[name]).read_text()
        return text.replace("__COORDINATOR__", str(request.base_url).rstrip("/"))


_wheel_lock = threading.Lock()


def _build_wheel():
    """Build (once per code version) a wheel with the code version baked in, for remote workers."""
    ver = code_version()
    out_dir = S.data_dir / "cluster" / "dist" / ver
    with _wheel_lock:
        found = list(out_dir.glob("*.whl"))
        if found:
            return found[0]
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "src"
            shutil.copytree(REPO_ROOT / "src", src / "src", ignore=shutil.ignore_patterns("__pycache__", "_build.py"))
            for f in ("pyproject.toml", "README.md"):
                shutil.copy(REPO_ROOT / f, src / f)
            (src / "src" / "lmc_transits" / "_build.py").write_text(f'CODE_VERSION = "{ver}"\n')
            out_dir.mkdir(parents=True, exist_ok=True)
            pip = shutil.which("pip3") or "pip3"
            subprocess.run([pip, "--python", sys.executable, "wheel", "--no-deps", "--no-build-isolation",
                            "-w", str(out_dir), str(src)], check=True, capture_output=True)
        return next(out_dir.glob("*.whl"))


def _atomic(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def serve(host="0.0.0.0", port=8770, data_dir=None):
    import uvicorn
    app = create_app(data_dir)
    uvicorn.run(app, host=host, port=port, log_level="warning")
