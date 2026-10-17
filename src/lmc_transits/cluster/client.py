"""HTTP client for the coordinator, with retries so workers ride out coordinator restarts."""

from __future__ import annotations

import io
import json
import os
import random
import time
from pathlib import Path

import httpx

CONFIG_DIR = Path(os.environ.get("LMC_CONFIG_DIR", Path.home() / ".config" / "lmc-transits"))
DEFAULT_URL = os.environ.get("LMC_COORDINATOR", "http://127.0.0.1:8770")


def load_token():
    tok = os.environ.get("LMC_TOKEN")
    if tok:
        return tok.strip()
    p = CONFIG_DIR / "token"
    return p.read_text().strip() if p.exists() else None


class Unavailable(Exception):
    pass


class Coordinator:
    def __init__(self, url=None, token=None, timeout=120.0):
        self.url = (url or DEFAULT_URL).rstrip("/")
        self.token = token or load_token()
        headers = {"Authorization": f"Bearer {self.token}"} if self.token else {}
        self.http = httpx.Client(base_url=self.url, headers=headers, timeout=timeout)

    def _call(self, method, path, retries=None, **kw):
        """Retry connection errors and 5xx with capped exponential backoff.

        retries=None retries forever (worker main loop); a number bounds it.
        """
        attempt = 0
        while True:
            try:
                r = self.http.request(method, path, **kw)
                if r.status_code < 500:
                    r.raise_for_status()
                    return r
                err = f"HTTP {r.status_code}: {r.text[:200]}"
            except (httpx.TransportError, httpx.TimeoutException) as e:
                err = f"{type(e).__name__}: {e}"
            attempt += 1
            if retries is not None and attempt > retries:
                raise Unavailable(err)
            time.sleep(min(60.0, 1.5 ** attempt) * (0.5 + random.random()))

    def get(self, path, retries=3, **kw):
        return self._call("GET", path, retries=retries, **kw)

    def post(self, path, retries=3, **kw):
        return self._call("POST", path, retries=retries, **kw)

    def delete(self, path, retries=3, **kw):
        return self._call("DELETE", path, retries=retries, **kw)

    # ---- worker API
    def register(self, worker_id, hostname, info, retries=None):
        return self.post("/api/workers/register", retries=retries,
                         json={"worker_id": worker_id, "hostname": hostname, "info": info}).json()

    def heartbeat(self, worker_id, running, stats):
        return self.post("/api/workers/heartbeat", retries=2,
                         json={"worker_id": worker_id, "running": running, "stats": stats}).json()

    def claim(self, worker_id, kinds, n_cpu, n_gpu):
        return self.post("/api/tasks/claim", retries=2, json={
            "worker_id": worker_id, "kinds": kinds, "n_cpu": n_cpu, "n_gpu": n_gpu}).json()["tasks"]

    def complete(self, task_id, worker_id, bundle_path):
        with open(bundle_path, "rb") as f:
            return self.post(f"/api/tasks/{task_id}/complete", retries=2,
                             params={"worker_id": worker_id},
                             files={"bundle": ("bundle.zip", f, "application/zip")}).json()

    def fail(self, task_id, worker_id, error, retryable=True):
        return self.post(f"/api/tasks/{task_id}/fail", retries=5,
                         json={"worker_id": worker_id, "error": error, "retryable": retryable}).json()

    def release(self, task_ids, worker_id):
        return self.post("/api/tasks/release", retries=1,
                         json={"worker_id": worker_id, "task_ids": task_ids}).json()

    def job_config(self, job_id):
        return self.get(f"/api/jobs/{job_id}/config").json()

    def fetch_table(self, path, params=None):
        """Download a parquet subset served by the coordinator (e.g. simulated light curves)."""
        import pyarrow.parquet as pq
        r = self.get(path, params=params, retries=5)
        return pq.read_table(io.BytesIO(r.content))

    # ---- admin API
    def submit(self, job_id, kind, payloads, **opts):
        body = {"job_id": job_id, "kind": kind, "payloads": payloads, **opts}
        return self.post("/api/jobs", json=json.loads(json.dumps(body, default=_jsonable))).json()


def _jsonable(x):
    import numpy as np
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))
