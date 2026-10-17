"""Coordinator store, API and end-to-end worker behaviour, including crash recovery."""

import io
import json
import os
import signal
import socket
import subprocess
import sys
import threading
import time
import zipfile

import pytest

from lmc_transits.cluster.db import Store

TOKEN = "test-token"


# ---------------------------------------------------------------- store

def test_submit_is_idempotent(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    assert s.submit("j", "sleep", [{"i": 1}, {"i": 2}]) == 2
    assert s.submit("j", "sleep", [{"i": 1}, {"i": 2}, {"i": 3}]) == 1
    assert s.query("SELECT COUNT(*) AS n FROM tasks")[0]["n"] == 3


def test_claim_complete_and_duplicate(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("j", "sleep", [{"i": 1}])
    s.register_worker("w1", "h", {})
    t = s.claim("w1", ["sleep"], 4, 0, 60)
    assert len(t) == 1 and t[0]["attempts"] == 1
    assert s.claim("w1", ["sleep"], 4, 0, 60) == []
    assert s.complete(t[0]["id"], "w1", None, {"n_objects": 0}, [], 1.0, "v")
    assert not s.complete(t[0]["id"], "w2", None, {}, [], 1.0, "v")   # duplicate ignored


def test_fail_retries_then_fails(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("j", "sleep", [{"i": 1}], max_attempts=2)
    for expected in ("pending", "failed"):
        t = s.claim("w", ["sleep"], 1, 0, 60)[0]
        s.fail(t["id"], "w", "Traceback\nboom")
        assert s.query("SELECT status FROM tasks")[0]["status"] == expected


def test_expired_lease_is_requeued(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("j", "sleep", [{"i": 1}])
    s.claim("w", ["sleep"], 1, 0, lease_s=-1)
    assert s.reap() == 1
    assert s.query("SELECT status FROM tasks")[0]["status"] == "pending"


def test_reregistering_worker_releases_its_old_leases(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("j", "sleep", [{"i": 1}])
    s.register_worker("w", "h", {})
    s.claim("w", ["sleep"], 1, 0, 600)
    s.register_worker("w", "h", {})            # the worker restarted
    assert s.query("SELECT status FROM tasks")[0]["status"] == "pending"


def test_gpu_slots_prefer_gpu_tasks(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("cpu", "sleep", [{"i": 1}])
    s.submit("gpu", "sleep", [{"i": 2}], prefers_gpu=True)
    t = s.claim("w", ["sleep"], 0, 1, 60)
    assert t[0]["job_id"] == "gpu" and t[0]["gpu"]


def test_paused_job_is_not_claimed(tmp_path):
    s = Store(tmp_path / "c.sqlite")
    s.submit("j", "sleep", [{"i": 1}])
    s.set_job_status("j", "paused")
    assert s.claim("w", ["sleep"], 1, 0, 60) == []
    s.set_job_status("j", "active")
    assert len(s.claim("w", ["sleep"], 1, 0, 60)) == 1


# ---------------------------------------------------------------- API

@pytest.fixture
def client(tmp_path):
    from fastapi.testclient import TestClient

    from lmc_transits.cluster.server import create_app
    app = create_app(tmp_path, token=TOKEN, start_reaper=False)
    return TestClient(app)


def test_api_requires_token(client):
    assert client.post("/api/tasks/claim", json={"worker_id": "w", "kinds": ["sleep"]}).status_code == 401
    assert client.get("/api/overview").status_code == 200    # dashboard reads are open


def test_api_round_trip(client, tmp_path):
    h = {"Authorization": f"Bearer {TOKEN}"}
    r = client.post("/api/jobs", headers=h, json={"job_id": "j1", "kind": "sleep", "payloads": [{"i": 1}]})
    assert r.json()["added"] == 1
    # Same job id with a different config is refused (would silently mix results).
    assert client.post("/api/jobs", headers=h, json={"job_id": "j1", "kind": "sleep", "payloads": [],
                                                     "config": {"x": 1}}).status_code == 409
    client.post("/api/workers/register", headers=h, json={"worker_id": "w", "hostname": "h", "info": {"slots": 1}})
    tasks = client.post("/api/tasks/claim", headers=h, json={"worker_id": "w", "kinds": ["sleep"]}).json()["tasks"]
    tid = tasks[0]["id"]
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("summary.json", json.dumps({"n_objects": 1, "runtime_s": 0.1}))
        z.writestr("results.json", json.dumps([{"object_id": 7, "disposition": "candidate", "snr": 12.0,
                                                "plot": "p.png", "extra": {"tic": 7}}]))
        z.writestr("files/p.png", b"png")
    r = client.post(f"/api/tasks/{tid}/complete", headers=h, params={"worker_id": "w"},
                    files={"bundle": ("b.zip", buf.getvalue(), "application/zip")})
    assert r.json()["accepted"]
    res = client.get("/api/results", params={"disposition": "candidate"}).json()
    assert res["total"] == 1 and res["rows"][0]["extra"]["tic"] == 7
    assert client.get("/api/files/j1/p.png").content == b"png"
    ov = client.get("/api/overview").json()
    assert ov["totals"]["done"] == 1


# ---------------------------------------------------------------- end to end, with crashes

def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _start_server(tmp_path, port, lease_s="4"):
    env = {**os.environ, "LMC_TOKEN": TOKEN, "LMC_TRANSITS_DATA": str(tmp_path), "LMC_LEASE_S": lease_s}
    p = subprocess.Popen([sys.executable, "-m", "lmc_transits.cli", "coordinator", "serve", "--host", "127.0.0.1",
                          "--port", str(port)], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    import httpx
    for _ in range(100):
        try:
            httpx.get(f"http://127.0.0.1:{port}/api/overview", timeout=1)
            return p
        except httpx.TransportError:
            time.sleep(0.1)
    p.kill()
    raise RuntimeError(p.stderr.read().decode())


def _start_worker(tmp_path, port, name, *extra):
    env = {**os.environ, "LMC_TOKEN": TOKEN, "LMC_CACHE_DIR": str(tmp_path / "cache")}
    return subprocess.Popen([sys.executable, "-m", "lmc_transits.cli", "--coordinator", f"http://127.0.0.1:{port}",
                             "worker", "--name", name, "--gpu", "no", *extra], env=env,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _counts(port):
    import httpx
    return httpx.get(f"http://127.0.0.1:{port}/api/overview").json()["totals"]


def _wait(cond, timeout):
    t0 = time.time()
    while time.time() - t0 < timeout:
        if cond():
            return True
        time.sleep(0.25)
    return False


def test_end_to_end_survives_worker_kill_and_coordinator_restart(tmp_path):
    from lmc_transits.cluster.client import Coordinator
    port = _free_port()
    srv = _start_server(tmp_path, port)
    try:
        c = Coordinator(f"http://127.0.0.1:{port}", TOKEN)
        c.submit("e2e", "sleep", [{"seconds": 1.5, "i": i} for i in range(6)] + [{"fail": True, "seconds": 0}],
                 max_attempts=2)
        w1 = _start_worker(tmp_path, port, "a", "--slots", "2")
        assert _wait(lambda: _counts(port).get("leased", 0) >= 2, 30)
        w1.kill()                                   # hard crash mid-task: leases must expire and requeue
        srv.terminate(); srv.wait(10)               # and the coordinator goes down too
        srv = _start_server(tmp_path, port)         # ... and comes back with the same database
        w2 = _start_worker(tmp_path, port, "b", "--slots", "3", "--exit-when-idle", "0.5")
        assert _wait(lambda: _counts(port).get("done", 0) == 6 and _counts(port).get("failed", 0) == 1, 60), _counts(port)
        w2.send_signal(signal.SIGTERM)
        w2.wait(30)
    finally:
        srv.terminate()
        srv.wait(10)
