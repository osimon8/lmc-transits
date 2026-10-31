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


def test_rerun_requeues_done_tasks(tmp_path):
    st = Store(tmp_path / "c.sqlite")
    st.register_worker("w1", "h", {})
    st.submit("j", "sleep", [{"i": 0}, {"i": 1}])
    got = st.claim("w1", ["sleep"], 2, 0, 60)
    for t in got:
        st.complete(t["id"], "w1", None, {}, [{"object_id": 1}], 0.1, "v1")
    assert st.rerun_tasks("j", [got[0]["id"]]) == 1
    again = st.claim("w1", ["sleep"], 2, 0, 60)
    assert [t["id"] for t in again] == [got[0]["id"]]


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


def _complete(client, h, worker, tid, results):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("summary.json", json.dumps({"n_objects": 1}))
        z.writestr("results.json", json.dumps(results))
    return client.post(f"/api/tasks/{tid}/complete", headers=h, params={"worker_id": worker},
                       files={"bundle": ("b.zip", buf.getvalue(), "application/zip")})


def test_annotations_sky_and_star(client, tmp_path):
    import pandas as pd
    h = {"Authorization": f"Bearer {TOKEN}"}
    big = 6789553609405358976                      # > 2**53: must survive every hop exactly
    (tmp_path / "halo").mkdir()
    pd.DataFrame({"source_id": [big, 42], "ra": [10.0, 20.0], "dec": [-5.0, 5.0], "l": [100.0, 200.0],
                  "b": [-30.0, 40.0], "parallax": [2.0, 1.0], "pmra": [50.0, 1.0], "pmdec": [-80.0, 2.0],
                  "radial_velocity": [200.0, -150.0], "phot_g_mean_mag": [12.0, 13.0], "x_kpc": [-8.0, -8.5],
                  "y_kpc": [0.1, 0.2], "z_kpc": [-0.3, 0.6], "population": ["accreted", "in_situ"]}
                 ).to_parquet(tmp_path / "halo" / "targets.parquet")
    payloads = [{"stars": [{"tic": 7, "source_id": big, "sectors": []}]}, {"stars": [{"tic": 8, "source_id": 42, "sectors": []}]}]
    client.post("/api/jobs", headers=h, json={"job_id": "s1", "kind": "tess_search", "payloads": payloads})
    client.post("/api/workers/register", headers=h, json={"worker_id": "w", "hostname": "h", "info": {"slots": 2}})
    tasks = client.post("/api/tasks/claim", headers=h, json={"worker_id": "w", "kinds": ["tess_search"], "n_cpu": 2}).json()["tasks"]
    t_big = next(t for t in tasks if t["payload"]["stars"][0]["tic"] == 7)
    _complete(client, h, "w", t_big["id"], [{"object_id": 7, "disposition": "candidate", "snr": 15.0, "period": 3.2,
                                             "extra": {"tic": 7, "gaia_dr3": big}}])

    # sky: both targets present, ids as exact strings, states right (one done+candidate, one running)
    sky = client.get("/api/sky/s1").json()
    assert sky["supported"] and set(sky["sid"]) == {str(big), "42"}
    i = sky["sid"].index(str(big))
    assert sky["vocab"]["disposition"][sky["disp"][i]] == "candidate"
    assert sky["vocab"]["status"][sky["status"][sky["sid"].index("42")]] == "leased"
    live = client.get("/api/sky/s1/live", params={"since": 0}).json()
    assert [r["sid"] for r in live["running"]] == ["42"] and live["finished"][0]["sid"] == str(big)

    # annotations: stored, joined into results, filterable, counted per job
    r = client.post("/api/jobs/s1/annotations", headers=h, json={"kind": "known", "rows": [
        {"object_id": 7, "status": "new", "detail": {"matches": []}}]})
    assert r.status_code == 200
    res = client.get("/api/results", params={"job": "s1", "known": "new"}).json()
    assert res["total"] == 1 and res["rows"][0]["known"] == "new" and res["rows"][0]["extra"]["gaia_dr3"] == str(big)
    assert client.get("/api/results", params={"job": "s1", "known": "unchecked"}).json()["total"] == 0
    job = next(j for j in client.get("/api/overview").json()["jobs"] if j["id"] == "s1")
    assert job["candidates_known"] == {"new": 1}
    assert client.post("/api/jobs/s1/annotations", json={"kind": "known", "rows": []}).status_code == 401

    st = client.get(f"/api/star/{big}").json()
    assert st["source_id"] == str(big) and st["results"][0]["known"] == "new" and st["distance_pc"] == 500.0


def test_forget_worker_only_when_offline_and_idle(client):
    h = {"Authorization": f"Bearer {TOKEN}"}
    client.post("/api/workers/register", headers=h, json={"worker_id": "lap", "hostname": "h", "info": {"slots": 1}})
    assert client.delete("/api/workers/lap", headers=h).status_code == 409          # online
    from lmc_transits.cluster import server
    server.S.store.query("SELECT 1")
    with server.S.store.tx() as c:
        c.execute("UPDATE workers SET last_seen = 0 WHERE id='lap'")
    assert client.delete("/api/workers/lap", headers=h).status_code == 200
    assert all(w["id"] != "lap" for w in client.get("/api/overview").json()["workers"])
    assert client.delete("/api/workers/nope", headers=h).status_code == 409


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


def test_worker_survives_a_dying_task_process(tmp_path):
    """A task process killed outright (like an OOM kill) breaks its process pool. The worker
    must record a retryable failure, replace the pool and carry on, not crash."""
    from lmc_transits.cluster.client import Coordinator
    port = _free_port()
    srv = _start_server(tmp_path, port)
    w = None
    try:
        c = Coordinator(f"http://127.0.0.1:{port}", TOKEN)
        c.submit("crash", "sleep", [{"seconds": 0.2, "crash": "x"}] + [{"seconds": 0.5, "i": i} for i in range(4)],
                 max_attempts=3)
        w = _start_worker(tmp_path, port, "c", "--slots", "1", "--exit-when-idle", "0.3")
        assert _wait(lambda: _counts(port).get("done", 0) == 5, 60), _counts(port)
        assert w.poll() is None or w.returncode == 0          # still alive, or idled out cleanly
    finally:
        if w and w.poll() is None:
            w.kill()
        srv.terminate()
        srv.wait(10)


def test_drain_command_exits_with_parked_code(tmp_path):
    from lmc_transits.cluster.client import Coordinator
    from lmc_transits.cluster.worker import EXIT_PARKED
    port = _free_port()
    srv = _start_server(tmp_path, port)
    try:
        c = Coordinator(f"http://127.0.0.1:{port}", TOKEN)
        c.submit("drain", "sleep", [{"seconds": 1, "i": i} for i in range(3)])
        w = _start_worker(tmp_path, port, "d", "--slots", "1")
        assert _wait(lambda: _counts(port).get("leased", 0) == 1, 30)
        c.post(f"/api/workers/{socket.gethostname()}-d/command", json={"command": "drain"})
        assert w.wait(60) == EXIT_PARKED
        assert _counts(port).get("done", 0) >= 1 and _counts(port).get("leased", 0) == 0
    finally:
        srv.terminate()
        srv.wait(10)


def test_disk_guard_trims_oldest_and_spares_outbox(tmp_path):
    from lmc_transits.cluster.worker import DiskGuard
    (tmp_path / "tess").mkdir()
    (tmp_path / "outbox" / "w").mkdir(parents=True)
    for i in range(10):
        f = tmp_path / "tess" / f"lc{i}.fits"
        f.write_bytes(b"x" * 1_000_000)
        os.utime(f, (1000 + i, 1000 + i))            # lc0 oldest
    (tmp_path / "outbox" / "w" / "t.zip").write_bytes(b"y" * 5_000_000)
    g = DiskGuard(tmp_path, max_gb=5e6 / 2**30, min_free_gb=0)
    g.enforce()
    left = sorted(p.name for p in (tmp_path / "tess").iterdir())
    assert "lc0.fits" not in left and "lc9.fits" in left and len(left) <= 5
    assert (tmp_path / "outbox" / "w" / "t.zip").exists()


def test_disk_guard_stops_claiming_when_free_space_stays_low(tmp_path, monkeypatch):
    from lmc_transits.cluster.worker import DiskGuard
    g = DiskGuard(tmp_path, max_gb=100, min_free_gb=10)
    monkeypatch.setattr(g, "free_bytes", lambda: 2 * 2**30)
    g.enforce()
    assert g.low
    monkeypatch.setattr(g, "free_bytes", lambda: 50 * 2**30)
    g.enforce()
    assert not g.low


def test_disk_full_task_is_handed_back_not_failed(tmp_path):
    import errno
    from concurrent.futures import Future

    from lmc_transits.cluster.worker import Worker
    w = Worker.__new__(Worker)
    w.lock = threading.Lock()
    w.done = w.failed = 0
    w.worker_id = "w"
    w.outbox = tmp_path
    released = []

    class C:
        def release(self, ids, wid):
            released.extend(ids)

        def fail(self, *a):
            raise AssertionError("should not be reported as a failure")
    w.coord = C()

    class G:
        def enforce(self):
            return 0
    w.disk = G()
    w.flush_outbox = lambda: None
    fut = Future()
    fut.set_exception(OSError(errno.ENOSPC, "No space left on device"))
    w.running = {"t1": (fut, {"kind": "tess_search"}, None)}
    w._reap_finished()
    assert released == ["t1"] and w.failed == 0 and not list(tmp_path.glob("*.fail.json"))


def test_job_eta_from_recent_throughput(tmp_path):
    import time
    st = Store(tmp_path / "c.sqlite")
    st.register_worker("w1", "h", {})
    st.submit("a", "sleep", [{"i": i} for i in range(30)])
    st.submit("b", "sleep", [{"i": i} for i in range(5)])
    got = st.claim("w1", ["sleep"], 10, 0, 60)
    for t in got:
        st.complete(t["id"], "w1", None, {}, [], 0.1, "v1")
    now = time.time()
    # 10 tasks finished spread over the last 10 minutes: 60 tasks/h.
    with st.tx() as c:
        for k, t in enumerate(got):
            c.execute("UPDATE tasks SET finished=? WHERE id=?", (now - 600 + 60 * k, t["id"]))
    eta = st.job_eta(now=now)
    done_job = got[0]["job_id"]
    e = eta[done_job]
    left = e["remaining"]
    assert e["state"] == "running" and abs(e["rate_per_h"] - 60) < 1
    assert abs(e["eta_s"] - left / 60 * 3600) < 60
    other = eta["b" if done_job == "a" else "a"]
    assert other["state"] == "waiting for workers" and other["behind"] == [done_job]


def test_alerts_announce_once(tmp_path):
    import json as _json
    from lmc_transits.cluster.alerts import Alerter
    st = Store(tmp_path / "c.sqlite")
    st.register_worker("w1", "h", {})
    st.submit("old", "sleep", [{"i": 0}])
    t = st.claim("w1", ["sleep"], 1, 0, 60)[0]
    st.complete(t["id"], "w1", None, {}, [], 0.1, "v1")
    cfg = tmp_path / "alerts.json"
    cfg.write_text(_json.dumps({"webhooks": ["https://example.invalid/topic"]}))
    sent = []
    a = Alerter(st, tmp_path / "state.json", config_path=cfg, sender=lambda u, ti, m: sent.append(ti))
    assert a.check() == []                       # history isn't announced
    st.submit("new", "sleep", [{"i": 1}])
    t = st.claim("w1", ["sleep"], 1, 0, 60)[0]
    st.complete(t["id"], "w1", None, {}, [], 0.1, "v1")
    assert sent == [] and len(a.check()) == 1 and sent == ["Job finished: new"]
    b = Alerter(st, tmp_path / "state.json", config_path=cfg, sender=lambda u, ti, m: sent.append(ti))
    assert b.check() == []                       # a restart doesn't repeat it


def test_alerts_without_config_send_nothing(tmp_path):
    from lmc_transits.cluster.alerts import Alerter
    st = Store(tmp_path / "c.sqlite")
    sent = []
    a = Alerter(st, tmp_path / "state.json", config_path=tmp_path / "none.json", sender=lambda *x: sent.append(x))
    st.submit("j", "sleep", [{"i": 0}])
    t = st.claim("w", ["sleep"], 1, 0, 60)[0]
    st.complete(t["id"], "w", None, {}, [], 0.1, "v1")
    assert len(a.check()) == 1 and sent == []    # logged as an event, not sent


def test_memory_guard_limits_claims(monkeypatch):
    from types import SimpleNamespace
    from lmc_transits.cluster import worker
    g = worker.MemoryGuard(min_free_gb=4, task_gb=1)
    monkeypatch.setattr(worker.psutil, "virtual_memory", lambda: SimpleNamespace(available=6.5 * 2**30))
    assert g.allowed(10, log=lambda *a: None) == 2 and not g.low
    monkeypatch.setattr(worker.psutil, "virtual_memory", lambda: SimpleNamespace(available=3 * 2**30))
    assert g.allowed(5, log=lambda *a: None) == 0 and g.low


def test_task_timeout_interrupts_blocked_read(tmp_path, monkeypatch):
    """A task blocked in a socket read (MAST with no timeout) is cut off and failed as retryable."""
    import json
    import socket

    from lmc_transits.cluster import tasks, worker

    def hang(payload, ctx):
        a, b = socket.socketpair()
        try:
            a.recv(1)              # never returns on its own
        except Exception:          # a handler's broad except must not swallow the timeout
            pass
        return None

    monkeypatch.setitem(tasks.HANDLERS, "hang_test", hang)
    monkeypatch.setattr(tasks, "resolve", lambda kind: hang)
    task = {"id": "t1", "job_id": "j", "kind": "hang_test", "payload": {}}
    t0 = time.time()
    tid, ok = worker.run_task(task, str(tmp_path), str(tmp_path), "http://x", "tok", {"task_timeout_s": 0.5})
    assert not ok and time.time() - t0 < 5
    rec = json.loads((tmp_path / "t1.fail.json").read_text())
    assert rec["retryable"] and "TaskTimeout" in rec["error"]
    assert worker.task_timeout("tess_inventory", {}) == 1200.0


def test_new_job_visible_immediately(client):
    """The job-summary cache (SUMMARY_TTL_S) must not hide a job just submitted."""
    h = {"Authorization": f"Bearer {TOKEN}"}
    assert client.get("/api/overview").status_code == 200            # fills the cache
    client.post("/api/jobs", headers=h, json={"job_id": "fresh", "kind": "sleep", "payloads": [{"i": 1}]})
    assert client.get("/api/jobs/fresh").status_code == 200
    client.post("/api/jobs/fresh/action", headers=h, json={"action": "priority", "priority": 7})
    assert client.get("/api/jobs/fresh").json()["priority"] == 7
