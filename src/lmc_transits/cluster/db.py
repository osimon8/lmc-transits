"""Durable job/task store for the coordinator (SQLite, WAL mode).

Everything needed to resume after a crash or restart lives here:

- jobs:    a named batch of work (e.g. "halo-search-v1"); its config is fixed at submit time
- tasks:   units of work. Task ids are a hash of (job, kind, payload), so re-submitting a job
           only adds tasks that don't exist yet; finished work is never redone.
- leases:  a claimed task carries ``lease_expires``. Workers extend leases by heartbeating.
           If a worker dies, the reaper puts its expired tasks back to pending (up to
           ``max_attempts``), so a restart of anything — coordinator, worker, machine —
           loses at most the in-flight work of a dead worker.
- results: one compact row per searched star, for the dashboard. The full output of each
           task is a parquet file under the job's results directory.
- annotations: facts added to results after the search, keyed by (job, object, kind);
           e.g. kind "known" = the known-object check (status + catalogue matches).
           Re-running a check overwrites its own rows and nothing else.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
import threading
import time
from contextlib import contextmanager
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS jobs (
    id          TEXT PRIMARY KEY,
    kind        TEXT NOT NULL,
    description TEXT NOT NULL DEFAULT '',
    config      TEXT NOT NULL DEFAULT '{}',
    status      TEXT NOT NULL DEFAULT 'active',   -- active | paused | cancelled
    priority    INTEGER NOT NULL DEFAULT 0,
    created     REAL NOT NULL
);
CREATE TABLE IF NOT EXISTS tasks (
    id            TEXT PRIMARY KEY,
    job_id        TEXT NOT NULL REFERENCES jobs(id),
    kind          TEXT NOT NULL,
    payload       TEXT NOT NULL,
    status        TEXT NOT NULL DEFAULT 'pending',  -- pending | leased | done | failed | cancelled
    requires_gpu  INTEGER NOT NULL DEFAULT 0,
    prefers_gpu   INTEGER NOT NULL DEFAULT 0,
    priority      INTEGER NOT NULL DEFAULT 0,
    attempts      INTEGER NOT NULL DEFAULT 0,
    max_attempts  INTEGER NOT NULL DEFAULT 3,
    worker_id     TEXT,
    lease_expires REAL,
    created       REAL NOT NULL,
    started       REAL,
    finished      REAL,
    runtime_s     REAL,
    error         TEXT,
    summary       TEXT,
    result_path   TEXT,
    code_version  TEXT
);
CREATE INDEX IF NOT EXISTS tasks_claim ON tasks(status, priority, created);
CREATE INDEX IF NOT EXISTS tasks_job ON tasks(job_id, status);
CREATE INDEX IF NOT EXISTS tasks_finished ON tasks(finished);
CREATE TABLE IF NOT EXISTS workers (
    id         TEXT PRIMARY KEY,
    hostname   TEXT NOT NULL,
    info       TEXT NOT NULL DEFAULT '{}',
    stats      TEXT NOT NULL DEFAULT '{}',
    first_seen REAL NOT NULL,
    last_seen  REAL NOT NULL,
    command    TEXT                      -- pending instruction for the worker: drain | stop
);
CREATE TABLE IF NOT EXISTS results (
    job_id      TEXT NOT NULL,
    object_id   INTEGER NOT NULL,
    task_id     TEXT NOT NULL,
    disposition TEXT,
    snr         REAL,
    period      REAL,
    depth       REAL,
    duration    REAL,
    flags       TEXT,
    extra       TEXT,
    plot        TEXT,
    PRIMARY KEY (job_id, object_id)
);
CREATE INDEX IF NOT EXISTS results_disp ON results(job_id, disposition, snr);
CREATE INDEX IF NOT EXISTS results_task ON results(task_id);
CREATE TABLE IF NOT EXISTS annotations (
    job_id    TEXT NOT NULL,
    object_id INTEGER NOT NULL,
    kind      TEXT NOT NULL,
    status    TEXT,
    detail    TEXT,
    updated   REAL NOT NULL,
    PRIMARY KEY (job_id, object_id, kind)
);
CREATE TABLE IF NOT EXISTS events (
    id        INTEGER PRIMARY KEY AUTOINCREMENT,
    ts        REAL NOT NULL,
    level     TEXT NOT NULL,
    worker_id TEXT,
    task_id   TEXT,
    message   TEXT NOT NULL
);
"""

TERMINAL = ("done", "failed", "cancelled")


def task_id_for(job_id, kind, payload):
    blob = json.dumps([job_id, kind, payload], sort_keys=True, separators=(",", ":"))
    return hashlib.sha1(blob.encode()).hexdigest()[:20]


class Store:
    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._local = threading.local()
        self._conn().executescript(SCHEMA)   # executescript manages its own transaction

    def _conn(self):
        c = getattr(self._local, "conn", None)
        if c is None:
            c = sqlite3.connect(self.path, timeout=30, isolation_level=None, check_same_thread=False)
            c.row_factory = sqlite3.Row
            c.execute("PRAGMA journal_mode=WAL")
            c.execute("PRAGMA synchronous=NORMAL")
            c.execute("PRAGMA busy_timeout=30000")
            self._local.conn = c
        return c

    @contextmanager
    def tx(self):
        """An IMMEDIATE transaction: takes the write lock up front, so claims never race."""
        c = self._conn()
        c.execute("BEGIN IMMEDIATE")
        try:
            yield c
            c.execute("COMMIT")
        except BaseException:
            c.execute("ROLLBACK")
            raise

    def query(self, sql, args=()):
        return [dict(r) for r in self._conn().execute(sql, args).fetchall()]

    def event(self, message, level="info", worker_id=None, task_id=None, c=None):
        sql = "INSERT INTO events(ts, level, worker_id, task_id, message) VALUES (?,?,?,?,?)"
        (c or self._conn()).execute(sql, (time.time(), level, worker_id, task_id, message))

    # ------------------------------------------------------------------ jobs

    def submit(self, job_id, kind, payloads, description="", config=None, priority=0,
               requires_gpu=False, prefers_gpu=False, max_attempts=3):
        """Create the job if needed and add any tasks not already present. Returns #new tasks."""
        now = time.time()
        rows = []
        for p in payloads:
            tid = task_id_for(job_id, kind, p)
            rows.append((tid, job_id, kind, json.dumps(p, sort_keys=True), int(requires_gpu),
                         int(prefers_gpu), priority, max_attempts, now))
        with self.tx() as c:
            c.execute("INSERT OR IGNORE INTO jobs(id, kind, description, config, priority, created)"
                      " VALUES (?,?,?,?,?,?)",
                      (job_id, kind, description, json.dumps(config or {}, sort_keys=True), priority, now))
            before = c.execute("SELECT COUNT(*) FROM tasks WHERE job_id=?", (job_id,)).fetchone()[0]
            c.executemany("INSERT OR IGNORE INTO tasks(id, job_id, kind, payload, requires_gpu,"
                          " prefers_gpu, priority, max_attempts, created) VALUES (?,?,?,?,?,?,?,?,?)", rows)
            after = c.execute("SELECT COUNT(*) FROM tasks WHERE job_id=?", (job_id,)).fetchone()[0]
            added = after - before
            self.event(f"job {job_id}: submitted {len(rows)} tasks ({added} new)", c=c)
        return added

    def set_job_status(self, job_id, status):
        with self.tx() as c:
            c.execute("UPDATE jobs SET status=? WHERE id=?", (status, job_id))
            if status == "cancelled":
                c.execute("UPDATE tasks SET status='cancelled' WHERE job_id=? AND status='pending'", (job_id,))
            self.event(f"job {job_id}: {status}", c=c)

    def retry_failed(self, job_id):
        with self.tx() as c:
            n = c.execute("UPDATE tasks SET status='pending', attempts=0, error=NULL, worker_id=NULL"
                          " WHERE job_id=? AND status IN ('failed','cancelled')", (job_id,)).rowcount
            if n:
                c.execute("UPDATE jobs SET status='active' WHERE id=? AND status='cancelled'", (job_id,))
            self.event(f"job {job_id}: requeued {n} failed/cancelled tasks", c=c)
        return n

    def set_job_priority(self, job_id, priority):
        """Jobs are claimed in order of job priority, then task priority, then age."""
        with self.tx() as c:
            c.execute("UPDATE jobs SET priority=? WHERE id=?", (int(priority), job_id))
            self.event(f"job {job_id}: priority set to {int(priority)}", c=c)

    def rerun_tasks(self, job_id, task_ids):
        """Requeue finished tasks (e.g. after a transient failure degraded their results).
        Their results are replaced when they complete again."""
        with self.tx() as c:
            n = 0
            for tid in task_ids:
                n += c.execute("UPDATE tasks SET status='pending', attempts=0, error=NULL, worker_id=NULL"
                               " WHERE job_id=? AND id=? AND status IN ('done','failed')", (job_id, tid)).rowcount
            if n:
                c.execute("UPDATE jobs SET status='active' WHERE id=? AND status!='active'", (job_id,))
            self.event(f"job {job_id}: {n} finished tasks requeued to run again", c=c)
        return n

    def job_config(self, job_id):
        r = self.query("SELECT config FROM jobs WHERE id=?", (job_id,))
        return json.loads(r[0]["config"]) if r else None

    # ------------------------------------------------------------------ workers

    def register_worker(self, worker_id, hostname, info):
        """(Re)register a worker. A worker that registers is running nothing, so any tasks
        still leased to its id are from a previous run that died: requeue them now rather
        than waiting for the lease to expire."""
        now = time.time()
        with self.tx() as c:
            c.execute("UPDATE tasks SET lease_expires=0 WHERE worker_id=? AND status='leased'", (worker_id,))
            c.execute("INSERT INTO workers(id, hostname, info, first_seen, last_seen) VALUES (?,?,?,?,?)"
                      " ON CONFLICT(id) DO UPDATE SET hostname=excluded.hostname, info=excluded.info,"
                      " last_seen=excluded.last_seen, command=NULL",
                      (worker_id, hostname, json.dumps(info), now, now))
            self._reap(c, now)
            self.event(f"worker {hostname} connected ({info.get('slots')} slots"
                       f"{', GPU ' + info['gpu'] if info.get('gpu') else ''})", worker_id=worker_id, c=c)

    def heartbeat(self, worker_id, running, stats, lease_s):
        """Extend leases on the worker's running tasks. Returns (command, tasks no longer ours)."""
        now = time.time()
        with self.tx() as c:
            c.execute("UPDATE workers SET last_seen=?, stats=? WHERE id=?", (now, json.dumps(stats), worker_id))
            lost = []
            for tid in running:
                n = c.execute("UPDATE tasks SET lease_expires=? WHERE id=? AND worker_id=? AND status='leased'",
                              (now + lease_s, tid, worker_id)).rowcount
                if n == 0:
                    lost.append(tid)
            row = c.execute("SELECT command FROM workers WHERE id=?", (worker_id,)).fetchone()
        return (row["command"] if row else None), lost

    def forget_worker(self, worker_id, online_s):
        """Remove a worker from the table. Refused while it is online or holds leases, so
        nothing in flight is orphaned; its finished work and history stay."""
        with self.tx() as c:
            w = c.execute("SELECT last_seen FROM workers WHERE id=?", (worker_id,)).fetchone()
            if w is None:
                return "unknown worker"
            if time.time() - w["last_seen"] < online_s:
                return "worker is online; drain or stop it first"
            n = c.execute("SELECT COUNT(*) FROM tasks WHERE worker_id=? AND status='leased'", (worker_id,)).fetchone()[0]
            if n:
                return f"worker still holds {n} leases; wait for the reaper to requeue them"
            c.execute("DELETE FROM workers WHERE id=?", (worker_id,))
            self.event(f"worker {worker_id} removed", worker_id=worker_id, c=c)
        return None

    # ------------------------------------------------------------------ annotations
    def annotate(self, job_id, kind, rows):
        """rows: [(object_id, status, detail_dict)]; replaces this kind's rows for those objects."""
        now = time.time()
        with self.tx() as c:
            c.executemany("INSERT OR REPLACE INTO annotations(job_id, object_id, kind, status, detail, updated)"
                          " VALUES (?,?,?,?,?,?)",
                          [(job_id, int(o), kind, st, json.dumps(d), now) for o, st, d in rows])
            self.event(f"{job_id}: {len(rows)} '{kind}' annotations updated", c=c)

    def set_worker_command(self, worker_id, command):
        with self.tx() as c:
            c.execute("UPDATE workers SET command=? WHERE id=?", (command, worker_id))

    # ------------------------------------------------------------------ tasks

    def claim(self, worker_id, kinds, n_cpu, n_gpu, lease_s):
        """Lease up to n_cpu + n_gpu pending tasks the worker can run.

        GPU slots take requires_gpu tasks first, then prefers_gpu ones; CPU slots never take
        requires_gpu tasks and take prefers_gpu ones only when nothing else is waiting.
        """
        now = time.time()
        claimed = []
        kinds = list(kinds)
        if not kinds or (n_cpu <= 0 and n_gpu <= 0):
            return claimed
        qk = ",".join("?" * len(kinds))
        base = (f"SELECT t.* FROM tasks t JOIN jobs j ON j.id = t.job_id WHERE t.status='pending'"
                f" AND j.status='active' AND t.kind IN ({qk})")
        order = " ORDER BY j.priority DESC, t.priority DESC, t.created, t.id LIMIT ?"
        with self.tx() as c:
            def take(where, n, gpu):
                if n <= 0:
                    return 0
                rows = c.execute(base + where + order, (*kinds, n)).fetchall()
                for r in rows:
                    c.execute("UPDATE tasks SET status='leased', worker_id=?, lease_expires=?, started=?,"
                              " attempts=attempts+1 WHERE id=?", (worker_id, now + lease_s, now, r["id"]))
                    d = dict(r)
                    d["payload"] = json.loads(d["payload"])
                    d["gpu"] = gpu
                    d["attempts"] += 1
                    claimed.append(d)
                return len(rows)

            g = take(" AND t.requires_gpu=1", n_gpu, True)
            g += take(" AND t.requires_gpu=0 AND t.prefers_gpu=1", n_gpu - g, True)
            take(" AND t.requires_gpu=0 AND t.prefers_gpu=0", n_gpu - g, True)
            m = take(" AND t.requires_gpu=0 AND t.prefers_gpu=0", n_cpu, False)
            take(" AND t.requires_gpu=0 AND t.prefers_gpu=1", n_cpu - m, False)
            c.execute("UPDATE workers SET last_seen=? WHERE id=?", (now, worker_id))
        return claimed

    def complete(self, task_id, worker_id, result_path, summary, results, runtime_s, code_version):
        """Mark a task done. Idempotent: a duplicate completion (e.g. after a lease expired and
        another worker also finished it) is accepted once and ignored afterwards."""
        now = time.time()
        with self.tx() as c:
            r = c.execute("SELECT job_id, status FROM tasks WHERE id=?", (task_id,)).fetchone()
            if r is None:
                return False
            if r["status"] in ("done", "cancelled"):
                return False
            c.execute("UPDATE tasks SET status='done', finished=?, runtime_s=?, summary=?, result_path=?,"
                      " worker_id=?, lease_expires=NULL, error=NULL, code_version=? WHERE id=?",
                      (now, runtime_s, json.dumps(summary or {}), result_path, worker_id, code_version, task_id))
            if results:
                c.executemany(
                    "INSERT OR REPLACE INTO results(job_id, object_id, task_id, disposition, snr, period,"
                    " depth, duration, flags, extra, plot) VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                    [(r["job_id"], int(x["object_id"]), task_id, x.get("disposition"), _f(x.get("snr")),
                      _f(x.get("period")), _f(x.get("depth")), _f(x.get("duration")), x.get("flags"),
                      json.dumps(x.get("extra") or {}), x.get("plot")) for x in results])
        return True

    def fail(self, task_id, worker_id, error, retryable=True):
        now = time.time()
        with self.tx() as c:
            r = c.execute("SELECT attempts, max_attempts, status FROM tasks WHERE id=?", (task_id,)).fetchone()
            if r is None or r["status"] in TERMINAL:
                return
            final = (not retryable) or r["attempts"] >= r["max_attempts"]
            c.execute("UPDATE tasks SET status=?, error=?, finished=?, worker_id=?, lease_expires=NULL"
                      " WHERE id=?", ("failed" if final else "pending", error[-8000:], now if final else None,
                                      worker_id, task_id))
            self.event(f"task {task_id} {'failed' if final else 'will retry'}: {error.strip().splitlines()[-1][:200]}",
                       level="error" if final else "warn", worker_id=worker_id, task_id=task_id, c=c)

    def release(self, task_ids, worker_id):
        """Give tasks back without counting an attempt (graceful worker shutdown)."""
        with self.tx() as c:
            for tid in task_ids:
                c.execute("UPDATE tasks SET status='pending', attempts=MAX(attempts-1,0), worker_id=NULL,"
                          " lease_expires=NULL WHERE id=? AND worker_id=? AND status='leased'", (tid, worker_id))

    def reap(self):
        """Requeue tasks whose lease expired (worker died or lost its connection)."""
        with self.tx() as c:
            return self._reap(c, time.time())

    def _reap(self, c, now):
        rows = c.execute("SELECT id, worker_id, attempts, max_attempts FROM tasks"
                         " WHERE status='leased' AND lease_expires < ?", (now,)).fetchall()
        for r in rows:
            final = r["attempts"] >= r["max_attempts"]
            c.execute("UPDATE tasks SET status=?, lease_expires=NULL, error=?, finished=? WHERE id=?",
                      ("failed" if final else "pending", "lease expired (worker lost)",
                       now if final else None, r["id"]))
            self.event(f"task {r['id']}: lease expired, {'failed' if final else 'requeued'}",
                       level="warn", worker_id=r["worker_id"], task_id=r["id"], c=c)
        return len(rows)

    # ------------------------------------------------------------------ reporting

    def job_summaries(self):
        jobs = self.query("SELECT * FROM jobs ORDER BY created DESC")
        counts = self.query("SELECT job_id, status, COUNT(*) AS n, SUM(runtime_s) AS cpu FROM tasks"
                            " GROUP BY job_id, status")
        by = {}
        for r in counts:
            by.setdefault(r["job_id"], {})[r["status"]] = r["n"]
        res = self.query("SELECT job_id, disposition, COUNT(*) AS n FROM results GROUP BY job_id, disposition")
        disp = {}
        for r in res:
            disp.setdefault(r["job_id"], {})[r["disposition"] or "none"] = r["n"]
        known = self.query("SELECT r.job_id, a.status, COUNT(*) AS n FROM results r JOIN annotations a"
                           " ON a.job_id=r.job_id AND a.object_id=r.object_id AND a.kind='known'"
                           " WHERE r.disposition='candidate' GROUP BY r.job_id, a.status")
        kn = {}
        for r in known:
            kn.setdefault(r["job_id"], {})[r["status"]] = r["n"]
        for j in jobs:
            j["candidates_known"] = kn.get(j["id"], {})
            j["config"] = json.loads(j["config"])
            j["counts"] = by.get(j["id"], {})
            j["total"] = sum(j["counts"].values())
            j["dispositions"] = disp.get(j["id"], {})
        eta = self.job_eta()
        for j in jobs:
            j["eta"] = eta.get(j["id"]) if (j["counts"].get("pending") or j["counts"].get("leased")) else None
        return jobs

    def job_eta(self, now=None, window_s=1800, min_tasks=10):
        """Estimated completion per unfinished job, from its own recent throughput: tasks done
        in the last 30 min (2 h if fewer than ``min_tasks``), with the workers it's running on.
        Workers are shared between jobs by priority, so the estimate holds only while the mix
        of jobs and workers stays as it is."""
        now = now or time.time()
        out = {}
        open_jobs = self.query("SELECT job_id, SUM(status='pending') AS pending, SUM(status='leased') AS leased"
                               " FROM tasks WHERE status IN ('pending','leased') GROUP BY job_id")
        for j in open_jobs:
            jid, left = j["job_id"], (j["pending"] or 0) + (j["leased"] or 0)
            for w in (window_s, 4 * window_s):
                r = self.query("SELECT COUNT(*) AS n, MIN(finished) AS t0 FROM tasks"
                               " WHERE job_id=? AND status IN ('done','failed') AND finished > ?", (jid, now - w))[0]
                if r["n"] >= min_tasks:
                    break
            workers = [x["worker_id"] for x in self.query(
                "SELECT DISTINCT worker_id FROM tasks WHERE job_id=? AND status='leased'", (jid,))]
            span = max(now - (r["t0"] or now), 60.0) if r["n"] else 0
            rate = r["n"] / span * 3600 if r["n"] >= 3 and span else 0.0
            out[jid] = {"remaining": left, "rate_per_h": rate, "window_s": w, "workers": workers,
                        "eta_s": left / rate * 3600 if rate > 0 else None,
                        "finish_at": now + left / rate * 3600 if rate > 0 else None,
                        "state": "running" if rate > 0 else ("starting" if workers else "waiting for workers")}
        # A job with no workers is (usually) queued behind higher-priority ones: say which.
        ahead = [(k, v["finish_at"]) for k, v in out.items() if v["finish_at"]]
        for v in out.values():
            if v["state"] == "waiting for workers" and ahead:
                v["behind"] = [k for k, _ in ahead]
                v["starts_at"] = max(t for _, t in ahead)
        return out

    def throughput(self, since, bucket_s=300):
        rows = self.query("SELECT CAST(finished / ? AS INTEGER) * ? AS b, kind, COUNT(*) AS n,"
                          " SUM(json_extract(summary, '$.n_objects')) AS objs FROM tasks"
                          " WHERE status='done' AND finished >= ? GROUP BY b, kind ORDER BY b",
                          (bucket_s, bucket_s, since))
        return rows


def _f(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return x if x == x else None
