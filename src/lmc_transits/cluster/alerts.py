"""Alerts from the coordinator: a job finished, a worker went offline, failures are piling
up, a new candidate survived vetting. Sent to the webhooks in
~/.config/lmc-transits/alerts.json; nothing is sent until that file exists:

    {"webhooks": ["https://ntfy.sh/<your-private-topic>",
                  "https://discord.com/api/webhooks/...",
                  "https://hooks.slack.com/services/..."],
     "events": ["job_done", "worker_offline", "failures", "candidate"]}   # optional; default all

ntfy (any URL that isn't Discord or Slack) gets a plain-text POST with a Title header;
Discord gets {"content": ...}; Slack gets {"text": ...}. Every alert is also written to the
coordinator's event log. Checked once a minute by the coordinator (not in smoke tests).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import httpx

from .client import CONFIG_DIR

CONFIG = CONFIG_DIR / "alerts.json"
EVENTS = ("job_done", "worker_offline", "failures", "candidate")
# Calibration, injection and control jobs aren't discoveries.
NOT_SCIENCE = ("calib-", "inject-", "control-")
FAIL_WINDOW_S, FAIL_COUNT = 600, 10


def load_config(path=CONFIG):
    try:
        cfg = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None
    hooks = [h for h in cfg.get("webhooks", []) if isinstance(h, str) and h.startswith("https://")]
    if not hooks:
        return None
    return {"webhooks": hooks, "events": set(cfg.get("events") or EVENTS)}


def send(url, title, message, timeout=10):
    if "discord.com/api/webhooks" in url:
        r = httpx.post(url, json={"content": f"**{title}**\n{message}"}, timeout=timeout)
    elif "hooks.slack.com" in url:
        r = httpx.post(url, json={"text": f"*{title}*\n{message}"}, timeout=timeout)
    else:
        r = httpx.post(url, content=message.encode(), headers={"Title": title}, timeout=timeout)
    r.raise_for_status()


class Alerter:
    """Remembers what it has already announced (state file next to the queue database), so a
    restart doesn't repeat alerts."""

    def __init__(self, store, state_path, online_s=90, config_path=CONFIG, sender=send):
        self.store, self.state_path, self.online_s = store, Path(state_path), online_s
        self.config_path, self.sender = config_path, sender
        try:
            self.state = json.loads(self.state_path.read_text())
        except (OSError, ValueError):
            self.state = {}
        if not self.state:        # first run: don't announce the whole history
            self.state = self._snapshot()
            self._save()

    def _save(self):
        tmp = self.state_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.state))
        tmp.replace(self.state_path)

    def _snapshot(self):
        return {"done_jobs": sorted(self._done_jobs()), "offline": sorted(self._offline()),
                "candidate_since": time.time(), "failures_alerted": 0.0}

    def _done_jobs(self):
        rows = self.store.query("SELECT job_id, SUM(status IN ('pending','leased')) AS open, COUNT(*) AS n"
                                " FROM tasks GROUP BY job_id")
        return {r["job_id"] for r in rows if not r["open"] and r["n"]}

    def _offline(self):
        now = time.time()
        return {w["id"] for w in self.store.query("SELECT id, last_seen FROM workers")
                if now - w["last_seen"] > self.online_s}

    def check(self):
        """One pass: returns the alerts (title, message) it sent."""
        cfg = load_config(self.config_path)
        out = []
        now = time.time()
        done = self._done_jobs()
        for j in sorted(done - set(self.state["done_jobs"])):
            c = {r["status"]: r["n"] for r in self.store.query(
                "SELECT status, COUNT(*) AS n FROM tasks WHERE job_id=? GROUP BY status", (j,))}
            out.append(("job_done", f"Job finished: {j}",
                        f"{c.get('done', 0)} done, {c.get('failed', 0)} failed, {c.get('cancelled', 0)} cancelled"))
        offline = self._offline()
        recent = {w["id"] for w in self.store.query("SELECT id FROM workers WHERE last_seen > ?", (now - 86400,))}
        for w in sorted((offline - set(self.state["offline"])) & recent):
            n = self.store.query("SELECT COUNT(*) AS n FROM tasks WHERE worker_id=? AND status='leased'", (w,))[0]["n"]
            out.append(("worker_offline", f"Worker offline: {w}",
                        f"no heartbeat for {self.online_s} s; {n} task(s) will be requeued when their leases expire"))
        # Failures and retries, from the event log (a retried task has no finish time).
        fails = self.store.query("SELECT message FROM events WHERE ts > ? AND message LIKE 'task %'"
                                 " AND (message LIKE '% failed: %' OR message LIKE '% will retry: %') ORDER BY id DESC",
                                 (now - FAIL_WINDOW_S,))
        if len(fails) >= FAIL_COUNT and now - self.state["failures_alerted"] > 3600:
            out.append(("failures", f"{len(fails)} task failures in {FAIL_WINDOW_S // 60} min",
                        f"latest: {fails[0]['message'][:240]}"))
            self.state["failures_alerted"] = now
        rows = self.store.query(
            "SELECT v.job_id, v.object_id, v.status, k.status AS known, r.period, r.snr, r.depth"
            " FROM annotations v JOIN annotations k ON k.job_id=v.job_id AND k.object_id=v.object_id AND k.kind='known'"
            " JOIN results r ON r.job_id=v.job_id AND r.object_id=v.object_id"
            " WHERE v.kind='vet' AND v.updated > ? AND v.status IN ('pass','warn')"
            " AND k.status IN ('new','known_host') AND r.disposition='candidate'", (self.state["candidate_since"],))
        for r in rows:
            if r["job_id"].startswith(NOT_SCIENCE):
                continue
            out.append(("candidate", f"Candidate survived vetting: TIC {r['object_id']}",
                        f"{r['job_id']}: vetting {r['status']}, P = {r['period']:.4f} d, depth {1e6 * (r['depth'] or 0):.0f} ppm, "
                        f"SNR {r['snr']:.1f}. Not in any catalogue. Check the Shortlist."))
        self.state.update(done_jobs=sorted(done), offline=sorted(offline), candidate_since=now)
        self._save()
        sent = []
        for kind, title, msg in out:
            self.store.event(f"alert: {title}: {msg}", level="warn" if kind in ("worker_offline", "failures") else "info")
            if cfg and kind in cfg["events"]:
                for url in cfg["webhooks"]:
                    try:
                        self.sender(url, title, msg)
                    except Exception as e:      # an unreachable webhook must not stop the coordinator
                        self.store.event(f"alert not delivered ({e.__class__.__name__})", level="warn")
                sent.append((title, msg))
        return out
