#!/usr/bin/env python
"""Release the committed code (git HEAD) to the running coordinator, without breaking it.

    python scripts/release_coordinator.py              # test, smoke-test, switch, verify
    python scripts/release_coordinator.py --rollback   # back to the previous release
    python scripts/release_coordinator.py --status

The live coordinator (dashboard + task queue on :8770) runs from a snapshot of a commit in
~/.local/share/lmc-transits/coordinator/current, not from this working tree. Editing files
here therefore changes nothing that's running, for the dashboard or the workers (they
install the code the coordinator serves). A release:

1. snapshots HEAD (git archive) into releases/<commit>/tree and installs it into its own venv;
2. runs the unit tests in the snapshot;
3. starts the snapshot on a spare port against a *copy* of the queue database (no reaper),
   and runs scripts/smoke_dashboard.py on it: every API route for every job, JS syntax,
   every page in headless Chrome;
4. only then points `current` at it and restarts the coordinator service, checks the live
   site, and rolls back automatically if it doesn't come up.

Uncommitted changes are not released (commit them first).
"""
import argparse
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import httpx

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("LMC_COORD_HOME", Path.home() / ".local/share/lmc-transits/coordinator"))
DATA = Path(os.environ.get("LMC_TRANSITS_DATA", Path.home() / "fast" / "astro-scratch" / "lmc-transits"))
SERVICE = "lmc-coordinator"
LIVE = "http://127.0.0.1:8770"
STAGE_PORT = 8771
KEEP = 5


def sh(*cmd, **kw):
    print("  $", " ".join(str(c) for c in cmd), flush=True)
    return subprocess.run([str(c) for c in cmd], check=True, **kw)


def head():
    return subprocess.run(["git", "-C", REPO, "rev-parse", "--short=10", "HEAD"],
                          capture_output=True, text=True, check=True).stdout.strip()


def build(commit, skip_tests=False):
    rel = BASE / "releases" / commit
    tree, venv = rel / "tree", rel / "venv"
    if (rel / "ok").exists():
        print(f"release {commit} already built and tested")
        return rel
    if rel.exists():
        shutil.rmtree(rel)
    tree.mkdir(parents=True)
    print(f"1. snapshot of {commit}")
    archive = subprocess.run(["git", "-C", REPO, "archive", "HEAD"], capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", tree], input=archive, check=True)
    (tree / "src/lmc_transits/_build.py").write_text(f'CODE_VERSION = "{commit}"\n')
    sh("uv", "venv", "--quiet", "--python", "3.12", venv)
    sh("uv", "pip", "install", "--quiet", "--python", venv / "bin/python", "-e", f"{tree}[server,dev]")
    if not skip_tests:
        print("2. unit tests")
        sh(venv / "bin/python", "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider", "tests", cwd=tree)
    return rel


def smoke(rel):
    print("3. smoke test on a copy of the queue")
    with tempfile.TemporaryDirectory(dir=DATA / "cluster") as tmp:
        db = Path(tmp) / "coordinator.sqlite"
        src = sqlite3.connect(DATA / "cluster" / "coordinator.sqlite")
        dst = sqlite3.connect(db)
        src.backup(dst)
        src.close(), dst.close()
        env = {**os.environ, "LMC_DOCS_DIR": str(REPO / "docs")}
        proc = subprocess.Popen([rel / "venv/bin/lmc", "coordinator", "serve", "--host", "127.0.0.1",
                                 "--port", str(STAGE_PORT), "--db", db, "--no-reaper"], env=env, cwd=rel / "tree")
        try:
            url = f"http://127.0.0.1:{STAGE_PORT}"
            if not wait_up(url, 60):
                raise SystemExit("release candidate did not start")
            rc = subprocess.run([rel / "venv/bin/python", rel / "tree/scripts/smoke_dashboard.py", url]).returncode
            if rc:
                raise SystemExit("smoke test failed: not releasing")
        finally:
            proc.terminate()
            proc.wait(20)


def wait_up(url, seconds):
    t = time.time()
    while time.time() - t < seconds:
        try:
            if httpx.get(f"{url}/api/overview", timeout=10).status_code == 200:
                return True
        except httpx.HTTPError:
            pass
        time.sleep(1)
    return False


def current():
    p = BASE / "current"
    return p.resolve().name if p.is_symlink() else None


def switch(commit):
    link, tmp = BASE / "current", BASE / "current.tmp"
    prev = current()
    if prev and prev != commit:
        (BASE / "previous").write_text(prev)
    if tmp.is_symlink():
        tmp.unlink()
    tmp.symlink_to(BASE / "releases" / commit)
    os.replace(tmp, link)
    unit = BASE / "releases" / commit / "tree/deploy/systemd" / f"{SERVICE}.service"
    installed = Path.home() / ".config/systemd/user" / f"{SERVICE}.service"
    if unit.exists() and (not installed.exists() or installed.read_text() != unit.read_text()):
        shutil.copy(unit, installed)
        sh("systemctl", "--user", "daemon-reload")
    sh("systemctl", "--user", "restart", SERVICE)
    return prev


def release(skip_tests=False):
    commit = head()
    dirty = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--", "src", "pyproject.toml"],
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        print("note: uncommitted changes under src/ are NOT part of this release:\n" + dirty)
    if current() == commit:
        print(f"{commit} is already live")
        return
    rel = build(commit, skip_tests)
    smoke(rel)
    (rel / "ok").touch()
    print(f"4. switching the live coordinator to {commit}")
    prev = switch(commit)
    if not wait_up(LIVE, 90):
        print("live coordinator didn't come up: rolling back")
        if prev:
            switch(prev)
        raise SystemExit(1)
    print(f"released {commit} (previous: {prev}); rollback: python scripts/release_coordinator.py --rollback")
    prune()


def prune():
    rels = sorted((BASE / "releases").iterdir(), key=lambda p: p.stat().st_mtime, reverse=True)
    keep = {current(), (BASE / "previous").read_text().strip() if (BASE / "previous").exists() else None}
    for p in rels[KEEP:]:
        if p.name not in keep:
            shutil.rmtree(p, ignore_errors=True)


def rollback():
    p = BASE / "previous"
    if not p.exists():
        raise SystemExit("no previous release recorded")
    prev = p.read_text().strip()
    print(f"rolling back to {prev}")
    switch(prev)
    print("up" if wait_up(LIVE, 90) else "NOT up: check journalctl --user -u lmc-coordinator")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rollback", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--skip-tests", action="store_true", help="skip the unit tests (smoke test still runs)")
    a = ap.parse_args()
    BASE.mkdir(parents=True, exist_ok=True)
    if a.status:
        print("live:", current(), "| HEAD:", head())
    elif a.rollback:
        rollback()
    else:
        release(a.skip_tests)


if __name__ == "__main__":
    sys.exit(main())
