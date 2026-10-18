#!/usr/bin/env python
"""Smoke test of the coordinator's dashboard: every read-only API route, for every job, then
every page in a headless browser, looking for HTTP errors and JavaScript errors.

    python scripts/smoke_dashboard.py http://127.0.0.1:8770      # the live dashboard
    python scripts/smoke_dashboard.py http://127.0.0.1:8771      # a release candidate

Exit code 0 when everything loads, 1 otherwise. Used by scripts/release_coordinator.py.
"""
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from urllib.parse import quote

import httpx

STATIC = Path(__file__).resolve().parents[1] / "src" / "lmc_transits" / "cluster" / "static"


def check_api(base, log=print):
    errors = []
    c = httpx.Client(base_url=base, timeout=180)

    def get(path, kind="json"):
        t = time.time()
        try:
            r = c.get(path)
        except httpx.HTTPError as e:
            errors.append(f"{path}: {e!r}")
            return None
        dt = time.time() - t
        if r.status_code >= 400 and not (r.status_code == 404 and kind == "maybe"):
            errors.append(f"{path}: HTTP {r.status_code} {r.text[:200]}")
            return None
        if dt > 30:
            log(f"  slow: {path} {dt:.0f}s")
        if r.status_code == 404:
            return None
        return r.json() if kind in ("json", "maybe") else r.text

    get("/", "text")
    for f in ("app.js", "guide.js", "sky.js", "style.css"):
        get(f"/static/{f}", "text")
    ov = get("/api/overview") or {}
    jobs = ov.get("jobs", [])
    log(f"  {len(jobs)} jobs")
    for j in jobs:
        jid = quote(j["id"], safe="")
        get(f"/api/jobs/{jid}")
        get(f"/api/results?job={jid}&limit=50")
        get(f"/api/results?job={jid}&limit=20&disposition=candidate&vet=pass")
        if j.get("kind") == "tess_search":
            sky = get(f"/api/sky/{jid}")
            get(f"/api/sky/{jid}/live?since=0")
            get(f"/api/findings/{jid}", "maybe")
            fu = get(f"/api/followup/{jid}", "maybe")
            for name in (fu or {}).get("files", [])[:3] if isinstance(fu, dict) else []:
                get(f"/api/followup/{jid}/{quote(name)}", "maybe")
            if sky and sky.get("sid"):
                get(f"/api/star/{sky['sid'][0]}")
    get("/api/results?limit=50")
    for d in (get("/api/guide") or {}).get("docs", []):
        get(f"/api/guide/{quote(d)}", "text")
    for b in ("worker.sh", "worker.ps1", "com.lmc-transits.worker.plist"):
        get(f"/bootstrap/{b}", "text")
    get("/dist/info")
    return errors, jobs


def check_js(log=print):
    node = shutil.which("node")
    if not node:
        log("  (node not found: skipping JS syntax check)")
        return []
    errors = []
    for f in STATIC.glob("*.js"):
        r = subprocess.run([node, "--check", str(f)], capture_output=True, text=True)
        if r.returncode:
            errors.append(f"{f.name}: {r.stderr.strip()[:300]}")
    return errors


def check_pages(base, jobs, log=print):
    chrome = next((shutil.which(b) for b in ("google-chrome", "chromium", "chromium-browser") if shutil.which(b)), None)
    if not chrome:
        log("  (no Chrome/Chromium: skipping page rendering)")
        return []
    search = [j["id"] for j in jobs if j.get("kind") == "tess_search"]
    pages = ["#/", "#/candidates", "#/shortlist", "#/findings", "#/guide", "#/guide/vetting"]
    pages += [f"#/job/{quote(jobs[0]['id'], safe='')}"] if jobs else []
    pages += [f"#/sky/{quote(search[0], safe='')}"] if search else []
    errors = []
    with tempfile.TemporaryDirectory() as prof:
        for p in pages:
            r = subprocess.run([chrome, "--headless=new", f"--user-data-dir={prof}", "--use-gl=swiftshader",
                                "--enable-unsafe-swiftshader", "--enable-logging=stderr", "--v=0",
                                "--virtual-time-budget=15000", "--dump-dom", f"{base}/{p}"],
                               capture_output=True, text=True, timeout=180)
            console = [ln for ln in r.stderr.splitlines() if "CONSOLE" in ln and
                       re.search(r"Uncaught|Error|TypeError|is not defined|Failed to load", ln)]
            dom = r.stdout
            if console:
                errors.append(f"page {p}: " + " | ".join(ln.split("] ", 1)[-1][:200] for ln in console[:3]))
            if re.search(r"Internal Server Error|>\s*5\d\d [{<]", dom):
                errors.append(f"page {p}: server error shown on the page")
            if 'id="view"' in dom and re.search(r'id="view"[^>]*>\s*</', dom):
                errors.append(f"page {p}: rendered empty")
    return errors


def main(base):
    base = base.rstrip("/")
    print(f"smoke test of {base}")
    print("- API")
    errors, jobs = check_api(base)
    print("- JS syntax")
    errors += check_js()
    print("- pages")
    errors += check_pages(base, jobs)
    if errors:
        print(f"FAILED ({len(errors)}):")
        for e in errors:
            print("  ", e)
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8770"))
