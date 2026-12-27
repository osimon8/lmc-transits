"""Command-line entry point: ``lmc <command>``. Run ``lmc -h`` for the list."""

from __future__ import annotations

import argparse
import json
import os
import secrets
import sys


def _coord(args):
    from .cluster.client import Coordinator
    return Coordinator(getattr(args, "coordinator", None))


# ---------------------------------------------------------------- coordinator
def cmd_coord_init(args):
    from .cluster.client import CONFIG_DIR
    p = CONFIG_DIR / "token"
    if p.exists() and not args.force:
        print(f"token already exists at {p} (use --force to replace it; workers then need the new one)")
        return
    CONFIG_DIR.mkdir(parents=True, exist_ok=True)
    p.write_text(secrets.token_urlsafe(32) + "\n")
    os.chmod(p, 0o600)
    print(f"wrote {p}; copy it to each worker machine (same path) or pass LMC_TOKEN")


def cmd_coord_serve(args):
    from .cluster.server import serve
    serve(args.host, args.port, db_path=args.db, reaper=not args.no_reaper)


def cmd_worker(args):
    from .cluster.worker import main
    sys.exit(main(args))


# ---------------------------------------------------------------- jobs
def cmd_jobs(args):
    d = _coord(args).get("/api/overview").json()
    for j in d["jobs"]:
        c = j["counts"]
        print(f"{j['id']:<28} {j['kind']:<16} {j['status']:<9} done {c.get('done', 0):>6}/{j['total']:<6}"
              f" running {c.get('leased', 0):>4}  failed {c.get('failed', 0):>4}  {j['dispositions']}")
    online = [w for w in d["workers"] if w["online"]]
    print(f"\n{len(online)} workers online: " + ", ".join(f"{w['id']} ({w['info']['slots']}c/{w['info']['gpu_slots']}g)" for w in online))


def cmd_job_action(args):
    body = {"action": args.action}
    if args.action == "priority":
        if args.value is None:
            sys.exit("usage: lmc job <id> priority <number>")
        body["priority"] = args.value
    r = _coord(args).post(f"/api/jobs/{args.job}/action", json=body).json()
    print(r)


def cmd_node(args):
    """Drain / stop / resume / forget a worker node."""
    import httpx
    c = _coord(args)
    try:
        if args.action == "forget":
            c.delete(f"/api/workers/{args.worker}")
        else:
            cmd = {"drain": "drain", "stop": "stop", "resume": None}[args.action]
            c.post(f"/api/workers/{args.worker}/command", json={"command": cmd})
    except httpx.HTTPStatusError as e:
        sys.exit(f"refused: {e.response.json().get('detail', e.response.text)}")
    print(f"{args.worker}: {args.action} ok")


def cmd_test_job(args):
    payloads = [{"seconds": args.seconds, "i": i} for i in range(args.n)]
    print(_coord(args).submit(args.job, "sleep", payloads, description="cluster smoke test"))


# ---------------------------------------------------------------- Track B (simulations)
def cmd_sim_submit(args):
    import pyarrow.parquet as pq

    from . import config
    import numpy as np
    ids = np.sort(pq.read_table(config.DATA_DIR / args.dataset / "objects.parquet", columns=["object_id"])
                  .column(0).to_numpy())
    if args.limit:
        ids = ids[:args.limit]
    payloads = [{"dataset": args.dataset, "lo": int(ids[i]), "hi": int(ids[min(i + args.batch, len(ids)) - 1])}
                for i in range(0, len(ids), args.batch)]
    cfg = {"backend": args.backend}
    # Vet with the dataset's own distance and extinction (stellar radii from magnitudes).
    import json
    from .simulate.stars import EXT_COEFF, SYSTEMS
    meta = json.loads((config.DATA_DIR / args.dataset / "meta.json").read_text())
    system = meta["config"].get("system", "lmc")
    if system != "lmc":
        p = SYSTEMS[system]
        cfg["vet"] = {"distance_modulus": p["dm"], "a_r": round(EXT_COEFF["r"] * p["ebv"], 3)}
    print(_coord(args).submit(args.job or f"{args.dataset}-search", "sim_search", payloads,
                              description=f"Rubin-sim search of {args.dataset}", config=cfg, prefers_gpu=True))


# ---------------------------------------------------------------- Track A (halo x TESS)
def cmd_halo_targets(args):
    from .halo.gaia import build_targets
    t = build_targets(refresh=args.refresh)
    print(t["population"].value_counts().to_string())


def cmd_halo_inventory(args):
    from .halo.jobs import submit_inventory
    submit_inventory(_coord(args), args.job, args.batch)


def cmd_halo_search(args):
    from .halo.jobs import submit_search
    cfg = json.loads(args.config) if args.config else None
    submit_search(_coord(args), args.inventory_job, args.job, cfg)


def cmd_halo_run(args):
    """Whole Track A pipeline; safe to re-run after any interruption."""
    from .halo.jobs import known_check, submit_inventory, submit_search, wait_for_job
    c = _coord(args)
    submit_inventory(c, args.inventory_job, args.batch)
    wait_for_job(c, args.inventory_job)
    submit_search(c, args.inventory_job, args.job)
    wait_for_job(c, args.job)
    known_check(c, args.job)
    print("done; see the dashboard Results page, or `lmc halo collect`")


def cmd_halo_null(args):
    from .halo.jobs import submit_null
    submit_null(_coord(args), args.real_job, args.job, args.mode, args.inventory_job)


def cmd_halo_vet(args):
    from .halo.jobs import submit_vet
    kw = {}
    if args.disposition:
        kw["dispositions"] = tuple(args.disposition.split(","))
    if args.status:
        kw["statuses"] = tuple(args.status.split(","))
    submit_vet(_coord(args), args.job, args.vet_job, args.inventory_job, **kw)


def cmd_halo_vet_report(args):
    from .halo.jobs import vet_report
    vet_report(_coord(args), args.job, args.vet_job, args.null_job)


def cmd_halo_v2(args):
    from .halo.jobs import submit_halo_v2
    submit_halo_v2(_coord(args))


def cmd_halo_control(args):
    from .halo.jobs import submit_control
    submit_control(_coord(args))


def cmd_halo_inject(args):
    from .halo.jobs import completeness, submit_inject
    if args.report:
        completeness(args.job)
    else:
        submit_inject(_coord(args), args.job, stars_per_population=args.stars, planets_per_star=args.planets)


def cmd_halo_followup(args):
    from .halo import followup
    if args.tics:
        tics = [int(x) for x in args.tics.split(",")]
    else:
        import pandas as pd
        from . import config
        led = config.DATA_DIR / "jobs" / args.job / "vetting.parquet"
        v = pd.read_parquet(led)
        tics = v[v["known"].isin(["new", "known_host"]) & v["verdict"].isin(["pass", "warn"])]["object_id"].astype(int).tolist()
    followup.plan(tics, args.job, days=args.days)


def cmd_halo_regress(args):
    from .halo.regress import run
    sys.exit(0 if run() else 1)


def cmd_halo_injectvet(args):
    from .halo import injectvet
    if args.report:
        (injectvet.report_neb if args.kind == "neb" else injectvet.report)(_coord(args), job_id=args.job)
    else:
        injectvet.submit(_coord(args), job_id=args.job, n=args.n, seed=args.seed, kind=args.kind)


def cmd_halo_multi(args):
    from .halo import jobs
    if args.report:
        jobs.multi_report(args.job, args.out)
    else:
        jobs.submit_multi(_coord(args), args.job, args.inventory, args.out, multi=args.n)


def cmd_halo_single(args):
    from .halo import jobs
    if args.report:
        jobs.single_report(args.out)
    else:
        jobs.submit_single(_coord(args), args.inventory, args.out)


def cmd_halo_refresh(args):
    from .halo import refresh
    refresh.refresh(_coord(args), force=args.force)


def cmd_halo_gaia_epoch(args):
    """Gaia epoch-photometry check of a search job's candidates (or chosen TICs)."""
    import numpy as _np
    from . import config as _config
    from .halo.gaia_epoch import check_rows
    from .halo.jobs import job_results
    from .halo.search import BTJD_TO_MJD
    r = job_results(args.job).drop_duplicates("tic")
    r = r[r["tic"].isin([int(t) for t in args.tics.split(",")])] if args.tics else r[r["disposition"].isin(args.disposition.split(","))]
    rows = [{"tic": int(x["tic"]), "source_id": int(x["star_source_id"]), "period": float(x["period"]),
             "t0_btjd": float(x["t0"]) - BTJD_TO_MJD, "duration": float(x["duration"]), "depth": float(x["depth"])}
            for x in r.to_dict("records") if x.get("star_source_id") is not None and _np.isfinite(x["period"] or _np.nan)]
    out = _config.DATA_DIR / "jobs" / args.job / f"gaia_epoch_{args.release.replace(' ', '_')}.json"
    res = check_rows(rows, release=args.release, out=out)
    for k, v in res.items():
        if v["verdict"] != "n/a" or args.verbose:
            print(k, v["verdict"], v["reason"])
    print(f"{len(res)} checked -> {out}")


def cmd_halo_mlvet(args):
    from .halo import mlvet
    if args.train:
        mlvet.train(_coord(args), args.train, args.inject)
    if args.score:
        mlvet.score(_coord(args), args.score)


def cmd_halo_leo(args):
    from . import config as _config
    from .halo import leo
    if args.calib:
        from .halo import calibrate
        leo.check(calibrate.vet_payloads(log=lambda *a: None), _config.DATA_DIR / "jobs" / "calib-leo.json", args.parallel)
    if args.job:
        from .halo.jobs import vet_payloads
        pl = vet_payloads(args.job, log=lambda *a: None)
        leo.check(pl, _config.DATA_DIR / "jobs" / args.job / "leo.json", args.parallel)


def cmd_halo_mltrain(args):
    from .halo import mltrain
    if args.build:
        mltrain.build(refresh=args.refresh)
    if args.submit:
        mltrain.submit(_coord(args))


def cmd_halo_ephem(args):
    from .halo import ephem
    ephem.run(args.job)


def cmd_halo_badtimes(args):
    from .halo import badtimes
    badtimes.build(args.job)


def cmd_halo_features(args):
    from .halo import features
    if args.submit:
        features.submit(_coord(args))
    if args.rank:
        features.rank()


def cmd_halo_occurrence(args):
    from .halo import occurrence
    if args.fair:
        occurrence.fair_comparison()
    else:
        occurrence.run()


def cmd_halo_dr4(args):
    from .halo import dr4
    dr4.run()


def cmd_halo_nss(args):
    from .halo import nss
    nss.run(refresh=args.refresh)


def cmd_halo_yields(args):
    from .halo import yields
    yields.run()


def cmd_halo_calibrate(args):
    from .halo import calibrate
    if args.report:
        calibrate.report(_coord(args), vet_job=args.vet_job)
    else:
        calibrate.submit(_coord(args), vet_job=args.vet_job)


def cmd_halo_notable(args):
    from .halo.notable import build
    build(_coord(args), args.job, args.vet_job)


def cmd_halo_byproducts(args):
    from .halo.byproducts import byproducts
    byproducts(args.job)


def cmd_halo_ztf(args):
    from .halo.ground import ztf_check
    if args.disposition:
        ztf_check(args.job, statuses=args.status.split(",") if args.status else None,
                  dispositions=tuple(args.disposition.split(",")), out_name=args.out or "ztf_" + args.disposition.replace(",", "_") + ".json")
    else:
        ztf_check(args.job, vet_job=args.vet_job)


def cmd_halo_ledger(args):
    from .halo.jobs import ledger
    ledger(args.job, args.out)


def cmd_halo_known(args):
    from .halo.jobs import known_check
    cfg = {k: v for k, v in (("radius_arcsec", args.radius), ("period_tol", args.period_tol)) if v is not None}
    known_check(_coord(args), args.job, refresh=args.refresh, **cfg)


def cmd_halo_collect(args):
    from . import config
    from .halo.jobs import job_results
    df = job_results(args.job)
    out = args.out or (config.DATA_DIR / "jobs" / args.job / "all_results.parquet")
    df.to_parquet(out)
    print(f"{len(df)} rows -> {out}")
    if "disposition" in df:
        print(df["disposition"].value_counts().to_string())


# ---------------------------------------------------------------- EC2
def cmd_ec2_launch(args):
    from .cluster import ec2
    ec2.launch(args.count, args.instance_type, args.coordinator_url, args.region, spot=not args.on_demand,
               gpu=args.gpu, max_hours=args.max_hours, idle_minutes=args.idle_minutes, slots=args.slots,
               dry_run=args.dry_run)


def cmd_ec2_list(args):
    from .cluster import ec2
    ec2.list_instances(args.region)


def cmd_ec2_terminate(args):
    from .cluster import ec2
    ec2.terminate(args.ids, args.region)


def main(argv=None):
    p = argparse.ArgumentParser(prog="lmc", description="Exoplanet transit search: cluster, Track A (halo x TESS), Track B (Rubin sims)")
    p.add_argument("--coordinator", help="coordinator URL (default $LMC_COORDINATOR or http://127.0.0.1:8770)")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("coordinator", help="run the coordinator (task queue + dashboard)")
    cs = c.add_subparsers(dest="sub", required=True)
    x = cs.add_parser("init", help="create the shared token")
    x.add_argument("--force", action="store_true")
    x.set_defaults(fn=cmd_coord_init)
    x = cs.add_parser("serve", help="serve the API and dashboard")
    x.add_argument("--host", default="0.0.0.0")
    x.add_argument("--port", type=int, default=8770)
    x.add_argument("--db", help="queue database (default: <data>/cluster/coordinator.sqlite); "
                   "the release smoke test points this at a copy")
    x.add_argument("--no-reaper", action="store_true", help="don't requeue expired leases (smoke tests)")
    x.set_defaults(fn=cmd_coord_serve)

    w = sub.add_parser("worker", help="run a worker that pulls tasks from the coordinator")
    w.add_argument("--slots", type=int, help="CPU task slots (default: cores - 1)")
    w.add_argument("--gpu", choices=["auto", "yes", "no"], default="auto")
    w.add_argument("--cache-dir", help="download cache + outbox (default ~/.cache/lmc-transits or $LMC_CACHE_DIR)")
    w.add_argument("--cache-max-gb", type=float, help="trim the download cache to this size, least recently used first "
                   "(default 20, or $LMC_CACHE_MAX_GB; 0 keeps nothing between tasks)")
    w.add_argument("--min-free-gb", type=float, help="keep at least this much disk free: trim the cache, then stop taking "
                   "tasks (default 10, or $LMC_MIN_FREE_GB)")
    w.add_argument("--min-free-mem-gb", type=float, help="keep at least this much memory available: claim fewer tasks "
                   "(default 4, or $LMC_MIN_FREE_MEM_GB; $LMC_TASK_MEM_GB is the per-task estimate, default 1)")
    w.add_argument("--name", help="suffix for the worker id, to run several on one host")
    w.add_argument("--kinds", help="comma-separated task kinds to accept (default: all)")
    w.add_argument("--exit-when-idle", type=float, metavar="MIN", help="exit after this many idle minutes")
    w.add_argument("--auto-update", action="store_true", help="exit with code 75 when the coordinator runs newer code")
    w.set_defaults(fn=cmd_worker)

    x = sub.add_parser("jobs", help="list jobs and workers")
    x.set_defaults(fn=cmd_jobs)
    x = sub.add_parser("job", help="pause / resume / cancel / retry a job")
    x.add_argument("job")
    x.add_argument("action", choices=["pause", "resume", "cancel", "retry", "priority"])
    x.add_argument("value", nargs="?", type=int, help="for priority: the new priority (higher runs first)")
    x.set_defaults(fn=cmd_job_action)
    x = sub.add_parser("node", help="drain / stop / resume / forget a worker node")
    x.add_argument("action", choices=["drain", "stop", "resume", "forget"],
                   help="drain: finish running tasks then exit; stop: release tasks and exit now;"
                        " resume: cancel a pending drain/stop; forget: remove an offline node from the list")
    x.add_argument("worker", help="worker id, as shown by `lmc jobs`")
    x.set_defaults(fn=cmd_node)
    x = sub.add_parser("test-job", help="submit sleep tasks to exercise the cluster")
    x.add_argument("--job", default="smoke-test")
    x.add_argument("-n", type=int, default=24)
    x.add_argument("--seconds", type=float, default=5)
    x.set_defaults(fn=cmd_test_job)

    s = sub.add_parser("sim", help="Track B: Rubin simulation jobs")
    ss = s.add_subparsers(dest="sub", required=True)
    x = ss.add_parser("submit", help="search a simulated dataset on the cluster")
    x.add_argument("--dataset", default="sim-dev-v1")
    x.add_argument("--job")
    x.add_argument("--batch", type=int, default=100)
    x.add_argument("--backend", choices=["auto", "cpu", "gpu"], default="auto")
    x.add_argument("--limit", type=int, help="only the first N objects")
    x.set_defaults(fn=cmd_sim_submit)

    h = sub.add_parser("halo", help="Track A: halo stars x TESS")
    hs = h.add_subparsers(dest="sub", required=True)
    x = hs.add_parser("targets", help="select halo stars from Gaia DR3 (cached)")
    x.add_argument("--refresh", action="store_true")
    x.set_defaults(fn=cmd_halo_targets)
    x = hs.add_parser("inventory", help="submit the TIC + TESS light-curve inventory job")
    x.add_argument("--job", default="halo-inventory-v2")
    x.add_argument("--batch", type=int, default=200)
    x.set_defaults(fn=cmd_halo_inventory)
    x = hs.add_parser("search", help="submit the transit search for inventoried stars")
    x.add_argument("--inventory-job", default="halo-inventory-v2")
    x.add_argument("--job", default="halo-search-v1")
    x.add_argument("--config", help="JSON overrides of TessSearchConfig (new config => use a new --job)")
    x.set_defaults(fn=cmd_halo_search)
    x = hs.add_parser("run", help="targets -> inventory -> search, waiting in between (re-runnable)")
    x.add_argument("--inventory-job", default="halo-inventory-v2")
    x.add_argument("--job", default="halo-search-v1")
    x.add_argument("--batch", type=int, default=200)
    x.set_defaults(fn=cmd_halo_run)
    x = hs.add_parser("null", help="submit the null-test twin of a search job (inverted light curves)")
    x.add_argument("--real-job", default="halo-search-v1")
    x.add_argument("--job", help="default <real-job>-null-<mode>")
    x.add_argument("--mode", choices=["invert", "scramble"], default="invert")
    x.add_argument("--inventory-job", default="halo-inventory-v2")
    x.set_defaults(fn=cmd_halo_null)
    x = hs.add_parser("vet", help="submit deep vetting of a search job's candidates (needs `halo known` first)")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.add_argument("--vet-job", help="default <job>-vet-v2")
    x.add_argument("--inventory-job", default="halo-inventory-v2")
    x.add_argument("--disposition", help="comma-separated search dispositions to vet (default candidate)")
    x.add_argument("--status", help="comma-separated known-object statuses to vet (default all)")
    x.set_defaults(fn=cmd_halo_vet)
    x = hs.add_parser("vet-report", help="combine deep vetting + null test into verdicts (dashboard 'Vetting')")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.add_argument("--vet-job", help="default <job>-vet-v2")
    x.add_argument("--null-job", help="default <job>-null-invert")
    x.set_defaults(fn=cmd_halo_vet_report)
    x = hs.add_parser("search-v2", help="submit the v2 search (built-in null, gap-aware peaks) of the halo stars")
    x.set_defaults(fn=cmd_halo_v2)
    x = hs.add_parser("control", help="disc control samples: submit the inventory, then (re-run) the v2 search")
    x.set_defaults(fn=cmd_halo_control)
    x = hs.add_parser("inject", help="injection-recovery job (completeness), or --report for the completeness table")
    x.add_argument("--job", default="inject-v2")
    x.add_argument("--stars", type=int, default=2000, help="stars per population")
    x.add_argument("--planets", type=int, default=4, help="synthetic planets per star")
    x.add_argument("--report", action="store_true")
    x.set_defaults(fn=cmd_halo_inject)
    x = hs.add_parser("followup", help="follow-up plan: refined ephemeris, transit predictions, observability, what to request, CTOI sheet")
    x.add_argument("--job", default="halo-search-v2")
    x.add_argument("--tics", help="comma-separated TICs (default: the job's shortlist)")
    x.add_argument("--days", type=int, default=365)
    x.set_defaults(fn=cmd_halo_followup)
    x = hs.add_parser("regress", help="vetting regression suite (tests/golden/vet_cases.json); exit 1 if an outcome changed")
    x.set_defaults(fn=cmd_halo_regress)
    x = hs.add_parser("inject-vet", help="injection-recovery of the vetting: synthetic planets through every test; --report")
    x.add_argument("--n", type=int, default=300)
    x.add_argument("--job", default="inject-vet-v1", help="job id (same seed: the same synthetic planets)")
    x.add_argument("--kind", choices=["planet", "neb"], default="planet", help="neb: nearby eclipsing binaries (pixel-test calibration)")
    x.add_argument("--seed", type=int, default=11)
    x.add_argument("--report", action="store_true")
    x.set_defaults(fn=cmd_halo_injectvet)
    x = hs.add_parser("multi", help="multi-planet search: candidates re-searched with the first signal masked; --report")
    x.add_argument("--job", default="halo-search-v2", help="search job whose candidates to re-search")
    x.add_argument("--inventory", default="halo-inventory-v2", help="that search's inventory job")
    x.add_argument("--out", help="job id (default <job>-multi)")
    x.add_argument("--n", type=int, default=2, help="further signals to look for per star")
    x.add_argument("--report", action="store_true")
    x.set_defaults(fn=cmd_halo_multi)
    x = hs.add_parser("single", help="single-transit search (long periods); --report applies the cross-star check")
    x.add_argument("--inventory", default="halo-inventory-v2")
    x.add_argument("--out", default="halo-single-v1", help="job id")
    x.add_argument("--report", action="store_true")
    x.set_defaults(fn=cmd_halo_single)
    x = hs.add_parser("refresh", help="new TESS sectors: re-inventory, then search stars that gained data (weekly timer)")
    x.add_argument("--force", action="store_true", help="start a new inventory even if the last was < 6 days ago")
    x.set_defaults(fn=cmd_halo_refresh)
    x = hs.add_parser("gaia-epoch", help="Gaia epoch photometry at the TESS ephemeris (resolved on-target check; DR4-ready)")
    x.add_argument("--job", default="halo-search-v2")
    x.add_argument("--tics", help="comma-separated TICs (default: by disposition)")
    x.add_argument("--disposition", default="candidate,likely_eb")
    x.add_argument("--release", default="Gaia DR3", help='"Gaia DR4" once released (2 Dec 2026)')
    x.add_argument("--verbose", action="store_true")
    x.set_defaults(fn=cmd_halo_gaia_epoch)
    x = hs.add_parser("mlvet", help="ML second opinion: --train <calib vet job> (cross-validated), --score <vet job>")
    x.add_argument("--train", help="calibration vetting job to train on, e.g. calib-vet-v4")
    x.add_argument("--score", help="vetting job whose candidates to score")
    x.add_argument("--inject", default="inject-vet-v4", help="injection vetting job for the halo transfer check")
    x.set_defaults(fn=cmd_halo_mlvet)
    x = hs.add_parser("leo", help="LEO-Vetter (Kunimoto+2025) as an independent second vetter, in its own venv")
    x.add_argument("--job", help="search job whose vetted candidates to run on")
    x.add_argument("--calib", action="store_true", help="run on the calibration TOIs")
    x.add_argument("--parallel", type=int, default=2)
    x.set_defaults(fn=cmd_halo_leo)
    x = hs.add_parser("mltrain", help="ML training set: TOIs, Prsa EBs, Tey false alarms, injected halo planets (--build, --submit)")
    x.add_argument("--build", action="store_true", help="labelled list + Gaia hosts")
    x.add_argument("--refresh", action="store_true")
    x.add_argument("--submit", action="store_true", help="inventory, then (re-run) the vetting job")
    x.set_defaults(fn=cmd_halo_mltrain)
    x = hs.add_parser("ephem", help="ephemeris matching (Coughlin+2014): candidates vs every signal and catalogued EB/TOI")
    x.add_argument("--job", default="halo-search-v2")
    x.set_defaults(fn=cmd_halo_ephem)
    x = hs.add_parser("badtimes", help="camera-wide bad times from coincident single dips -> halo/bad_times.parquet")
    x.add_argument("--job", default="halo-single-v1", help="single-transit search job to build it from")
    x.set_defaults(fn=cmd_halo_badtimes)
    x = hs.add_parser("features", help="light-curve features for every star (--submit), anomaly ranking (--rank)")
    x.add_argument("--submit", action="store_true")
    x.add_argument("--rank", action="store_true")
    x.set_defaults(fn=cmd_halo_features)
    x = hs.add_parser("dr4", help="expected Gaia DR4 astrometric giant planets per sample -> docs/dr4.md")
    x.set_defaults(fn=cmd_halo_dr4)
    x = hs.add_parser("nss", help="Gaia DR3 orbits and companion masses for the halo and disc samples -> docs/nss.md")
    x.add_argument("--refresh", action="store_true", help="re-query the Gaia archive")
    x.set_defaults(fn=cmd_halo_nss)
    x = hs.add_parser("yields", help="expected planet yields per population under published occurrence rates -> docs/yields.md")
    x.set_defaults(fn=cmd_halo_yields)
    x = hs.add_parser("occurrence", help="planet occurrence, halo vs matched disc controls -> docs/occurrence.md")
    x.add_argument("--fair", action="store_true", help="the fair comparison: identical tests, SNR >= 15, giants (docs/methodology-review.md)")
    x.set_defaults(fn=cmd_halo_occurrence)
    x = hs.add_parser("calibrate", help="run search + vetting on TOIs with known answers (re-run after the inventory); --report")
    x.add_argument("--report", action="store_true", help="error rates of the search and of each vetting test")
    x.add_argument("--vet-job", default="calib-vet-v2", help="vetting job (a new id to re-vet under new rules)")
    x.set_defaults(fn=cmd_halo_calibrate)
    x = hs.add_parser("notable", help="halo EBs and few-transit events from the EB vetting job -> docs/notable.md")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.add_argument("--vet-job", help="default <job>-ebvet-v1")
    x.set_defaults(fn=cmd_halo_notable)
    x = hs.add_parser("byproducts", help="the stars behind rejected signals: catalogue check + ZTF validation -> docs/byproducts.md")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.set_defaults(fn=cmd_halo_byproducts)
    x = hs.add_parser("ztf", help="ground-based check: ZTF light curves of each candidate and its neighbours")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.add_argument("--disposition", help="comma-separated dispositions (default: candidates -> ztf.json)")
    x.add_argument("--status", help="comma-separated known statuses")
    x.add_argument("--out", help="output file name under jobs/<job>/")
    x.add_argument("--vet-job", help="deep-vetting job: also check the stars its pixel and deblend tests blamed")
    x.set_defaults(fn=cmd_halo_ztf)
    x = hs.add_parser("ledger", help="write docs/candidates.md: the refinement funnel, rejections and shortlist")
    x.add_argument("--job", default="halo-search-v1", help="search job")
    x.add_argument("--out", help="default docs/candidates.md")
    x.set_defaults(fn=cmd_halo_ledger)
    x = hs.add_parser("known", help="known-object check: TOIs, known planets, EBs, variables, neighbours, pile-ups")
    x.add_argument("--job", default="halo-search-v1")
    x.add_argument("--refresh", action="store_true", help="re-download the catalogues")
    x.add_argument("--radius", type=float, help="neighbour radius, arcsec (default 150)")
    x.add_argument("--period-tol", type=float, help="fractional period-ratio tolerance (default 0.003)")
    x.set_defaults(fn=cmd_halo_known)
    x = hs.add_parser("collect", help="merge a job's per-task results into one parquet file")
    x.add_argument("--job", default="halo-search-v1")
    x.add_argument("--out")
    x.set_defaults(fn=cmd_halo_collect)

    e = sub.add_parser("ec2", help="extra workers on AWS EC2")
    es = e.add_subparsers(dest="sub", required=True)
    x = es.add_parser("launch")
    x.add_argument("--count", type=int, default=1)
    x.add_argument("--instance-type", default="c7a.4xlarge")
    x.add_argument("--coordinator-url", default=os.environ.get("LMC_COORDINATOR_TAILNET"),
                   required=not os.environ.get("LMC_COORDINATOR_TAILNET"),
                   help="coordinator URL as seen from the tailnet (default: $LMC_COORDINATOR_TAILNET)")
    x.add_argument("--region", default="us-east-1")
    x.add_argument("--on-demand", action="store_true", help="on-demand instead of spot")
    x.add_argument("--gpu", action="store_true", help="NVIDIA AMI (use with g4dn/g5/g6 types)")
    x.add_argument("--max-hours", type=float, default=6.0)
    x.add_argument("--idle-minutes", type=float, default=20.0)
    x.add_argument("--slots", type=int)
    x.add_argument("--dry-run", action="store_true", help="print the request without calling AWS")
    x.set_defaults(fn=cmd_ec2_launch)
    x = es.add_parser("list")
    x.add_argument("--region", default="us-east-1")
    x.set_defaults(fn=cmd_ec2_list)
    x = es.add_parser("terminate")
    x.add_argument("ids", nargs="*", help="instance ids (default: all lmc-transits instances)")
    x.add_argument("--region", default="us-east-1")
    x.set_defaults(fn=cmd_ec2_terminate)

    args = p.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    main()
