"""Built-in task kinds: a test task, and the Rubin-simulation search distributed over workers."""

from __future__ import annotations

import time

from .tasks import TaskResult


def sleep_task(payload, ctx):
    """For testing the cluster: sleep, optionally fail or kill the task process outright."""
    time.sleep(float(payload.get("seconds", 1)))
    if payload.get("crash") and not (ctx.cache_dir / f"crashed-{payload['crash']}").exists():
        import os
        (ctx.cache_dir / f"crashed-{payload['crash']}").touch()   # crash only on the first attempt
        os._exit(1)
    if payload.get("fail"):
        raise RuntimeError("asked to fail")
    return TaskResult(summary={"n_objects": 0, "slept": payload.get("seconds", 1)})


def sim_search(payload, ctx):
    """Search simulated Rubin light curves for objects lo..hi of a dataset on the coordinator.

    payload: {"dataset": "sim-dev-v1", "lo": int, "hi": int}
    job config: {"search": {...SearchConfig overrides}, "vet": {...}, "backend": "cpu"|"gpu"}
    """
    import numpy as np
    import pyarrow.parquet as pq

    from ..detect.bls import SearchConfig
    from ..detect.pipeline import PipelineConfig, process_star, rows_to_table
    from ..detect.vetting import VetConfig

    cfg = PipelineConfig(search=SearchConfig(**ctx.job_config.get("search", {})),
                         vet=VetConfig(**ctx.job_config.get("vet", {})))
    if ctx.gpu and ctx.job_config.get("backend", "auto") in ("auto", "gpu"):
        cfg.search.backend = "gpu"
    ds_name = payload["dataset"]
    cache = ctx.cache_dir / "sim" / ds_name
    cache.mkdir(parents=True, exist_ok=True)
    obj_path = cache / "objects.parquet"
    if not obj_path.exists():
        tab = ctx.coordinator.fetch_table(f"/api/data/{ds_name}/objects")
        pq.write_table(tab, obj_path)
    objs = pq.read_table(obj_path, columns=["object_id", "mag_r"]).to_pandas()
    mags = dict(zip(objs.object_id, objs.mag_r))
    lcs = ctx.coordinator.fetch_table(f"/api/data/{ds_name}/lightcurves",
                                      params={"lo": payload["lo"], "hi": payload["hi"]}).to_pandas()
    rows = []
    for oid, g in lcs.sort_values(["object_id", "mjd"]).groupby("object_id", sort=True):
        rows.append(process_star(g.reset_index(drop=True), mags.get(oid, np.nan), cfg))
    table = rows_to_table(rows) if rows else None
    compact = [{"object_id": r["object_id"], "disposition": r["disposition"], "snr": r["snr"],
                "period": r["period"], "depth": r["depth"], "duration": r["duration"], "flags": r["flags"]}
               for r in rows if r["disposition"] != "noise"]
    return TaskResult(table=table, results=compact,
                      summary={"n_objects": len(rows), "backend": cfg.search.backend})
