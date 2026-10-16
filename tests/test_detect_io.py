"""End-to-end: chunked reading, parallel search CLI, and evaluation on a tiny dataset."""

import numpy as np
import pandas as pd

from lmc_transits.detect.evaluate import evaluate
from lmc_transits.detect.io import iter_objects
from lmc_transits.detect.pipeline import PipelineConfig, run_search
from lmc_transits.detect.synthetic import make_lightcurve


def _dataset(tmp_path, shuffle=False):
    rng = np.random.default_rng(11)
    specs = [dict(kind="planet", period=2.5, depth=0.02, ingress_frac=0.0), dict(kind="none"),
             dict(kind="eb", period=3.1, depth=0.06, secondary_depth=0.03)]
    lcs, truths = [], []
    for i, kw in enumerate(specs):
        df, tr = make_lightcurve(rng, 100 + i, mag_r=20.0, **kw)
        lcs.append(df)
        truths.append(tr)
    lc = pd.concat(lcs, ignore_index=True)
    if shuffle:
        lc = lc.sample(frac=1.0, random_state=0)
    d = tmp_path / ("shuf" if shuffle else "sorted")
    d.mkdir()
    lc.to_parquet(d / "lightcurves.parquet", index=False, row_group_size=500)
    pd.DataFrame(truths).to_parquet(d / "truth.parquet", index=False)
    # No magnitudes: exercises the "unknown host" branch of the vetting.
    pd.DataFrame({"object_id": [100, 101, 102], "ra": 80.0, "dec": -69.0}).to_parquet(
        d / "objects.parquet", index=False)
    return d, lc


def test_iter_objects_sorted_and_unsorted(tmp_path):
    for shuffle in (False, True):
        d, lc = _dataset(tmp_path, shuffle)
        groups = list(iter_objects(d / "lightcurves.parquet"))
        ids = [int(g.object_id.iloc[0]) for g in groups]
        assert sorted(ids) == [100, 101, 102]
        assert sum(len(g) for g in groups) == len(lc)
        assert all(g.object_id.nunique() == 1 for g in groups)
        assert len(list(iter_objects(d / "lightcurves.parquet", limit=2))) == 2


def test_run_search_and_evaluate(tmp_path):
    d, _ = _dataset(tmp_path)
    cfg = PipelineConfig()
    cfg.search.pmin, cfg.search.pmax = 1.0, 8.0
    out = tmp_path / "cands.parquet"
    meta = run_search(d, out, workers=2, cfg=cfg, progress=False)
    assert meta["n_stars"] == 3
    c = pd.read_parquet(out).set_index("object_id")
    assert c.loc[100, "disposition"] == "candidate"
    assert c.loc[101, "disposition"] != "candidate"
    assert c.loc[102, "disposition"] == "likely_eb"
    assert len(c.loc[100, "top_periods"]) >= 1

    summary, fp, rates, joined = evaluate(d, out, tmp_path / "eval", workers=2)
    assert summary["n_planets"] == 1 and summary["planet_recovered"] == 1
    assert (tmp_path / "eval" / "recovery.png").exists()
    assert joined.loc[joined.object_id == 100, "snr_expected"].iloc[0] > 10
