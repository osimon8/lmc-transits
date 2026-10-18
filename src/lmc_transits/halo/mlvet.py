"""An independent second opinion on vetting: a gradient-boosted classifier trained on the
calibration TOIs (TFOP-confirmed planets vs false positives), using the *numbers* our
vetting tests measure rather than their pass/warn/fail verdicts.

The rules judge one test at a time; the model weighs everything together. Where they
disagree is worth a human look. With ~600 labelled examples it is evaluated only by
cross-validation, and compared with the rules on the same TOIs (docs/ml-vetter.md).

Only quantities we measure ourselves are used (no catalogue depth/SNR, no period: the TOI
period distribution is a prior of that sample, not physics). Missing values (a test that was
n/a) are filled with the training medians: which tests run depends on the light-curve
products and the test's path, and the model otherwise learned the TOI sample's mix of those
(the missingness pattern alone predicted the label at AUC 0.80).

Transfer check: the same model scores the injected planets on real halo stars
(``inject-vet-*``), a sample with known answers in our own target population.

    lmc halo mlvet --train calib-vet-v4 --inject inject-vet-v4   # cross-validate, fit, docs/ml-vetter.md
    lmc halo mlvet --score halo-search-v2-vet-v3
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config

MODEL_DIR = config.DATA_DIR / "jobs" / "mlvet"
DOC = Path(__file__).resolve().parents[3] / "docs" / "ml-vetter.md"


def _num(t, k):
    v = t.get(k)
    if isinstance(v, bool):
        return float(v)
    return float(v) if isinstance(v, (int, float)) and np.isfinite(v) else np.nan


def _ratio(a, b):
    return a / b if np.isfinite(a) and np.isfinite(b) and b != 0 else np.nan


def features(report, period):
    """One feature row from a stored vetting report."""
    t = {x["test"]: x for x in report["tests"]}
    ev, hv, sh, ap = t.get("events", {}), t.get("halves", {}), t.get("shape", {}), t.get("aperture", {})
    ce, px, ph, tm = t.get("centroid", {}), t.get("pixels", {}), t.get("physics", {}), t.get("timing", {})
    rv, nb = t.get("gaia_rv", {}), t.get("neighbours", {})
    n_ev = _num(ev, "n_events")
    pv = _num(rv, "rv_chisq_pvalue")
    rho = _num(ph, "rho_ratio")
    f = {
        "events_chi2_dof": _ratio(_num(ev, "chi2"), _num(ev, "dof")),
        "events_scatter": _num(ev, "scatter_frac"),
        "events_snr": _num(ev, "snr_events"),
        "events_clean_frac": _ratio(_num(ev, "snr_clean"), _num(ev, "snr_events")),
        "events_near_gap_frac": _ratio(_num(ev, "n_near_gaps"), n_ev),
        "events_negative_frac": _ratio(_num(ev, "n_negative"), n_ev),
        "halves_sigma": _num(hv, "sigma"),
        "depth_measured": _num(sh, "depth"),
        "ingress_frac": _num(sh, "ingress_frac"),
        "v_minus_u_dchi2": _num(sh, "dchi2_v_minus_u"),
        "duty_cycle": _ratio(_num(sh, "t14_days"), period),
        "aperture_ratio": _num(ap, "ratio_large_small"),
        "aperture_sigma": _num(ap, "sigma"),
        "centroid_sigma": _num(ce, "shift_sigma"),
        "centroid_offset": _num(ce, "offset_arcsec"),
        "pix_offset": _num(px, "centroid_offset_arcsec"),
        "pix_offset_sig": _ratio(_num(px, "centroid_offset_arcsec"), _num(px, "centroid_offset_err_arcsec")),
        "pix_dchi2_best": _num(px, "dchi2_target_minus_best"),
        "pix_snr_ratio": _ratio(_num(px, "diff_snr"), _num(px, "expected_diff_snr")),
        "pix_target_dim": _num(px, "target_dim_ratio"),
        "pix_best_is_target": _num(px, "best_is_target"),
        "log_rho_ratio": np.log10(rho) if np.isfinite(rho) and rho > 0 else np.nan,
        "rp_rjup": _num(ph, "rp_rjup"),
        "impact_b": _num(ph, "b"),
        "rp_rs": _num(ph, "p"),
        "timing_rms_frac": _ratio(_num(tm, "oc_rms_min"), 1440 * _num(sh, "t14_days")),
        "timing_chi2_dof": _ratio(_num(tm, "chi2"), _num(tm, "dof")),
        "oe_timing_sigma": _num(tm, "oe_sigma"),
        "max_event_frac": _num(t.get("single_event", {}), "max_event_frac"),
        "asym_sigma": _num(t.get("asymmetry", {}), "asym_sigma"),
        "delta_aic": _num(t.get("model_fit", {}), "delta_aic"),
        "ruwe": _num(rv, "ruwe"),
        "rv_logp": -np.log10(max(pv, 1e-30)) if np.isfinite(pv) else np.nan,
        "rv_amplitude": _num(rv, "rv_amplitude_robust"),
        "ipd_multi_peak": _num(rv, "ipd_frac_multi_peak"),
        "non_single_star": _num(rv, "non_single_star"),
        "n_can_mimic": _num(nb, "n_can_mimic"),
        "n_unresolved": _num(nb, "n_unresolved"),
        "dilution": _num(nb, "dilution"),
    }
    return f


def training_set(coord, vet_job, log=print):
    from .calibrate import CALIB
    from .jobs import fetch_results
    cal = pd.read_parquet(CALIB)
    pop = dict(zip(cal["source_id"].astype("int64"), cal["population"]))
    rows = []
    for r in fetch_results(coord, vet_job):
        rep = r["extra"]["report"]
        p = pop.get(int(rep["source_id"]))
        if p not in ("calib_planet", "calib_fp", "calib_fa"):
            continue
        rows.append({"tic": int(r["object_id"]), "population": p, "label": int(p == "calib_planet"),
                     **features(rep, float(r["period"])), "rule_verdict": rep["verdict"]})
    df = pd.DataFrame(rows)
    log(f"{vet_job}: {len(df)} labelled TOIs ({int(df['label'].sum())} planets)")
    return df


def _model():
    from sklearn.ensemble import HistGradientBoostingClassifier
    # Small, regularised trees: ~600 examples.
    return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=300, min_samples_leaf=15,
                                          l2_regularization=1.0, random_state=0)


def _injected(coord, inject_job, min_snr=9.0):
    from .jobs import fetch_results
    rows = []
    for r in fetch_results(coord, inject_job):
        rep = r["extra"]["report"]
        snr = next((t.get("snr_events") for t in rep["tests"] if t["test"] == "events"), 0) or 0
        if snr >= min_snr:
            rows.append({**features(rep, float(r["period"])), "rule_verdict": rep["verdict"]})
    return pd.DataFrame(rows)


def train(coord, vet_job="calib-vet-v4", inject_job="inject-vet-v4", log=print):
    """5-fold cross-validated probabilities (repeated 5x), metrics vs the rules, a final
    model fitted on everything, and docs/ml-vetter.md."""
    import joblib
    from sklearn.inspection import permutation_importance
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold
    df = training_set(coord, vet_job, log=log)
    feats = [c for c in df.columns if c not in ("tic", "population", "label", "rule_verdict")]
    med = df[feats].median()
    X, y = df[feats].fillna(med).values, df["label"].values
    oof = np.zeros((5, len(df)))
    for rep in range(5):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=rep).split(X, y):
            m = _model().fit(X[tr], y[tr])
            oof[rep, te] = m.predict_proba(X[te])[:, 1]
    df["p_planet"] = oof.mean(0)
    auc = roc_auc_score(y, df["p_planet"])
    final = _model().fit(X, y)
    imp = np.zeros(len(feats))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(X, y):
        m = _model().fit(X[tr], y[tr])
        imp += permutation_importance(m, X[te], y[te], n_repeats=5, random_state=0, scoring="roc_auc").importances_mean / 5
    importance = sorted(zip(feats, imp), key=lambda x: -x[1])
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    inj = _injected(coord, inject_job) if inject_job else pd.DataFrame()
    if len(inj):
        inj["p_planet"] = final.predict_proba(inj[feats].fillna(med).values)[:, 1]
    joblib.dump({"model": final, "features": feats, "medians": med.to_dict(), "trained_on": vet_job},
                MODEL_DIR / "model.joblib")
    df.to_parquet(MODEL_DIR / f"cv_{vet_job}.parquet")
    _write_doc(df, auc, importance, vet_job, inj, inject_job)
    log(f"cross-validated ROC AUC {auc:.3f}; model -> {MODEL_DIR / 'model.joblib'}; doc -> {DOC}")
    return df, auc, importance


def _rates(df, rejected):
    out = {}
    for p in ("calib_planet", "calib_fp", "calib_fa"):
        m = df["population"] == p
        out[p] = (float(rejected[m].mean()) if m.any() else np.nan, int(m.sum()))
    return out


def _write_doc(df, auc, importance, vet_job, inj=None, inject_job=None):
    rules = df["rule_verdict"] == "fail"
    lines = [
        "# ML vetter: an independent second opinion",
        "",
        f"Generated by `lmc halo mlvet --train {vet_job}`; do not edit by hand. Method: "
        "`src/lmc_transits/halo/mlvet.py`.",
        "",
        "A gradient-boosted classifier (scikit-learn `HistGradientBoostingClassifier`: depth 3, "
        "300 iterations, rate 0.05, min 15 per leaf) trained on the calibration TOIs: "
        "TFOP-confirmed planets (CP/KP) = 1, false positives and false alarms = 0. Its inputs are "
        f"the {len(importance)} numbers the vetting tests measure (transit consistency, shape, "
        "apertures, centroids, difference images, transit fit, timing, Gaia binarity, "
        "neighbours), not their verdicts, and nothing taken from the TOI catalogue: not even the "
        "period. Missing values (a test that was n/a) are filled with the training medians, so "
        "*which* tests ran can't stand in for the answer.",
        "",
        "Every number below is **cross-validated** (5-fold, repeated 5 times with different "
        "splits, probabilities averaged): each TOI is scored by models that never saw it.",
        "",
        f"## Performance\n\nCross-validated ROC AUC: **{auc:.3f}** (1 = perfect separation, 0.5 = guessing).",
        "",
        "Rejection rates: the rules (overall vetting verdict = fail, without ZTF/null) against "
        "the model at thresholds on P(planet).",
        "",
        "| | planets rejected (wrongly) | FPs rejected | FAs rejected |",
        "|---|---|---|---|",
    ]
    def row(name, rej):
        r = _rates(df, rej)
        return f"| {name} | {100 * r['calib_planet'][0]:.1f}% | {100 * r['calib_fp'][0]:.1f}% | {100 * r['calib_fa'][0]:.1f}% |"
    lines.append(row("rules", rules))
    for th in (0.2, 0.3, 0.5):
        lines.append(row(f"model, P(planet) < {th}", df["p_planet"] < th))
    lines.append(row("rules AND model < 0.3 (both must reject)", rules & (df["p_planet"] < 0.3)))
    lines.append(row("rules OR model < 0.1", rules | (df["p_planet"] < 0.1)))
    if inj is not None and len(inj):
        r_rules = (inj["rule_verdict"] == "fail").mean()
        lines += ["", f"### Transfer to halo stars ({inject_job})", "",
                  f"The {len(inj)} injected planets on real halo stars with event SNR >= 9 (known answer: "
                  "planet), scored by the final model:", "",
                  "| | injected planets rejected (wrongly) |", "|---|---|",
                  f"| rules | {100 * r_rules:.1f}% |"]
        for th in (0.2, 0.3, 0.5):
            lines.append(f"| model, P(planet) < {th} | {100 * (inj['p_planet'] < th).mean():.1f}% |")
        lines.append(f"| rules AND model < 0.3 | {100 * ((inj['rule_verdict'] == 'fail') & (inj['p_planet'] < 0.3)).mean():.1f}% |")
        lines += ["", "If the model rejects more injected halo planets than the rules do, it has learned "
                  "something specific to the TOI sample: use it as a ranking and a second opinion "
                  "only, never as a filter."]
    lines += ["", "## What the model relies on", "",
              "Permutation importance, out of fold (drop in cross-validated ROC AUC when one feature "
              "is shuffled in the held-out fold):", "", "| feature | importance |", "|---|---|"]
    lines += [f"| {f} | {v:.3f} |" for f, v in importance[:15]]
    dis = df[(df["label"] == 1) & rules & (df["p_planet"] > 0.7)]
    dis2 = df[(df["label"] == 0) & ~rules & (df["p_planet"] < 0.2)]
    lines += ["", "## Where they disagree", "",
              f"- Confirmed planets the rules reject but the model rates P > 0.7: **{len(dis)}** "
              "(rules that may be too strict).",
              f"- False positives/alarms the rules let through but the model rates P < 0.2: **{len(dis2)}** "
              "(what the model sees that no single rule does).", "",
              "## How it's used", "",
              "- Each candidate's P(planet) is a **second opinion**, shown next to the rules' verdict. "
              "It never overrides them.",
              "- A shortlist candidate the model rates low gets a closer look; a rejected candidate "
              "it rates high is a case for revisiting a rule.",
              "- Limits: ~600 TOIs, mostly brighter and more metal-rich stars than our halo targets; "
              "TFOP dispositions themselves contain mistakes; and planets the TOI process missed "
              "are under-represented. Treat P(planet) as a ranking, not a calibrated probability, "
              "for halo stars.",
              ""]
    DOC.write_text("\n".join(lines))


def score(coord, vet_job, log=print):
    """P(planet) for every candidate of a (non-calibration) vetting job ->
    jobs/<vet_job>/mlvet.json."""
    import joblib
    from .jobs import fetch_results
    m = joblib.load(MODEL_DIR / "model.joblib")
    out = {}
    for r in fetch_results(coord, vet_job):
        rep = r["extra"]["report"]
        f = features(rep, float(r["period"]))
        x = np.array([[f.get(k, np.nan) if np.isfinite(f.get(k, np.nan)) else m["medians"][k] for k in m["features"]]])
        out[str(r["object_id"])] = {"p_planet": float(m["model"].predict_proba(x)[0, 1]), "rules": rep["verdict"]}
    path = config.DATA_DIR / "jobs" / vet_job / "mlvet.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1))
    log(f"{vet_job}: scored {len(out)} -> {path} (model trained on {m['trained_on']})")
    return out
