"""Assemble a simulated LMC dataset in the shared schema (see schema.py)."""

from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, schema
from . import cadence as cad
from . import noise, occult, signals
from .stars import draw_population

BANDS = config.BANDS
NB = len(BANDS)
KINDS = ("none", "planet", "eb", "grazing_eb", "blend_eb", "rotator", "pulsator")

MIX_PRESETS = {
    # Planet-enriched mix for pipeline development.
    "enriched": {"planet": 0.05, "eb": 0.03, "grazing_eb": 0.01, "blend_eb": 0.02, "rotator": 0.04, "pulsator": 0.02},
    # Rough real-sky rates (order-of-magnitude guesses, see docs/simulation.md):
    # ~0.1% of dwarfs host a transiting hot/warm Jupiter (Kepler HJ occurrence ~0.5%
    # x transit probability ~10%, x ~2 for warm Jupiters, / ~1.5-2 for LMC metallicity),
    # ~1% detached EBs (Kepler: ~1.3% of targets are EBs), a few % detectable variables.
    "realistic": {"planet": 0.001, "eb": 0.008, "grazing_eb": 0.002, "blend_eb": 0.004, "rotator": 0.02, "pulsator": 0.01},
    "quiet": {},
}


@dataclass
class SimConfig:
    n_stars: int = 1000
    seed: int = 0
    field_center: tuple = (config.LMC_RA_DEG, config.LMC_DEC_DEG)
    field_radius: float = 0.5  # deg; stars are spread uniformly over this disk
    years: float = 10.0
    mix: dict | str = "enriched"
    r_min: float = 19.0
    r_max: float = 24.5
    mw_fraction: float = 0.02
    system: str = "lmc"  # stellar population: "lmc", "omega_cen" or "sgr" (stars.SYSTEMS)
    cadence: str = "opsim"  # "opsim" or "synthetic"
    opsim_name: str = cad.DEFAULT_OPSIM
    fill_factor: float = cad.FILL_FACTOR
    # Crowding: fraction of stars with unresolved blended light, and its range
    blend_probability: float = 0.6
    blend_range: tuple = (0.01, 1.0)  # blend flux / star flux in r, log-uniform
    seeing_coupling: float = 0.05  # max |d(blend flux)/blend flux| per unit fractional seeing change
    visit_zp_scatter: float = 0.003  # mag, common to all stars in a visit
    sigma_sys: float = noise.SIGMA_SYS
    outlier_rate: float = 0.003
    flag_rate: float = 0.005
    # Only stars brighter than this (intrinsic r) host planets. None = any
    # dwarf/subgiant. Use e.g. 22 to get more detectable planets for testing.
    planet_host_r_max: float | None = None
    chunk_size: int = 2000


def resolve_mix(mix) -> dict:
    if isinstance(mix, str):
        mix = MIX_PRESETS[mix]
    unknown = set(mix) - set(KINDS)
    if unknown:
        raise ValueError(f"unknown kinds in mix: {sorted(unknown)}")
    mix = {k: float(v) for k, v in mix.items() if k != "none"}
    if sum(mix.values()) > 1:
        raise ValueError("mix fractions sum to more than 1")
    return mix


def _assign_kinds(stars: pd.DataFrame, mix: dict, rng, planet_host_r_max=None) -> np.ndarray:
    n = len(stars)
    kind = np.full(n, "none", dtype=object)
    order = rng.permutation(n)
    dwarfish = stars["phase"].isin(["ms", "sg"]).to_numpy()
    hot = (stars["teff"] > 6800).to_numpy()
    for k in ("planet", "eb", "grazing_eb", "pulsator", "rotator", "blend_eb"):
        cnt = int(round(mix.get(k, 0.0) * n))
        if cnt == 0:
            continue
        free = kind[order] == "none"
        if k == "planet" and planet_host_r_max is not None:
            ok = dwarfish & (stars["mag_r"] <= planet_host_r_max).to_numpy()
            cand = order[free & ok[order]]
        elif k in ("planet", "eb", "grazing_eb"):
            cand = order[free & dwarfish[order]]
        elif k == "pulsator":  # prefer delta Scuti-temperature stars, then anything
            cand = np.concatenate([order[free & hot[order]], order[free & ~hot[order]]])
        else:
            cand = order[free]
        kind[cand[:cnt]] = k
    return kind


def _positions(n, center, radius, rng):
    ra0, dec0 = center
    r = radius * np.sqrt(rng.random(n))
    th = rng.uniform(0, 2 * np.pi, n)
    dec = dec0 + r * np.sin(th)
    ra = ra0 + r * np.cos(th) / np.cos(np.radians(dec))
    return ra, dec


def _band_fluxes(mags_df, prefix="mag_"):
    return np.stack([schema.mag_to_njy(mags_df[f"{prefix}{b}"].to_numpy()) for b in BANDS], axis=1)


def _secondary_time(t0, period, ecc, omega):
    """Time of secondary conjunction after t0 (star 1 in front of star 2)."""
    f = -np.pi / 2 - omega
    E = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(f / 2))
    M = E - ecc * np.sin(E)
    t_sec = occult.time_of_periastron(t0, period, ecc, omega) + period * M / (2 * np.pi)
    return t0 + np.mod(t_sec - t0, period)


class _Model:
    """Noise-free per-point flux model for all stars (signal + blends)."""

    def __init__(self, stars, params, kind, F):
        self.stars, self.p, self.kind, self.F = stars, params, kind, F

    def _col(self, name, s):
        return self.p[name].to_numpy()[s]

    def evaluate(self, s, t, bidx):
        """Return (flux_nJy, baseline_nJy, in_primary, in_secondary) per point."""
        F = self.F
        fstar = F["star"][s, bidx]
        fcomp = F["comp"][s, bidx]
        fcont = F["cont"][s, bidx]
        baseline = fstar + fcomp + fcont
        flux = baseline.copy()
        prim = np.zeros(t.size, bool)
        sec = np.zeros(t.size, bool)
        k = self.kind[s]
        teff = self.stars["teff"].to_numpy()

        m = k == "planet"
        if m.any():
            ss = s[m]
            rel, intr = signals.planet_flux(
                t[m], bidx[m], teff[ss], *(self._col(c, ss) for c in ("period", "t0", "rp_rs", "a_rs", "inc", "ecc", "omega"))
            )
            flux[m] = fstar[m] * rel
            prim[m] = intr

        m = np.isin(k, ("eb", "grazing_eb"))
        if m.any():
            ss = s[m]
            rel, pr, se = signals.eb_flux(
                t[m], bidx[m], teff[ss], self._col("teff2", ss), fstar[m], fcomp[m],
                *(self._col(c, ss) for c in ("period", "t0", "rp_rs", "a_rs", "inc", "ecc", "omega", "q")),
            )
            flux[m] = (fstar[m] + fcomp[m]) * rel
            prim[m], sec[m] = pr, se

        m = k == "blend_eb"
        if m.any():
            ss = s[m]
            c1 = F["cont1"][ss, bidx[m]]
            c2 = F["cont2"][ss, bidx[m]]
            rel, pr, se = signals.eb_flux(
                t[m], bidx[m], self._col("cont_teff1", ss), self._col("teff2", ss), c1, c2,
                *(self._col(c, ss) for c in ("period", "t0", "rp_rs", "a_rs", "inc", "ecc", "omega", "q")),
            )
            flux[m] = fstar[m] + fcont[m] * rel
            prim[m], sec[m] = pr, se

        m = k == "rotator"
        if m.any():
            ss = s[m]
            rel = signals.rotator_flux(t[m], bidx[m], *(self._col(c, ss) for c in
                                       ("period", "amplitude", "t0", "spot_tau", "spot_phi", "harmonic")))
            flux[m] = fstar[m] * rel

        m = k == "pulsator"
        if m.any():
            ss = s[m]
            j = range(signals.N_MODES)
            rel = signals.pulsator_flux(t[m], bidx[m], [self._col(f"p{i}", ss) for i in j],
                                        [self._col(f"a{i}", ss) for i in j], [self._col(f"phi{i}", ss) for i in j])
            flux[m] = fstar[m] * rel

        return flux, baseline, prim, sec


def _draw_signal_params(stars, kind, rng, t_start, cfg):
    params = pd.DataFrame(index=stars.index)
    n = len(stars)
    F_comp = np.zeros((n, NB))
    F_cont = np.zeros((n, NB))
    F_cont1 = np.zeros((n, NB))
    F_cont2 = np.zeros((n, NB))

    def put(df):
        nonlocal params
        for c in df.columns:
            if c not in params:
                params[c] = np.nan if df[c].dtype.kind in "fiu" else None
            params.loc[df.index, c] = df[c]

    idx = stars.index[kind == "planet"]
    if len(idx):
        put(signals.draw_planets(stars.loc[idx], rng, t_start))

    for kname, graz in (("eb", False), ("grazing_eb", True)):
        idx = stars.index[kind == kname]
        if len(idx):
            eb = signals.draw_ebs(stars.loc[idx], rng, t_start, grazing=graz)
            F_comp[idx] = _band_fluxes(eb, "mag2_")
            put(eb.drop(columns=[f"mag2_{b}" for b in BANDS]))

    idx = stars.index[kind == "blend_eb"]
    if len(idx):
        # A fainter (or brighter) unresolved background/foreground EB inside the PSF.
        bg = draw_population(len(idx) * 3, rng, r_min=19.0, r_max=26.0, mw_fraction=0.0, system=cfg.system)
        bg = bg[bg["phase"].isin(["ms", "sg"])].iloc[: len(idx)]
        bg.index = idx
        eb = signals.draw_ebs(bg, rng, t_start, grazing=False)
        f1 = _band_fluxes(bg)
        f2 = _band_fluxes(eb, "mag2_")
        # Undiluted primary depth of the contaminating EB in r
        r = config.BANDS.index("r")
        rel, _, _ = signals.eb_flux(
            eb["t0"].to_numpy(), np.full(len(idx), r), bg["teff"].to_numpy(), eb["teff2"].to_numpy(),
            f1[:, r], f2[:, r], *(eb[c].to_numpy() for c in ("period", "t0", "rp_rs", "a_rs", "inc", "ecc", "omega", "q")),
        )
        D = 1 - rel
        d = 10 ** rng.uniform(np.log10(0.002), np.log10(0.03), len(idx))  # target diluted depth
        d = np.minimum(d, D / 1.5)
        f_target_r = schema.mag_to_njy(stars.loc[idx, "mag_r"].to_numpy()) * (1 + stars.loc[idx, "blend_frac"].to_numpy())
        f_cont_r = d * f_target_r / (D - d)  # total contaminant EB flux in r
        scale = f_cont_r / (f1[:, r] + f2[:, r])
        F_cont1[idx] = f1 * scale[:, None]
        F_cont2[idx] = f2 * scale[:, None]
        F_cont[idx] = F_cont1[idx] + F_cont2[idx]
        ebp = eb.drop(columns=[f"mag2_{b}" for b in BANDS])
        ebp["cont_teff1"] = bg["teff"].to_numpy()
        ebp["cont_radius1"] = bg["radius"].to_numpy()
        ebp["cont_mass1"] = bg["mass"].to_numpy()
        ebp["contaminant_mag_r"] = schema.njy_to_mag(f_cont_r)
        put(ebp)

    idx = stars.index[kind == "rotator"]
    if len(idx):
        put(signals.draw_rotators(stars.loc[idx], rng))
    idx = stars.index[kind == "pulsator"]
    if len(idx):
        put(signals.draw_pulsators(stars.loc[idx], rng))

    return params, dict(comp=F_comp, cont=F_cont, cont1=F_cont1, cont2=F_cont2)


def _load_cadence(cfg: SimConfig, rng):
    ra0, dec0 = cfg.field_center
    if cfg.cadence == "opsim":
        allv = cad.load_opsim_visits(cfg.opsim_name, dec_range=cad.dec_range_for(dec0, cfg.field_radius))
        v = cad.visits_near(allv, ra0, dec0, cfg.field_radius + cad.FOV_RADIUS_DEG)
        v = cad.restrict_years(v, cfg.years) if len(v) else v
        source = allv.attrs.get("source", "opsim")
        if len(v) == 0:
            raise ValueError(f"no OpSim visits near {cfg.field_center}")
    elif cfg.cadence == "synthetic":
        v = cad.synthetic_visits(ra0, dec0, years=cfg.years, seed=int(rng.integers(2**31)))
        source = "synthetic"
    else:
        raise ValueError(cfg.cadence)
    v = v.reset_index(drop=True)
    v.attrs["source"] = source
    return v


def simulate_dataset(
    n_stars: int = 1000,
    seed: int = 0,
    field_center=(config.LMC_RA_DEG, config.LMC_DEC_DEG),
    years: float = 10.0,
    mix="enriched",
    out_dir=None,
    visits: pd.DataFrame | None = None,
    verbose: bool = False,
    **kwargs,
):
    """Simulate Rubin-cadence LMC light curves and write them in schema layout.

    Parameters
    ----------
    n_stars, seed : number of stars and RNG seed. Output is deterministic
        given the seed and all other arguments (``chunk_size`` included,
        since noise is drawn per chunk).
    field_center : (ra, dec) degrees. Stars are spread over ``field_radius``.
    years : survey duration to keep (from the start of the cadence).
    mix : preset name ("enriched", "realistic", "quiet") or dict
        {kind: fraction}; remaining stars are "none".
    out_dir : directory for lightcurves/objects/truth parquet files and
        meta.json. If None, returns DataFrames in memory instead (small runs).
    visits : optional cadence table (columns of cad.VISIT_COLUMNS) to use
        instead of loading one; the footprint and fill-factor selection
        still apply per star.
    **kwargs : any other SimConfig field.

    Returns
    -------
    dict with keys "objects", "truth", "meta" and, when out_dir is None,
    "lightcurves" (DataFrames).
    """
    cfg = SimConfig(n_stars=n_stars, seed=seed, field_center=tuple(field_center), years=years, mix=mix, **kwargs)
    mix_d = resolve_mix(cfg.mix)
    tstart = time.time()
    ss = np.random.SeedSequence(seed)
    rng_pop, rng_sig, rng_cad, rng_vis, rng_chunks = (np.random.default_rng(s) for s in ss.spawn(5))
    chunk_seeds = ss.spawn(1)[0]

    # Cadence
    if visits is None:
        visits = _load_cadence(cfg, rng_cad)
    source = visits.attrs.get("source", "user")
    v_mjd = visits["mjd"].to_numpy()
    v_bidx = visits["band"].map({b: i for i, b in enumerate(BANDS)}).to_numpy()
    if np.any(pd.isna(v_bidx)):
        raise ValueError("unknown band in visits")
    v_bidx = v_bidx.astype(int)
    v_m5 = visits["m5"].to_numpy()
    v_see = visits["seeing"].to_numpy()
    v_ra, v_dec = visits["ra"].to_numpy(), visits["dec"].to_numpy()
    v_zp = rng_vis.normal(0, cfg.visit_zp_scatter, len(visits))
    med_see = np.array([np.median(v_see[v_bidx == i]) if np.any(v_bidx == i) else 1.0 for i in range(NB)])
    gamma = np.array([noise.GAMMA[b] for b in BANDS])
    t_start = float(v_mjd.min())

    # Stars
    stars = draw_population(n_stars, rng_pop, cfg.r_min, cfg.r_max, cfg.mw_fraction, cfg.system)
    ra, dec = _positions(n_stars, cfg.field_center, cfg.field_radius, rng_pop)
    has_blend = rng_pop.random(n_stars) < cfg.blend_probability
    lo, hi = cfg.blend_range
    stars["blend_frac"] = np.where(has_blend, 10 ** rng_pop.uniform(np.log10(lo), np.log10(hi), n_stars), 0.0)
    blend_tilt = rng_pop.normal(0, 0.15, n_stars)  # blend colour relative to star, mag per band step
    blend_beta = rng_pop.uniform(-1, 1, n_stars) * cfg.seeing_coupling

    kind = _assign_kinds(stars, mix_d, rng_sig, cfg.planet_host_r_max)
    params, F = _draw_signal_params(stars, kind, rng_sig, t_start, cfg)
    F["star"] = _band_fluxes(stars)
    band_steps = np.arange(NB) - BANDS.index("r")
    F["blend"] = F["star"] * stars["blend_frac"].to_numpy()[:, None] * 10 ** (-0.4 * blend_tilt[:, None] * band_steps[None, :])
    F_total = F["star"] + F["comp"] + F["cont"] + F["blend"]
    model = _Model(stars, params, kind, F)

    object_id = np.arange(n_stars, dtype="int64")
    objects = pd.DataFrame({"object_id": object_id, "ra": ra, "dec": dec})
    for i, b in enumerate(BANDS):
        objects[f"mag_{b}"] = schema.njy_to_mag(F_total[:, i])

    # Per-star accumulators
    n_vis = np.zeros(n_stars, int)
    n_prim = np.zeros(n_stars, int)
    n_sec = np.zeros(n_stars, int)
    snr2 = np.zeros(n_stars)

    writer = None
    lc_parts = []
    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        lc_schema = pa.schema([("object_id", pa.int64()), ("mjd", pa.float64()), ("band", pa.string()),
                               ("flux", pa.float64()), ("flux_err", pa.float64()), ("flag", pa.bool_())])
        writer = pq.ParquetWriter(out_dir / "lightcurves.parquet", lc_schema, compression="zstd")

    band_arr = np.array(BANDS, dtype=object)
    n_chunks = (n_stars + cfg.chunk_size - 1) // cfg.chunk_size
    for ci, cseed in enumerate(chunk_seeds.spawn(n_chunks)):
        rng = np.random.default_rng(cseed)
        lo_i, hi_i = ci * cfg.chunk_size, min(n_stars, (ci + 1) * cfg.chunk_size)
        sep = cad.angular_sep_deg(ra[lo_i:hi_i, None], dec[lo_i:hi_i, None], v_ra[None, :], v_dec[None, :])
        cover = (sep < cad.FOV_RADIUS_DEG) & (rng.random(sep.shape) < cfg.fill_factor)
        sl, vi = np.nonzero(cover)  # sorted by star, then visit (visits are time-sorted)
        s = sl + lo_i
        t = v_mjd[vi]
        bidx = v_bidx[vi]

        flux, baseline, prim, sec = model.evaluate(s, t, bidx)
        ecl = prim | sec
        deficit = np.where(ecl, baseline - flux, 0.0)  # noise-free signal, for truth S/N
        # Unresolved static blend light, leaking with seeing
        fbl = F["blend"][s, bidx]
        flux = flux + fbl * (1 + blend_beta[s] * (v_see[vi] / med_see[bidx] - 1))
        baseline = baseline + fbl
        # Per-visit calibration error, common to all stars
        flux = flux * 10 ** (-0.4 * v_zp[vi])

        m_base = schema.njy_to_mag(baseline)
        err = noise.flux_err(baseline, m_base, v_m5[vi], gamma[bidx], cfg.sigma_sys)
        obs = flux + rng.normal(0, 1, s.size) * err

        # Outliers (cosmic rays, ghosts, bad subtractions) and flags
        out = rng.random(s.size) < cfg.outlier_rate
        sign = np.where(rng.random(s.size) < 0.7, 1.0, -1.0)
        obs = np.where(out, obs + sign * err * rng.uniform(5, 50, s.size), obs)
        flag = (out & (rng.random(s.size) < 0.6)) | (rng.random(s.size) < cfg.flag_rate)

        # Truth accumulators: expected eclipse/transit S/N from the noise-free model
        np.add.at(snr2, s, (deficit / err) ** 2)
        n_vis += np.bincount(s, minlength=n_stars)
        n_prim += np.bincount(s[prim], minlength=n_stars)
        n_sec += np.bincount(s[sec], minlength=n_stars)

        chunk = pd.DataFrame({"object_id": object_id[s], "mjd": t, "band": band_arr[bidx],
                              "flux": obs, "flux_err": err, "flag": flag})
        if writer is not None:
            writer.write_table(pa.Table.from_pandas(chunk, schema=lc_schema, preserve_index=False))
        else:
            lc_parts.append(chunk)
        if verbose:
            print(f"  chunk {ci + 1}/{n_chunks}: {s.size} rows, {time.time() - tstart:.1f}s", flush=True)
    if writer is not None:
        writer.close()

    truth = _build_truth(stars, params, kind, F, F_total, object_id, model, n_vis, n_prim, n_sec, snr2)

    meta = dict(
        config={k: v for k, v in asdict(cfg).items()},
        mix_resolved=mix_d,
        cadence_source=source,
        n_field_visits=int(len(visits)),
        visits_per_band_field=cad.per_band_counts(visits),
        kind_counts=pd.Series(kind).value_counts().to_dict(),
        median_visits_per_star=float(np.median(n_vis)),
        runtime_s=round(time.time() - tstart, 1),
        generator="lmc_transits.simulate",
    )
    result = {"objects": objects, "truth": truth, "meta": meta}
    if out_dir is not None:
        objects.to_parquet(out_dir / "objects.parquet", index=False)
        truth.to_parquet(out_dir / "truth.parquet", index=False)
        (out_dir / "meta.json").write_text(json.dumps(meta, indent=2, default=str))
    else:
        result["lightcurves"] = pd.concat(lc_parts, ignore_index=True) if lc_parts else pd.DataFrame(
            columns=list(schema.LIGHTCURVE_COLUMNS))
    return result


def _build_truth(stars, params, kind, F, F_total, object_id, model, n_vis, n_prim, n_sec, snr2):
    n = len(stars)
    truth = pd.DataFrame({"object_id": object_id, "kind": kind})
    for c in ("period", "t0", "duration"):
        truth[c] = params[c].to_numpy(dtype=float) if c in params else np.nan

    # Observed (diluted) depths per band from the noise-free model at conjunction.
    transiting = np.isin(kind, ("planet", "eb", "grazing_eb", "blend_eb"))
    idx = np.flatnonzero(transiting)
    depth = np.full((n, NB), np.nan)
    depth2 = np.full(n, np.nan)
    if idx.size:
        p = params.iloc[idx]
        t0 = p["t0"].to_numpy(float)
        r = BANDS.index("r")
        for bi in range(NB):
            flux, base, _, _ = model.evaluate(idx, t0, np.full(idx.size, bi))
            depth[idx, bi] = (base - flux) / F_total[idx, bi]
        ebm = kind[idx] != "planet"
        if ebm.any():
            j = idx[ebm]
            pe = params.iloc[j]
            ts = _secondary_time(pe["t0"].to_numpy(float), pe["period"].to_numpy(float),
                                 pe["ecc"].to_numpy(float), np.radians(pe["omega"].to_numpy(float)))
            flux, base, _, _ = model.evaluate(j, ts, np.full(j.size, r))
            depth2[j] = (base - flux) / F_total[j, r]
    truth["depth"] = depth[:, BANDS.index("r")]
    for bi, b in enumerate(BANDS):
        truth[f"depth_{b}"] = depth[:, bi]
    truth["depth_secondary"] = depth2

    for c in ("rp_rs", "rp_rjup", "a_rs", "b", "inc", "ecc", "omega", "q", "mass2", "radius2", "teff2",
              "contaminant_mag_r", "amplitude"):
        truth[c] = params[c].to_numpy(dtype=float) if c in params else np.nan
    truth["subtype"] = params["subtype"].to_numpy() if "subtype" in params else None
    truth["star_mass"] = stars["mass"].to_numpy()
    truth["star_radius"] = stars["radius"].to_numpy()
    truth["star_teff"] = stars["teff"].to_numpy()
    truth["star_logg"] = stars["logg"].to_numpy()
    truth["star_phase"] = stars["phase"].to_numpy()
    truth["population"] = stars["population"].to_numpy()
    truth["star_mag_r"] = stars["mag_r"].to_numpy()
    r = BANDS.index("r")
    truth["blend_frac_r"] = F["blend"][:, r] / F["star"][:, r]
    truth["dilution_r"] = F["star"][:, r] / F_total[:, r]  # target-star share of measured r flux
    truth["n_visits"] = n_vis
    truth["n_in_transit"] = n_prim
    truth["n_in_secondary"] = n_sec
    truth["snr_expected"] = np.sqrt(snr2)
    truth.loc[~np.isin(kind, ("planet", "eb", "grazing_eb", "blend_eb")), "snr_expected"] = np.nan
    return truth
