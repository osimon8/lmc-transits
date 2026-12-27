"""Parametric LMC (plus optional Milky Way foreground) stellar population.

This is a deliberately simple "toy isochrone" model, good enough for transit
geometry, limb darkening and realistic magnitudes/colours. It is NOT a
replacement for PARSEC/MIST isochrones. Ingredients:

* Mass: Kroupa IMF (dN/dM ~ M^-2.3) between 0.7 and 4 Msun for LMC stars.
* Age: LMC-like star formation history: 60% uniform 0.3-5 Gyr (the
  intermediate-age burst), 40% uniform 5-12 Gyr.
* Main sequence (metal-poor, Z~0.008): L_ZAMS = 0.85 M^4.3 and
  R_ZAMS = 0.85 M^0.8 for M>0.7 (continuous M^3.2 and M^0.9 below);
  lifetime t_MS = 9 Gyr M^-2.5. During the MS L grows by x2 and R by x1.6
  (quadratically in fractional age), which reproduces the turnoff "hook"
  region crudely.
* Subgiants: the next 12% of t_MS; Teff falls linearly to 5000 K, L rises
  by 50%.
* Red giant branch: the next 8% of t_MS, time-weighted toward the base
  (L from 1.5 L_TAMS up by 2.5 dex), Teff 5000 -> 4100 K. A red clump
  (L~45, Teff~4900 K) takes 30% of the post-MS stars.
* Colours: tabulated dwarf colours vs Teff in SDSS-like ugrizy (AB) from
  Covey et al. (2007) / Pecaut & Mamajek-like loci, made 0.1 mag bluer in
  u-g for [Fe/H]~-0.4. Giants use the same Teff-colour relation. LSST and
  SDSS bands are treated as identical. Bolometric correction BC_V(Teff)
  from Flower (1996)-like values; V-r = 0.41(g-r)-0.01 (Jester et al. 2005).
* Distance modulus 18.477 (config) with 0.05 mag depth scatter;
  extinction E(B-V) ~ lognormal around 0.1 with R_band coefficients for
  LSST filters (A_b/E(B-V) = 4.145, 3.237, 2.273, 1.684, 1.323, 1.088).
* Milky Way foreground (optional): K/M and G dwarfs at 1-30 kpc
  (halo/thick disk), E(B-V) 0.06.

Stars are drawn by rejection until n stars have r in [r_min, r_max] (the
total flux of any EB companion is NOT included in that cut).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

BANDS = config.BANDS
EXT_COEFF = dict(zip(BANDS, (4.145, 3.237, 2.273, 1.684, 1.323, 1.088)))
SUN_TEFF = 5772.0
SUN_MBOL = 4.74

# Teff, u-g, g-r, r-i, i-z, z-y, BC_V
_COLOUR_TABLE = np.array(
    [
        [3200, 2.65, 1.55, 1.50, 0.80, 0.45, -2.70],
        [3500, 2.60, 1.48, 1.05, 0.55, 0.30, -1.90],
        [3850, 2.55, 1.35, 0.65, 0.35, 0.20, -1.20],
        [4100, 2.45, 1.20, 0.48, 0.27, 0.15, -0.85],
        [4400, 2.30, 1.00, 0.35, 0.19, 0.11, -0.60],
        [4800, 2.00, 0.80, 0.27, 0.13, 0.08, -0.35],
        [5250, 1.70, 0.62, 0.20, 0.08, 0.05, -0.20],
        [5772, 1.35, 0.44, 0.11, 0.03, 0.02, -0.07],
        [6100, 1.15, 0.36, 0.10, 0.02, 0.01, -0.03],
        [6500, 1.05, 0.28, 0.08, 0.01, 0.00, -0.01],
        [7200, 1.05, 0.13, 0.02, -0.03, -0.02, 0.00],
        [8000, 1.10, 0.00, -0.06, -0.08, -0.04, -0.05],
        [9000, 1.10, -0.15, -0.13, -0.15, -0.06, -0.15],
        [10000, 1.00, -0.25, -0.18, -0.20, -0.08, -0.35],
        [12000, 0.70, -0.32, -0.25, -0.25, -0.10, -0.75],
        [15000, 0.40, -0.40, -0.30, -0.30, -0.12, -1.30],
    ]
)
_UG_METAL_POOR_SHIFT = -0.10


def _interp(teff, col):
    return np.interp(teff, _COLOUR_TABLE[:, 0], _COLOUR_TABLE[:, col])


def absolute_mags(teff, lum, metal_poor=True):
    """Absolute AB ugrizy magnitudes from Teff [K] and L [Lsun].

    Returns dict band -> array.
    """
    teff = np.asarray(teff, float)
    ug, gr, ri, iz, zy, bcv = (_interp(teff, c) for c in range(1, 7))
    ug = ug + np.where(metal_poor, _UG_METAL_POOR_SHIFT, 0.0)
    mbol = SUN_MBOL - 2.5 * np.log10(lum)
    mv = mbol - bcv
    mr = mv - (0.41 * gr - 0.01)
    mg = mr + gr
    return {"u": mg + ug, "g": mg, "r": mr, "i": mr - ri, "z": mr - ri - iz, "y": mr - ri - iz - zy}


def ms_lifetime(mass):
    return 9.0 * np.asarray(mass) ** -2.5  # Gyr, metal-poor


def zams(mass):
    mass = np.asarray(mass, float)
    lum = np.where(mass > 0.7, 0.85 * mass**4.3, 0.183 * (mass / 0.7) ** 3.2)
    rad = np.where(mass > 0.7, 0.85 * mass**0.8, 0.638 * (mass / 0.7) ** 0.9)
    return lum, rad


def teff_from(lum, rad):
    return SUN_TEFF * (np.asarray(lum) / np.asarray(rad) ** 2) ** 0.25


def radius_from(lum, teff):
    return np.sqrt(np.asarray(lum)) * (SUN_TEFF / np.asarray(teff)) ** 2


def main_sequence(mass, frac_age):
    """L, R, Teff of a main-sequence star at fractional MS age in [0, 1]."""
    l0, r0 = zams(mass)
    f = np.clip(frac_age, 0, 1)
    lum = l0 * (1 + f**1.5)
    rad = r0 * (1 + 0.6 * f**2)
    return lum, rad, teff_from(lum, rad)


def evolve(mass, age, rng):
    """Phase ('ms','sg','rgb','rc', or 'dead'), L, R, Teff, logg for given mass/age [Gyr]."""
    mass = np.asarray(mass, float)
    tms = ms_lifetime(mass)
    x = np.asarray(age) / tms
    n = mass.size
    lum = np.full(n, np.nan)
    rad = np.full(n, np.nan)
    teff = np.full(n, np.nan)
    phase = np.full(n, "dead", dtype=object)

    ms = x < 1
    lum[ms], rad[ms], teff[ms] = main_sequence(mass[ms], x[ms])
    phase[ms] = "ms"

    l_tams, r_tams, t_tams = main_sequence(mass, 1.0)
    sg = (x >= 1) & (x < 1.12)
    g = (x[sg] - 1) / 0.12
    teff[sg] = t_tams[sg] + (5000 - t_tams[sg]) * g
    lum[sg] = l_tams[sg] * (1 + 0.5 * g)
    phase[sg] = "sg"

    post = (x >= 1.12) & (x < 1.20)
    clump = post & (rng.random(n) < 0.3)
    rgb = post & ~clump
    h = ((x[rgb] - 1.12) / 0.08) ** 2  # more time near the RGB base
    lum[rgb] = 1.5 * l_tams[rgb] * 10 ** (2.5 * h)
    teff[rgb] = 5000 - 900 * h
    phase[rgb] = "rgb"
    lum[clump] = 45 * 10 ** rng.normal(0, 0.08, clump.sum())
    teff[clump] = 4900 + rng.normal(0, 80, clump.sum())
    phase[clump] = "rc"

    evolved = sg | post
    rad[evolved] = radius_from(lum[evolved], teff[evolved])
    with np.errstate(invalid="ignore", divide="ignore"):
        logg = 4.438 + np.log10(mass) - 2 * np.log10(rad)
    return phase, lum, rad, teff, logg


def _kroupa(rng, n, lo, hi, slope=2.3):
    a = 1 - slope
    u = rng.random(n)
    return (lo**a + u * (hi**a - lo**a)) ** (1 / a)


def _draw_lmc(rng, n):
    mass = _kroupa(rng, n, 0.7, 4.0)
    young = rng.random(n) < 0.6
    age = np.where(young, rng.uniform(0.3, 5.0, n), rng.uniform(5.0, 12.0, n))
    phase, lum, rad, teff, logg = evolve(mass, age, rng)
    dm = config.LMC_DISTANCE_MODULUS + rng.normal(0, 0.05, n)
    ebv = np.clip(rng.lognormal(np.log(0.1), 0.4, n), 0.02, 0.5)
    return dict(mass=mass, age=age, phase=phase, lum=lum, radius=rad, teff=teff, logg=logg,
                dist_mod=dm, ebv=ebv, population=np.full(n, "lmc", dtype=object))


# Other target systems (Track B beyond the LMC; see docs/track-b-targets.md). Each is drawn
# like the LMC but with its own distance, extinction and star-formation history.
SYSTEMS = {
    # omega Cen: 5.43 kpc (Baumgardt & Vasiliev 2021), E(B-V) = 0.12 (Harris 2010 ed.).
    # One old population (11.5-13 Gyr) treated as metal-poor; spread in [Fe/H] ignored.
    "omega_cen": dict(dm=13.67, dm_sd=0.02, ebv=0.12, ebv_sd=0.05, m_lo=0.4, m_hi=1.0,
                      ages=[(1.0, 11.5, 13.0)]),
    # Sagittarius dSph main body near M54: (m-M)0 = 17.13 (Sollima+2010), E(B-V) ~ 0.15
    # patchy. 70% old (8-12 Gyr, [Fe/H] ~ -0.5 to -1.5) and 30% intermediate-age
    # (2-6 Gyr, the metal-rich nuclear populations).
    "sgr": dict(dm=17.13, dm_sd=0.08, ebv=0.15, ebv_sd=0.25, m_lo=0.5, m_hi=2.0,
                ages=[(0.7, 8.0, 12.0), (0.3, 2.0, 6.0)]),
}


def _draw_system(rng, n, name):
    p = SYSTEMS[name]
    mass = _kroupa(rng, n, p["m_lo"], p["m_hi"])
    u = rng.random(n)
    age = np.empty(n)
    edges = np.cumsum([w for w, _, _ in p["ages"]])
    for k, (w, lo, hi) in enumerate(p["ages"]):
        m = (u < edges[k]) & (u >= (edges[k - 1] if k else 0))
        age[m] = rng.uniform(lo, hi, m.sum())
    phase, lum, rad, teff, logg = evolve(mass, age, rng)
    dm = p["dm"] + rng.normal(0, p["dm_sd"], n)
    ebv = np.clip(rng.lognormal(np.log(p["ebv"]), p["ebv_sd"], n), 0.02, 0.6)
    return dict(mass=mass, age=age, phase=phase, lum=lum, radius=rad, teff=teff, logg=logg,
                dist_mod=dm, ebv=ebv, population=np.full(n, name, dtype=object))


def _draw_mw(rng, n):
    mass = _kroupa(rng, n, 0.3, 1.0)
    age = rng.uniform(8, 12, n)
    phase, lum, rad, teff, logg = evolve(mass, age, rng)
    dist_kpc = 10 ** rng.uniform(np.log10(1.0), np.log10(30.0), n)
    dm = 5 * np.log10(dist_kpc * 100)
    ebv = np.full(n, 0.06)
    return dict(mass=mass, age=age, phase=phase, lum=lum, radius=rad, teff=teff, logg=logg,
                dist_mod=dm, ebv=ebv, population=np.full(n, "mw", dtype=object))


def apparent_mags(teff, lum, dist_mod, ebv, metal_poor=True):
    absm = absolute_mags(teff, lum, metal_poor)
    return {b: absm[b] + dist_mod + EXT_COEFF[b] * ebv for b in BANDS}


def draw_population(
    n: int,
    rng: np.random.Generator,
    r_min: float = 19.0,
    r_max: float = 24.5,
    mw_fraction: float = 0.02,
    system: str = "lmc",
) -> pd.DataFrame:
    """Draw n stars with apparent r in [r_min, r_max].

    ``system``: "lmc" (default) or a key of SYSTEMS ("omega_cen", "sgr").
    Columns: mass, age, phase, lum, radius, teff, logg, dist_mod, ebv,
    population (the system name, or 'mw'), mag_<band> (intrinsic, no blending).
    """
    main = _draw_lmc if system == "lmc" else (lambda rng, n: _draw_system(rng, n, system))
    n_mw = rng.binomial(n, mw_fraction) if mw_fraction > 0 else 0
    parts = []
    for count, drawer, metal_poor in ((n - n_mw, main, True), (n_mw, _draw_mw, False)):
        got, need = [], count
        while need > 0:
            batch = drawer(rng, max(4 * need, 1000))
            ok = batch["phase"] != "dead"
            mags = apparent_mags(batch["teff"], batch["lum"], batch["dist_mod"], batch["ebv"], metal_poor)
            with np.errstate(invalid="ignore"):
                ok &= (mags["r"] >= r_min) & (mags["r"] <= r_max)
            df = pd.DataFrame(batch)
            for b in BANDS:
                df[f"mag_{b}"] = mags[b]
            df = df[ok].iloc[:need]
            got.append(df)
            need -= len(df)
        if got:
            parts.append(pd.concat(got, ignore_index=True))
    pop = pd.concat(parts, ignore_index=True)
    # shuffle so MW stars aren't all at the end
    pop = pop.iloc[rng.permutation(len(pop))].reset_index(drop=True)
    return pop


def companion(primary_mass, age, q, rng):
    """Main-sequence (or evolved) companion of mass q*M1 with the same age."""
    m2 = np.asarray(primary_mass) * np.asarray(q)
    phase, lum, rad, teff, logg = evolve(m2, age, rng)
    # Low-mass companions (<0.7) fall off the LMC IMF range; zams() handles them.
    return m2, lum, rad, teff, logg
