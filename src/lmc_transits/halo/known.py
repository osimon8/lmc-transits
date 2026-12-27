"""Known-object check: is a detected signal something already catalogued?

For every non-noise result of a search job this asks two questions:

1. **Same star.** Is the star itself a known planet host, a TESS Object of Interest (TOI),
   a catalogued eclipsing binary, or a known variable star? And does the catalogued
   period match the period we found?
2. **Neighbours.** Is there a catalogued eclipsing binary, TOI or periodic variable
   within ``radius_arcsec`` whose period matches ours? TESS pixels are 21" wide and
   photometric apertures a few pixels across, so light from a neighbour's eclipses
   routinely lands in the target's aperture. A period match with a neighbour is
   strong evidence of such contamination (Coughlin et al. 2014, "ephemeris matching").

Catalogues (cached under DATA_DIR/catalogs/, ``refresh=True`` re-downloads). The list,
with what each is matched on, is ``catalog_list()`` and docs/known-objects.md:

- planets and planet candidates: ExoFOP TOIs and CTOIs (community TOIs), NASA Exoplanet
  Archive confirmed planets, Kepler KOIs and K2 candidates, published TESS candidate lists
  (Montalto+2020 DIAmante, Olmschenk+2021, Cacciapuoti+2022 Triple-9, Melton+2024 DTARPS-S),
  Gaia DR3 transit candidates, SIMBAD planets/candidates attached to the star
- eclipsing binaries: TESS EBs (Prša+2022, 2-min targets), TESS Ten Thousand (Kostov+2025,
  full-frame images), Gaia DR3 eclipsing binaries
- binaries: Gaia DR3 non-single-star orbits, SIMBAD object types
- variables: AAVSO VSX, ASAS-SN, ZTF periodic variables, TESS short-period variables
  (Olmschenk+2024), Gaia DR3 variability classification

Each result gets a ``status`` (first matching rule wins):

    known_planet     same star, confirmed planet (archive, or TOI dispositioned CP/KP) at our period
    known_fp         same star, TOI/CTOI/KOI/list entry dispositioned false positive at our period
    toi              same star, TOI still under study (PC/APC/…) at our period
    known_pc         same star listed as a planet candidate somewhere else (CTOI, published
                     list, Gaia, KOI/K2, SIMBAD) at our period: found before, not by TESS's TOI process
    known_eb         same star in an eclipsing-binary catalogue (any period: an EB host
                     makes a planet interpretation unlikely either way), or a Gaia orbit /
                     spectroscopic binary at our period
    contaminated     a neighbour within the radius has a matching period
    known_host       same star hosts a known planet, TOI or candidate, but at a different
                     period: possibly an additional planet, worth a close look
    known_binary     same star is a catalogued binary (Gaia orbit, SIMBAD) at another period
    known_variable   same star is a catalogued (non-eclipsing) variable
    systematic       period falls in a pile-up of the job's period distribution (see
                     ``systematic_periods``); spacecraft-orbit and momentum-dump artefacts
    new              none of the above

and ``matches``: every catalogue entry that contributed, with separation and period ratio.
"""

from __future__ import annotations

import io
import json
import time
from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

from .. import config

CAT_DIR = config.DATA_DIR / "catalogs"

TOI_URL = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
PS_URL = ("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
          "select+pl_name,hostname,tic_id,gaia_dr3_id,ra,dec,pl_orbper,pl_tranmid,tran_flag,disc_facility"
          "+from+pscomppars&format=csv")
CTOI_URL = "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv"
ARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap"
# Mirrors, tried in turn when a query fails (CDS Strasbourg has been offline since a
# cybersecurity incident in Nov 2026; the CfA mirror holds data up to 2026-10-14).
SIMBAD_TAPS = [SIMBAD_TAP, "https://simbad.cfa.harvard.edu/simbad/sim-tap", "https://simbad.idia.ac.za/simbad/sim-tap"]


def simbad_search(q, attempts=8, log=print):
    """Run an ADQL query on SIMBAD, rotating through the mirrors with backoff."""
    import pyvo
    last = None
    for a in range(attempts):
        url = SIMBAD_TAPS[a % len(SIMBAD_TAPS)]
        try:
            return pyvo.dal.TAPService(url).search(q).to_table().to_pandas()
        except Exception as e:
            last = e
            log(f"  SIMBAD {url.split('/')[2]} failed ({type(e).__name__}); retrying")
            time.sleep(min(60, 5 * 2 ** (a // len(SIMBAD_TAPS))))
    raise last
TESS_EB_CAT = "J/ApJS/258/16/tess-ebs"
VSX_CAT = "B/vsx/vsx"
ASASSN_CAT = "II/366/catv2021"
ZTF_CAT = "J/ApJS/249/18/table2"

# Simple period ratios (ours / catalogued) that count as "the same signal": half/double
# periods are the usual BLS aliases, and EBs with equal eclipses are often found at P/2.
RATIOS = [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2)]
# VSX types that are eclipsing binaries (VSX type codes; "E" covers EA/EB/EW and subtypes).
VSX_ECLIPSING = ("E", "EA", "EB", "EW", "ELL")


@dataclass
class KnownConfig:
    radius_arcsec: float = 150.0      # neighbour search radius (~7 TESS pixels)
    same_star_arcsec: float = 5.0     # positional match for catalogues without ids
    period_tol: float = 0.003         # fractional tolerance on the period ratio
    systematic_sigma: float = 5.0     # pile-up threshold in the period histogram (seed)
    systematic_grow_sigma: float = 2.0  # ...and pile-ups extend while neighbouring bins exceed this
    systematic_bin: float = 0.02      # histogram bin width in log10(period)


# ---------------------------------------------------------------- catalogues

def _fetch(url, log):
    import httpx
    log(f"  downloading {url[:80]}…")
    r = httpx.get(url, timeout=300, follow_redirects=True)
    r.raise_for_status()
    return r.text


def _cached(name, build, refresh, log):
    p = CAT_DIR / f"{name}.parquet"
    if p.exists() and not refresh:
        return pd.read_parquet(p)
    df = build(log)
    p.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(p)
    (CAT_DIR / f"{name}.meta.json").write_text(json.dumps({"rows": len(df), "retrieved": time.time()}))
    log(f"  {name}: {len(df)} rows -> {p}")
    return df


def _sexa_to_deg(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(list(ra), list(dec), unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


def toi_catalog(refresh=False, log=print):
    def build(log):
        df = pd.read_csv(io.StringIO(_fetch(TOI_URL, log)))
        ra, dec = _sexa_to_deg(df["RA"], df["Dec"])
        return pd.DataFrame({"tic": df["TIC ID"].astype("int64"), "toi": df["TOI"].astype(str),
                             "disposition": df["TFOPWG Disposition"].fillna(df["TESS Disposition"]).fillna("").astype(str),
                             "period": pd.to_numeric(df["Period (days)"], errors="coerce"),
                             "epoch_bjd": pd.to_numeric(df["Epoch (BJD)"], errors="coerce"),
                             "depth_ppm": pd.to_numeric(df["Depth (ppm)"], errors="coerce"),
                             "ra": ra, "dec": dec})
    return _cached("toi", build, refresh, log)


def planet_catalog(refresh=False, log=print):
    def build(log):
        df = pd.read_csv(io.StringIO(_fetch(PS_URL, log)))
        tic = pd.to_numeric(df["tic_id"].astype(str).str.replace("TIC ", "", regex=False), errors="coerce").astype("Int64")
        gaia = pd.to_numeric(df["gaia_dr3_id"].astype(str).str.replace("Gaia DR3 ", "", regex=False),
                             errors="coerce")
        # pandas parses 19-digit ids as float; re-parse the strings to keep them exact.
        gaia = df["gaia_dr3_id"].astype(str).str.extract(r"(\d+)")[0].map(lambda s: int(s) if isinstance(s, str) else None)
        return pd.DataFrame({"name": df["pl_name"], "host": df["hostname"], "tic": tic,
                             "gaia_dr3": pd.array(gaia, dtype="Int64"),
                             "period": pd.to_numeric(df["pl_orbper"], errors="coerce"),
                             "transiting": df["tran_flag"].fillna(0).astype(int) == 1,
                             "ra": df["ra"], "dec": df["dec"], "facility": df["disc_facility"]})
    return _cached("planets", build, refresh, log)


def tess_eb_catalog(refresh=False, log=print):
    def build(log):
        from ..vizier import vizier
        log(f"  downloading VizieR {TESS_EB_CAT}…")
        t = vizier(row_limit=-1, columns=["TIC", "RAJ2000", "DEJ2000", "Per", "BJD0", "Morph"]).get_catalogs(TESS_EB_CAT)[0]
        df = t.to_pandas()
        return pd.DataFrame({"tic": df["TIC"].astype("int64"), "ra": df["RAJ2000"], "dec": df["DEJ2000"],
                             "period": df["Per"], "epoch_bjd": df["BJD0"], "morph": df["Morph"]})
    return _cached("tess_ebs", build, refresh, log)


def ctoi_catalog(refresh=False, log=print):
    """ExoFOP Community TOIs: candidates submitted by teams outside the TESS project
    (Planet Hunters, independent pipelines, ...). Some were later promoted to TOIs."""
    def build(log):
        df = pd.read_csv(io.StringIO(_fetch(CTOI_URL, log)), dtype={"CTOI": str, "Promoted to TOI": str})
        disp = df["TFOPWG Disposition"].fillna(df["User Disposition"]).fillna("").astype(str)
        return pd.DataFrame({"tic": df["TIC ID"].astype("int64"), "name": "CTOI " + df["CTOI"].astype(str),
                             "disposition": disp, "toi": df["Promoted to TOI"].fillna("").astype(str),
                             "period": pd.to_numeric(df["Period (days)"], errors="coerce"),
                             "epoch_bjd": pd.to_numeric(df["Transit Epoch (BJD)"], errors="coerce"),
                             "depth_ppm": pd.to_numeric(df["Depth ppm"], errors="coerce"),
                             "ra": pd.to_numeric(df["RA"], errors="coerce"), "dec": pd.to_numeric(df["Dec"], errors="coerce"),
                             "source": df.get("User", pd.Series([""] * len(df))).fillna("").astype(str)})
    return _cached("ctoi", build, refresh, log)


def _vizier_table(cat, columns, log):
    from ..vizier import vizier
    log(f"  downloading VizieR {cat}…")
    return vizier(row_limit=-1, columns=columns).get_catalogs(cat)[0].to_pandas()


def tess10k_catalog(refresh=False, log=print):
    """TESS Ten Thousand EBs (Kostov+2025, VizieR J/ApJS/279/50): 10,001 EBs found in
    full-frame images, so unlike Prša+2022 it covers stars without 2-min data. Table 3 is
    the 7,936 new EBs, table 4 the 2,065 known ones with TESS periods."""
    def build(log):
        a = _vizier_table("J/ApJS/279/50/table3", ["TIC", "RAJ2000", "DEJ2000", "Per", "T0-pri", "Depth-pri"], log)
        b = _vizier_table("J/ApJS/279/50/table4", ["TIC", "RAJ2000", "DEJ2000", "Per-TESS", "T0-TESS"], log)
        a = pd.DataFrame({"tic": a["TIC"], "ra": a["RAJ2000"], "dec": a["DEJ2000"], "period": a["Per"],
                          "disposition": "EB (new in TESS 10k)"})
        b = pd.DataFrame({"tic": b["TIC"], "ra": b["RAJ2000"], "dec": b["DEJ2000"], "period": b["Per-TESS"],
                          "disposition": "EB (known, TESS 10k period)"})
        df = pd.concat([a, b], ignore_index=True)
        df["tic"] = df["tic"].astype("int64")
        return df
    return _cached("tess10k", build, refresh, log)


# Published lists not (yet) on VizieR, entered by hand from the papers. Every row names its
# source; see docs/references.md.
MANUAL_LITERATURE = [
    # Bashi, Kunimoto et al. 2026 (arXiv:2605.19000), halo hot-Jupiter search, Tables 1-2
    {"tic": 421991589, "ra": 340.0384890, "dec": 0.1505997, "period": 5.001197, "disposition": "PC",
     "catalog": "Bashi+2026 (halo HJ search)"},
    {"tic": 263176654, "ra": 17.9010935, "dec": -80.3454977, "period": 5.104095, "disposition": "PC",
     "catalog": "Bashi+2026 (halo HJ search; grazing, b~1.14)"},
    {"tic": 7262939, "ra": 33.8679611, "dec": -47.4653189, "period": 2.306403, "disposition": "FP",
     "catalog": "Bashi+2026 (too large, b>1)"},
    {"tic": 150902766, "ra": 4.2190518, "dec": 20.4333988, "period": 7.82061, "disposition": "FP",
     "catalog": "Bashi+2026 (TOI-6235.01: too large, b>1)"},
]


def literature_candidates(refresh=False, log=print):
    """Published TESS planet-candidate lists from independent searches, one table:
    Montalto+2020 (DIAmante), Olmschenk+2021 (neural network), Cacciapuoti+2022 (Planet
    Hunters TESS 'Triple-9'), Melton+2024 (DTARPS-S, incl. the Galactic-plane list), plus
    MANUAL_LITERATURE (Bashi+2026)."""
    def build(log):
        parts = []
        t = _vizier_table("J/MNRAS/498/1726/table7", ["TIC", "RA_ICRS", "DE_ICRS", "p"], log)
        parts.append(pd.DataFrame({"tic": t["TIC"], "ra": t["RA_ICRS"], "dec": t["DE_ICRS"], "period": t["p"],
                                   "disposition": "PC", "catalog": "DIAmante (Montalto+2020)"}))
        t = _vizier_table("J/AJ/161/273/table1", ["TIC", "_RA", "_DE", "Porb"], log)
        parts.append(pd.DataFrame({"tic": t["TIC"], "ra": t["_RA"], "dec": t["_DE"], "period": t["Porb"],
                                   "disposition": "PC", "catalog": "Olmschenk+2021"}))
        t = _vizier_table("J/MNRAS/513/102/table2", ["TIC", "_RA", "_DE", "Per", "Disp"], log)
        parts.append(pd.DataFrame({"tic": t["TIC"], "ra": t["_RA"], "dec": t["_DE"], "period": t["Per"],
                                   "disposition": t["Disp"].astype(str), "catalog": "PHT Triple-9 (Cacciapuoti+2022)"}))
        for tab in ("table1", "table4"):
            t = _vizier_table(f"J/AJ/167/203/{tab}", ["TIC", "RA_ICRS", "DE_ICRS", "Period"], log)
            parts.append(pd.DataFrame({"tic": t["TIC"], "ra": t["RA_ICRS"], "dec": t["DE_ICRS"], "period": t["Period"],
                                       "disposition": "PC", "catalog": "DTARPS-S (Melton+2024)"}))
        parts.append(pd.DataFrame(MANUAL_LITERATURE))
        df = pd.concat(parts, ignore_index=True)
        df = df[pd.to_numeric(df["tic"], errors="coerce").notna()]
        df["tic"] = df["tic"].astype("int64")
        df["period"] = pd.to_numeric(df["period"], errors="coerce")
        return df
    return _cached("literature_pcs", build, refresh, log)


def tess_variables_catalog(refresh=False, log=print):
    """Short-period variables in TESS FFI light curves (Olmschenk+2024, J/AJ/168/83)."""
    def build(log):
        t = _vizier_table("J/AJ/168/83/table1", ["TIC", "_RA", "_DE", "Per"], log)
        return pd.DataFrame({"tic": t["TIC"].astype("int64"), "ra": t["_RA"], "dec": t["_DE"],
                             "period": pd.to_numeric(t["Per"], errors="coerce"), "disposition": "short-period variable"})
    return _cached("tess_short_period_vars", build, refresh, log)


def kepler_k2_catalog(refresh=False, log=print):
    """Kepler KOIs (cumulative table) and K2 candidates from the NASA Exoplanet Archive.
    Halo stars in the K2 ecliptic fields can have K2 data; matched by position."""
    def build(log):
        k = pd.read_csv(io.StringIO(_fetch(ARCHIVE_TAP + "select+kepoi_name,koi_disposition,koi_period,ra,dec+from+cumulative", log)))
        k2 = pd.read_csv(io.StringIO(_fetch(ARCHIVE_TAP + "select+pl_name,disposition,pl_orbper,ra,dec+from+k2pandc+where+default_flag=1", log)))
        return pd.concat([
            pd.DataFrame({"name": k["kepoi_name"], "disposition": k["koi_disposition"], "period": k["koi_period"],
                          "ra": k["ra"], "dec": k["dec"], "catalog": "Kepler KOI"}),
            pd.DataFrame({"name": k2["pl_name"], "disposition": k2["disposition"], "period": k2["pl_orbper"],
                          "ra": k2["ra"], "dec": k2["dec"], "catalog": "K2 candidates"})], ignore_index=True)
    return _cached("kepler_k2", build, refresh, log)


def gaia_transit_catalog(refresh=False, log=print):
    """Gaia DR3 planetary-transit candidates (vari_planetary_transit, 214 sources; the
    corrected table of 2023-02-07)."""
    def build(log):
        from astroquery.gaia import Gaia
        log("  downloading gaiadr3.vari_planetary_transit…")
        df = Gaia.launch_job("SELECT p.source_id, p.transit_period, p.transit_depth, g.ra, g.dec "
                             "FROM gaiadr3.vari_planetary_transit AS p JOIN gaiadr3.gaia_source AS g USING (source_id)").get_results().to_pandas()
        df.columns = [c.lower() for c in df.columns]
        return pd.DataFrame({"gaia_dr3": df["source_id"].astype("int64"), "period": df["transit_period"],
                             "depth": df["transit_depth"], "ra": df["ra"], "dec": df["dec"]})
    return _cached("gaia_transits", build, refresh, log)


def _gaia_by_ids(query, ids, log, chunk=200):
    """Run ``query`` (with an ``{ids}`` placeholder) for chunks of Gaia source ids. The ids
    go into the ADQL text, which keeps them exact (uploaded tables don't). The archive
    sometimes answers HTTP 500; a failing chunk is retried, then split."""
    from concurrent.futures import ThreadPoolExecutor

    from astroquery.gaia import Gaia
    ids = [int(i) for i in ids]

    def run(part, depth=0):
        q = query.format(ids=",".join(str(x) for x in part))
        for attempt in range(2):
            try:
                from .gaia import _run_sync
                return [_run_sync(q)]
            except Exception as e:
                err = e
            try:
                df = Gaia.launch_job_async(q, verbose=False).get_results().to_pandas()
                df.columns = [c.lower() for c in df.columns]
                return [df]
            except Exception as e:
                err = e
                time.sleep(3)
        if len(part) <= 10 or depth > 4:
            raise err
        log(f"  Gaia query of {len(part)} ids failed ({str(err).strip()[:40]}); splitting")
        mid = len(part) // 2
        return run(part[:mid], depth + 1) + run(part[mid:], depth + 1)
    with ThreadPoolExecutor(4) as ex:
        out = [df for dfs in ex.map(run, [ids[i:i + chunk] for i in range(0, len(ids), chunk)]) for df in dfs]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


GAIA_STAR_COLUMNS = ("ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, non_single_star, duplicated_source, "
                     "phot_variable_flag, radial_velocity, radial_velocity_error, rv_nb_transits, rv_chisq_pvalue, "
                     "rv_renormalised_gof, rv_amplitude_robust, rv_method_used, grvs_mag")


def gaia_star_info(sids, refresh=False, log=print):
    """Per-star Gaia DR3 information for our own stars (by source id, cached per star):
    binarity/variability indicators from gaia_source, non-single-star orbits, and the
    variability classifier. Returns one row per (star, item); ``item`` is 'source',
    'nss' or 'class'."""
    q_src = f"SELECT source_id, {GAIA_STAR_COLUMNS} FROM gaiadr3.gaia_source WHERE source_id IN ({{ids}})"
    q_nss = ("SELECT source_id, nss_solution_type, period, period_error, eccentricity, significance, goodness_of_fit "
             "FROM gaiadr3.nss_two_body_orbit WHERE source_id IN ({ids})")
    q_cls = ("SELECT source_id, classifier_name, best_class_name, best_class_score "
             "FROM gaiadr3.vari_classifier_result WHERE source_id IN ({ids})")

    def fetch(ix):
        ids = np.asarray(sids, dtype=np.int64)[ix]
        log(f"  Gaia DR3 per-star info for {len(ids)} stars…")
        parts = []
        for item, q in (("source", q_src), ("nss", q_nss), ("class", q_cls)):
            df = _gaia_by_ids(q, ids, log)
            if len(df):
                df["item"] = item
                parts.append(df)
        df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["source_id", "item"])
        df["sid"] = df["source_id"].astype("int64")
        return df.drop(columns="source_id")
    return cached_neighbours("gaia_star", sids, np.zeros(len(sids)), np.zeros(len(sids)), 0, fetch, refresh, log)


def gaia_flame(sids, refresh=False, log=print):
    """Gaia DR3 astrophysical parameters per star (cached): FLAME radius and mass (from
    Gaia luminosity and temperature, better than TIC values for metal-poor stars, which the
    TIC treats as roughly solar), GSP-Phot temperature, gravity and metallicity."""
    q = ("SELECT source_id, radius_flame, mass_flame, lum_flame, age_flame, teff_gspphot, logg_gspphot, mh_gspphot "
         "FROM gaiadr3.astrophysical_parameters WHERE source_id IN ({ids})")

    def fetch(ix):
        ids = np.asarray(sids, dtype=np.int64)[ix]
        log(f"  Gaia DR3 FLAME parameters for {len(ids)} stars…")
        df = _gaia_by_ids(q, ids, log)
        if not len(df):
            return pd.DataFrame(columns=["sid"])
        df["sid"] = df["source_id"].astype("int64")
        return df.drop(columns="source_id")
    return cached_neighbours("gaia_flame", sids, np.zeros(len(sids)), np.zeros(len(sids)), 0, fetch, refresh, log)


def simbad_info(sids, refresh=False, log=print):
    """SIMBAD for our own stars (by Gaia DR3 identifier): the object type, and any planets
    or planet candidates SIMBAD lists as its children (from the literature)."""
    def fetch(ix):
        ids = np.asarray(sids, dtype=np.int64)[ix]
        log(f"  SIMBAD for {len(ids)} stars…")
        out = []
        for i in range(0, len(ids), 300):
            names = ",".join(f"'Gaia DR3 {int(x)}'" for x in ids[i:i + 300])
            q1 = f"""SELECT i.id AS gaia, b.main_id, b.otype
                     FROM ident AS i JOIN basic AS b ON b.oid = i.oidref WHERE i.id IN ({names})"""
            q2 = f"""SELECT i.id AS gaia, c.main_id, c.otype
                     FROM ident AS i JOIN h_link AS h ON h.parent = i.oidref JOIN basic AS c ON c.oid = h.child
                     WHERE i.id IN ({names}) AND c.otype IN ('Pl', 'Pl?')"""
            for item, q in (("self", q1), ("child", q2)):
                df = simbad_search(q, log=log)
                df["item"] = item
                out.append(df)
        df = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["gaia", "main_id", "otype", "item"])
        df = df.drop_duplicates(["gaia", "main_id", "item"])
        df["sid"] = df["gaia"].astype(str).str.extract(r"(\d+)")[0].map(int).astype("int64")
        return df.drop(columns=["gaia"])
    # in chunks, so a failure part-way keeps what was already fetched
    sids = np.asarray(sids, dtype=np.int64)
    parts = [cached_neighbours("simbad", sids[i:i + 600], np.zeros(len(sids[i:i + 600])), np.zeros(len(sids[i:i + 600])),
                               0, lambda ix, off=i: fetch(ix + off), refresh and i == 0, log)
             for i in range(0, len(sids), 600)]
    parts = [p for p in parts if len(p)]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["main_id", "otype", "item", "sid"])


def gaia_eb_neighbours(stars, radius_arcsec, log=print):
    """Gaia DR3 eclipsing binaries within the radius of each star.

    ``stars``: DataFrame with source_id, ra, dec (Gaia epoch 2016.0, like the EB table).
    Uses VizieR's copy of gaiadr3.vari_eclipsing_binary (I/358/veb), one multi-cone request
    per 500 stars. (It used to be a Gaia archive upload cross-match; the archive's async job
    service, which uploads need, failed for hours on 2026-10-18.)
    """
    sids = np.asarray(stars["source_id"], dtype=np.int64)
    log(f"  Gaia DR3 eclipsing binaries around {len(sids)} stars (VizieR I/358/veb)…")
    v = vizier_neighbours(np.asarray(stars["ra"], float), np.asarray(stars["dec"], float), radius_arcsec, "I/358/veb",
                          {"eb_source_id": "Source", "frequency": "Freq", "global_ranking": "Rank", "ra": "RA_ICRS",
                           "dec": "DE_ICRS"}, log)
    if not len(v):
        return pd.DataFrame(columns=["sid", "eb_source_id", "frequency", "global_ranking", "ra", "dec", "period"])
    v["sid"] = sids[v["_q"].astype(int).values]
    v["eb_source_id"] = v["eb_source_id"].astype("int64")
    v["period"] = 1.0 / v["frequency"].astype(float)
    return v.drop(columns="_q")


def gaia_neighbours(sids, ra, dec, radius_arcsec, refresh=False, log=print):
    """All Gaia DR3 sources within the radius of each star (for blend and pixel tests),
    cached per star. Rows: sid (our star), source_id, ra, dec (epoch 2016.0), pmra, pmdec,
    g, sep. Uses VizieR's copy of gaia_source (I/355/gaiadr3), which takes many cones in one
    request and has proven more reliable than the Gaia archive's upload jobs."""
    sids = np.asarray(sids, dtype=np.int64)
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    cols = {"source_id": "Source", "ra": "RA_ICRS", "dec": "DE_ICRS", "pmra": "pmRA", "pmdec": "pmDE", "g": "Gmag"}

    def fetch(ix):
        v = vizier_neighbours(ra[ix], dec[ix], radius_arcsec, "I/355/gaiadr3", cols, log)
        q = v["_q"].astype(int).values
        v["sid"] = sids[ix][q]
        v["sep"] = sep_arcsec(ra[ix][q], dec[ix][q], v["ra"].values.astype(float), v["dec"].values.astype(float))
        v["source_id"] = v["source_id"].astype("int64")
        v = v[v["source_id"] != v["sid"]]
        return v.drop(columns="_q")
    return cached_neighbours("gaia_all", sids, ra, dec, radius_arcsec, fetch, refresh, log)


# VizieR cone-search catalogues: (catalogue, {our column: VizieR column}).
CONE_CATALOGS = {
    "vsx": (VSX_CAT, {"name": "Name", "ra": "RAJ2000", "dec": "DEJ2000", "type": "Type", "period": "Period"}),
    "asassn": (ASASSN_CAT, {"name": "ID", "ra": "RAJ2000", "dec": "DEJ2000", "type": "Type", "period": "Per"}),
    "ztf": (ZTF_CAT, {"name": "ID", "ra": "RAJ2000", "dec": "DEJ2000", "type": "Type", "period": "Per"}),
}


def vizier_neighbours(ra2000, dec2000, radius_arcsec, catalog=VSX_CAT, columns=None, log=print):
    """Entries of a VizieR catalogue within the radius of each position (J2000). Returns
    one row per (input index, entry), with ``_q`` the 0-based input index and columns
    renamed to ours (``columns``: {ours: VizieR's})."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from ..vizier import vizier
    columns = columns or CONE_CATALOGS["vsx"][1]
    v = vizier(row_limit=-1, columns=list(columns.values()))
    out = []
    log(f"  {catalog} around {len(ra2000)} stars…")
    for i in range(0, len(ra2000), 500):
        c = SkyCoord(ra2000[i:i + 500] * u.deg, dec2000[i:i + 500] * u.deg)
        res = v.query_region(c, radius=radius_arcsec * u.arcsec, catalog=catalog)
        if len(res):
            df = res[0].to_pandas()
            df["_q"] = df["_q"].astype(int) - 1 + i      # VizieR numbers the targets from 1
            out.append(df)
    df = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["_q", *columns.values()])
    df = df.rename(columns={v: k for k, v in columns.items()})
    for k in columns:
        if k not in df:
            df[k] = None
    return df[["_q", *columns]]


def vsx_neighbours(ra2000, dec2000, radius_arcsec, log=print):
    return vizier_neighbours(ra2000, dec2000, radius_arcsec, VSX_CAT, CONE_CATALOGS["vsx"][1], log)


def cached_neighbours(name, sids, ra, dec, radius_arcsec, fetch, refresh=False, log=print):
    """Per-star cache for cone-search catalogues (Gaia EBs, VSX): only stars not queried
    before (at this radius) hit the remote service. ``fetch(idx)`` gets positions of the
    stars to query and returns rows with a ``sid`` column."""
    path = CAT_DIR / f"near_{name}_r{int(radius_arcsec)}.parquet"
    done_path = CAT_DIR / f"near_{name}_r{int(radius_arcsec)}.queried.parquet"
    sids = np.asarray(sids, dtype=np.int64)
    if path.exists() and done_path.exists() and not refresh:
        have = pd.read_parquet(path)
        queried = set(pd.read_parquet(done_path)["sid"].astype("int64"))
    else:
        have, queried = pd.DataFrame(), set()
    todo = np.array([i for i, s in enumerate(sids) if int(s) not in queried], dtype=int)
    if len(todo):
        log(f"  {name}: querying {len(todo)} stars ({len(sids) - len(todo)} cached)")
        new = fetch(todo)
        have = pd.concat([have, new], ignore_index=True) if len(new) else have
        queried |= {int(s) for s in sids[todo]}
        CAT_DIR.mkdir(parents=True, exist_ok=True)
        have.to_parquet(path)
        pd.DataFrame({"sid": np.array(sorted(queried), dtype=np.int64)}).to_parquet(done_path)
    else:
        log(f"  {name}: all {len(sids)} stars cached")
    if not len(have):
        return have
    return have[have["sid"].astype("int64").isin(set(int(s) for s in sids))]


# ---------------------------------------------------------------- matching helpers

def period_ratio(p, pk, tol):
    """'n:m' if p/pk is within ``tol`` (fractional) of n/m for a simple ratio, else None."""
    if not (np.isfinite(p) and np.isfinite(pk)) or p <= 0 or pk <= 0:
        return None
    r = p / pk
    for n, m in RATIOS:
        if abs(r / (n / m) - 1) < tol:
            return f"{n}:{m}"
    return None


def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600


def to_j2000(ra, dec, pmra, pmdec):
    """Move Gaia DR3 (epoch 2016.0) positions back to 2000.0. Halo stars move fast (up to
    ~1"/yr here), so without this a 5" same-star match against J2000 catalogues fails."""
    dt = -16.0
    pmra = np.nan_to_num(np.asarray(pmra, float))
    pmdec = np.nan_to_num(np.asarray(pmdec, float))
    dec2 = dec + pmdec * dt / 3.6e6
    ra2 = ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec))
    return ra2, dec2


def _neighbours_by_position(cat, ra, dec, radius_arcsec):
    """Index pairs (i_star, i_cat, sep) for catalogue rows within the radius."""
    from scipy.spatial import cKDTree

    def xyz(r, d):
        r, d = np.radians(r), np.radians(d)
        return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
    ok = np.isfinite(cat["ra"].values) & np.isfinite(cat["dec"].values)
    idx = np.flatnonzero(ok)
    tree = cKDTree(xyz(cat["ra"].values[ok], cat["dec"].values[ok]))
    chord = 2 * np.sin(np.radians(radius_arcsec / 3600) / 2)
    pairs = []
    for i, nb in enumerate(tree.query_ball_point(xyz(ra, dec), chord)):
        for j in nb:
            k = idx[j]
            pairs.append((i, k, float(sep_arcsec(ra[i], dec[i], cat["ra"].values[k], cat["dec"].values[k]))))
    return pairs


def systematic_periods(periods, cfg=KnownConfig()):
    """Period ranges where the job's detections pile up far beyond a smooth distribution.

    Real planets don't share periods; instrumental signals do (TESS's 13.7-day orbit,
    momentum dumps, sector length). Histogram log10(P) of every searched star's best
    peak, compare each bin with the running median of its neighbours, and return the
    bins exceeding it by ``systematic_sigma`` Poisson sigmas, grown over adjacent bins
    above ``systematic_grow_sigma`` (merged into ranges).
    """
    p = np.asarray(periods, float)
    p = p[np.isfinite(p) & (p > 0)]
    if len(p) < 200:
        return []
    lp = np.log10(p)
    # Bins end exactly at the data range: a half-empty last bin would make its neighbour
    # look like a pile-up.
    nb = max(10, int(round((lp.max() - lp.min()) / cfg.systematic_bin)))
    h, edges = np.histogram(lp, bins=np.linspace(lp.min(), lp.max(), nb + 1))
    w = 10                      # baseline window: +-10 bins = +-0.2 dex
    hf = h.astype(float)
    bad = np.zeros(len(h), bool)
    for _ in range(5):
        # Baseline = running median of the neighbouring bins, leaving out bins already
        # flagged, so a broad pile-up does not inflate its own baseline.
        masked = np.where(bad, np.nan, hf)
        pad = np.pad(masked, w, mode="edge")
        smooth = np.array([np.nanmedian(np.r_[pad[i:i + w], pad[i + w + 1:i + 2 * w + 1]])
                           if np.isfinite(np.r_[pad[i:i + w], pad[i + w + 1:i + 2 * w + 1]]).any() else hf[i]
                           for i in range(len(h))])
        excess = (hf - smooth) / np.sqrt(np.maximum(smooth, 1))
        # Hysteresis: seed at systematic_sigma, then grow over neighbouring bins still
        # above systematic_grow_sigma, so the shoulders of a broad pile-up are included.
        new = excess > cfg.systematic_sigma
        grow = excess > cfg.systematic_grow_sigma
        while True:
            nxt = new | (np.r_[False, new[:-1]] & grow) | (np.r_[new[1:], False] & grow)
            if (nxt == new).all():
                break
            new = nxt
        if (new == bad).all():
            break
        bad = new
    ranges, i = [], 0
    while i < len(h):
        if bad[i]:
            j = i
            while j + 1 < len(h) and bad[j + 1]:
                j += 1
            ranges.append((float(10 ** edges[i]), float(10 ** edges[j + 1]), float(excess[i:j + 1].max()),
                           int(h[i:j + 1].sum())))
            i = j + 1
        else:
            i += 1
    return ranges


# ---------------------------------------------------------------- the check

def catalog_list():
    """Every catalogue the check uses: (name, kind, how it is matched)."""
    return [
        ("TOI (ExoFOP)", "planet candidates / dispositions", "TIC id; position"),
        ("CTOI (ExoFOP)", "community planet candidates", "TIC id; position"),
        ("NASA Exoplanet Archive pscomppars", "confirmed planets", "TIC or Gaia DR3 id"),
        ("Kepler KOI, K2 candidates (Archive)", "planet candidates / dispositions", "position"),
        ("DIAmante, Olmschenk+2021, PHT Triple-9, DTARPS-S, Bashi+2026", "published TESS candidates", "TIC id; position"),
        ("Gaia DR3 vari_planetary_transit", "Gaia transit candidates", "Gaia id; position"),
        ("SIMBAD", "object type; literature planets attached to the star", "Gaia DR3 identifier"),
        ("TESS EB (Prša+2022)", "eclipsing binaries, 2-min targets", "TIC id; position"),
        ("TESS 10k EB (Kostov+2025)", "eclipsing binaries, full-frame images", "TIC id; position"),
        ("Gaia DR3 vari_eclipsing_binary", "eclipsing binaries", "Gaia id; cone"),
        ("Gaia DR3 nss_two_body_orbit", "binary orbits", "Gaia id"),
        ("Gaia DR3 vari_classifier_result", "variability class", "Gaia id"),
        ("AAVSO VSX, ASAS-SN, ZTF periodic variables", "variable stars", "cone"),
        ("TESS short-period variables (Olmschenk+2024)", "variable stars", "TIC id; position"),
    ]


# Matching kinds, used by _status: planet (confirmed), toi, pc (candidate elsewhere), fp,
# eb, binary, variable.
def _pc_kind(disp):
    d = (disp or "").upper()
    if d in ("FP", "FA", "FALSE POSITIVE", "REFUTED", "PFP"):
        return "fp"
    if d in ("CP", "KP", "CONFIRMED"):
        return "planet"
    return "pc"


SIMBAD_EB = ("EB*", "EB")
SIMBAD_BINARY = ("SB*", "SB", "**", "El*", "El", "WD*?")
SIMBAD_VARIABLE = ("V*", "Ro*", "RotV*", "BY*", "BYDra", "RS*", "RSCVn", "dS*", "gD*", "Pu*", "RR*", "Er*", "Fl*", "LP*", "Mi*")


def check(results, stars, all_periods=None, cfg=KnownConfig(), refresh=False, log=print):
    """Annotate results.

    results: DataFrame with object_id (TIC), source_id (Gaia DR3), period.
    stars:   DataFrame with source_id, ra, dec, pmra, pmdec (Gaia DR3).
    all_periods: best-peak periods of *every* searched star in the job (for pile-ups).
    Returns a DataFrame: object_id, status, matches (list of dicts), and the period ranges used.
    """
    log("known-object check: loading catalogues…")
    toi = toi_catalog(refresh, log)
    pl = planet_catalog(refresh, log)
    ebs = tess_eb_catalog(refresh, log)
    ctoi = ctoi_catalog(refresh, log)
    t10k = tess10k_catalog(refresh, log)
    lit = literature_candidates(refresh, log)
    tvar = tess_variables_catalog(refresh, log)
    kk2 = kepler_k2_catalog(refresh, log)
    gtr = gaia_transit_catalog(refresh, log)

    r = results.merge(stars[["source_id", "ra", "dec", "pmra", "pmdec"]], on="source_id", how="left").reset_index(drop=True)
    has_pos = r["ra"].notna().values
    ra16, dec16 = r["ra"].values, r["dec"].values
    ra00, dec00 = to_j2000(ra16, dec16, r["pmra"].values, r["pmdec"].values)
    P = r["period"].values.astype(float)
    tic = r["object_id"].astype("int64").values
    sid = r["source_id"].astype("Int64")
    pos = np.flatnonzero(has_pos)

    matches = [[] for _ in range(len(r))]

    def add(i, **m):
        matches[i].append({k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in m.items()})

    def per(x):
        try:
            x = float(x)
        except (TypeError, ValueError):
            return np.nan
        return x if np.isfinite(x) else np.nan

    # Catalogues with TIC ids (downloaded whole): same star by TIC, neighbours by position
    # (only when the period matches). Each: (label, table, kind of row, name of row).
    tic_cats = [
        ("TOI", toi, lambda row: "toi" if _pc_kind(row["disposition"]) == "pc" else _pc_kind(row["disposition"]),
         lambda row: f"TOI-{row['toi']}"),
        ("CTOI", ctoi, lambda row: _pc_kind(row["disposition"]), lambda row: row["name"] + (f" (TOI-{row['toi']})" if row["toi"] else "")),
        ("TESS EB (Prša+2022)", ebs, lambda row: "eb", lambda row: f"TIC {row['tic']}"),
        ("TESS 10k EB (Kostov+2025)", t10k, lambda row: "eb", lambda row: f"TIC {row['tic']}"),
        ("TESS short-period variables (Olmschenk+2024)", tvar, lambda row: "variable", lambda row: f"TIC {row['tic']}"),
    ]
    for label in lit["catalog"].unique():
        tic_cats.append((label, lit[lit["catalog"] == label].reset_index(drop=True), lambda row: _pc_kind(row["disposition"]),
                         lambda row: f"TIC {row['tic']}"))
    for label, cat, kind_of, name_of in tic_cats:
        recs = cat.to_dict("records")
        by_tic = cat.groupby("tic").indices
        for i, t in enumerate(tic):
            for k in by_tic.get(t, []):
                row = recs[k]
                disp = row.get("disposition", "")
                if label == "TESS EB (Prša+2022)":
                    disp = f"EB morph {row['morph']:.2f}"
                add(i, catalog=label, kind=kind_of(row), relation="same", name=name_of(row), disposition=str(disp),
                    period=per(row["period"]), ratio=period_ratio(P[i], per(row["period"]), cfg.period_tol), sep_arcsec=0.0,
                    ra=per(row["ra"]), dec=per(row["dec"]))
        if len(pos):
            for ii, k, sep in _neighbours_by_position(cat, ra00[pos], dec00[pos], cfg.radius_arcsec):
                i = pos[ii]
                row = recs[k]
                if int(row["tic"]) == tic[i]:
                    continue              # same star, handled above
                ratio = period_ratio(P[i], per(row["period"]), cfg.period_tol)
                if ratio:
                    add(i, catalog=label, kind=kind_of(row), relation="neighbour", name=name_of(row),
                        disposition=str(row.get("disposition", "EB")), period=per(row["period"]), ratio=ratio,
                        sep_arcsec=sep, ra=per(row["ra"]), dec=per(row["dec"]))

    # Confirmed planets: same star by TIC or Gaia DR3 id.
    pl_tic = pl.dropna(subset=["tic"]).groupby("tic")
    pl_gaia = pl.dropna(subset=["gaia_dr3"]).groupby("gaia_dr3")
    for i in range(len(r)):
        rows = []
        if tic[i] in pl_tic.groups:
            rows.append(pl_tic.get_group(tic[i]))
        if pd.notna(sid[i]) and int(sid[i]) in pl_gaia.groups:
            rows.append(pl_gaia.get_group(int(sid[i])))
        if rows:
            for row in pd.concat(rows).drop_duplicates("name").to_dict("records"):
                add(i, catalog="NASA Exoplanet Archive", kind="planet", relation="same", name=row["name"],
                    disposition="confirmed", period=per(row["period"]),
                    ratio=period_ratio(P[i], per(row["period"]), cfg.period_tol), sep_arcsec=0.0,
                    ra=per(row["ra"]), dec=per(row["dec"]))

    # Position-only catalogues (Kepler/K2): same star within same_star_arcsec, else
    # neighbour with a matching period.
    if len(pos):
        recs = kk2.to_dict("records")
        for ii, k, sep in _neighbours_by_position(kk2, ra00[pos], dec00[pos], cfg.radius_arcsec):
            i = pos[ii]
            row = recs[k]
            same = sep < cfg.same_star_arcsec
            ratio = period_ratio(P[i], per(row["period"]), cfg.period_tol)
            if same or ratio:
                add(i, catalog=row["catalog"], kind=_pc_kind(row["disposition"]), relation="same" if same else "neighbour",
                    name=str(row["name"]), disposition=str(row["disposition"]), period=per(row["period"]), ratio=ratio,
                    sep_arcsec=sep, ra=per(row["ra"]), dec=per(row["dec"]))

    # Gaia transit candidates: same star by id, neighbours by position (both epoch 2016).
    recs = gtr.to_dict("records")
    by_gaia = gtr.groupby("gaia_dr3").indices
    for i in range(len(r)):
        if pd.notna(sid[i]):
            for k in by_gaia.get(int(sid[i]), []):
                row = recs[k]
                add(i, catalog="Gaia DR3 transit candidate", kind="pc", relation="same", name=f"Gaia DR3 {row['gaia_dr3']}",
                    disposition="Gaia transit candidate", period=per(row["period"]),
                    ratio=period_ratio(P[i], per(row["period"]), cfg.period_tol), sep_arcsec=0.0, ra=row["ra"], dec=row["dec"])
    if len(pos) and len(gtr):
        for ii, k, sep in _neighbours_by_position(gtr, ra16[pos], dec16[pos], cfg.radius_arcsec):
            i = pos[ii]
            row = recs[k]
            ratio = period_ratio(P[i], per(row["period"]), cfg.period_tol)
            if int(row["gaia_dr3"]) != int(sid[i]) and ratio:
                add(i, catalog="Gaia DR3 transit candidate", kind="pc", relation="neighbour", name=f"Gaia DR3 {row['gaia_dr3']}",
                    disposition="Gaia transit candidate", period=per(row["period"]), ratio=ratio, sep_arcsec=sep,
                    ra=row["ra"], dec=row["dec"])

    if len(pos):
        psid = sid[pos].astype("int64").values
        row_of = {int(s): i for i, s in zip(pos, sid[pos])}

        # Gaia DR3 eclipsing binaries: same star by id, neighbours by position (epoch 2016).
        g = cached_neighbours(
            "gaia_eb", psid, ra16[pos], dec16[pos], cfg.radius_arcsec, refresh=refresh, log=log,
            fetch=lambda ix: gaia_eb_neighbours(pd.DataFrame({"source_id": psid[ix], "ra": ra16[pos][ix],
                                                              "dec": dec16[pos][ix]}), cfg.radius_arcsec, log))
        for row in g.to_dict("records"):
            i = row_of[int(row["sid"])]
            same = int(row["eb_source_id"]) == int(row["sid"])
            ratio = period_ratio(P[i], row["period"], cfg.period_tol)
            if same or ratio:
                add(i, catalog="Gaia DR3 EB", kind="eb", relation="same" if same else "neighbour",
                    name=f"Gaia DR3 {int(row['eb_source_id'])}", disposition=f"EB rank {row['global_ranking']:.2f}",
                    period=float(row["period"]), ratio=ratio,
                    sep_arcsec=0.0 if same else float(sep_arcsec(ra16[i], dec16[i], row["ra"], row["dec"])),
                    ra=float(row["ra"]), dec=float(row["dec"]))

        # Variable-star cone searches (J2000): same star within same_star_arcsec, else neighbour.
        for cname, (vcat, cols) in CONE_CATALOGS.items():
            def fetch(ix, vcat=vcat, cols=cols):
                v = vizier_neighbours(ra00[pos][ix], dec00[pos][ix], cfg.radius_arcsec, vcat, cols, log)
                v["sid"] = psid[ix][v["_q"].astype(int).values] if len(v) else pd.Series(dtype="int64")
                return v.drop(columns="_q")
            label = {"vsx": "VSX", "asassn": "ASAS-SN", "ztf": "ZTF (Chen+2020)"}[cname]
            v = cached_neighbours(cname, psid, ra00[pos], dec00[pos], cfg.radius_arcsec, fetch, refresh, log)
            for row in v.to_dict("records"):
                i = row_of[int(row["sid"])]
                sep = float(sep_arcsec(ra00[i], dec00[i], row["ra"], row["dec"]))
                same = sep < cfg.same_star_arcsec
                p_k = per(row["period"])
                ratio = period_ratio(P[i], p_k, cfg.period_tol)
                if same or ratio:
                    vt = str(row["type"])
                    kind = "pc" if _variable_type(vt).startswith("EP") else "eb" if _is_eclipsing_type(vt) else "variable"
                    add(i, catalog=label, kind=kind,
                        relation="same" if same else "neighbour", name=str(row["name"]),
                        disposition=vt, period=p_k, ratio=ratio, sep_arcsec=sep, ra=float(row["ra"]), dec=float(row["dec"]))

        # Gaia DR3 for the star itself: orbits and variability class.
        info = gaia_star_info(psid, refresh, log)
        for row in info[info["item"] == "nss"].to_dict("records"):
            i = row_of[int(row["sid"])]
            st = str(row["nss_solution_type"])
            p_k = per(row.get("period"))
            ratio = period_ratio(P[i], p_k, cfg.period_tol)
            kind = "eb" if (st.startswith("Eclipsing") or ratio) else "binary"
            add(i, catalog="Gaia DR3 NSS orbit", kind=kind, relation="same", name=f"Gaia DR3 {int(row['sid'])}",
                disposition=st, period=p_k, ratio=ratio, sep_arcsec=0.0, ra=ra16[i], dec=dec16[i])
        for row in info[info["item"] == "class"].to_dict("records"):
            i = row_of[int(row["sid"])]
            c = str(row["best_class_name"])
            add(i, catalog="Gaia DR3 variability class", kind="eb" if c == "ECL" else "variable", relation="same",
                name=f"Gaia DR3 {int(row['sid'])}", disposition=f"{c} (score {per(row['best_class_score']):.2f})",
                period=np.nan, ratio=None, sep_arcsec=0.0, ra=ra16[i], dec=dec16[i])

        # SIMBAD: object type of the star, and literature planets attached to it.
        sb = simbad_info(psid, refresh, log)
        for row in sb.to_dict("records"):
            i = row_of[int(row["sid"])]
            ot = str(row["otype"]).strip()
            if row["item"] == "child":
                add(i, catalog="SIMBAD", kind="pc" if ot.endswith("?") else "planet_lit", relation="same",
                    name=str(row["main_id"]), disposition=f"SIMBAD {ot}", period=np.nan, ratio=None, sep_arcsec=0.0,
                    ra=ra16[i], dec=dec16[i])
                continue
            kind = "eb" if ot in SIMBAD_EB else "binary" if ot in SIMBAD_BINARY else "variable" if ot in SIMBAD_VARIABLE else None
            if kind:
                add(i, catalog="SIMBAD", kind=kind, relation="same", name=str(row["main_id"]), disposition=f"SIMBAD {ot}",
                    period=np.nan, ratio=None, sep_arcsec=0.0, ra=ra16[i], dec=dec16[i])

    ranges = systematic_periods(all_periods if all_periods is not None else P, cfg)
    status = [_status(P[i], matches[i], ranges) for i in range(len(r))]
    out = pd.DataFrame({"object_id": tic, "source_id": sid, "status": status, "matches": matches})
    out.attrs["systematic_ranges"] = ranges
    out.attrs["config"] = asdict(cfg)
    return out


def _variable_type(t):
    return (t or "").split("|")[0].split("+")[0].split("/")[0].strip(":").upper()


def _is_eclipsing_type(t):
    t = _variable_type(t)
    return t.startswith(VSX_ECLIPSING) and not t.startswith("EP")    # VSX "EP": exoplanet transit


def _status(p, ms, ranges):
    same = [m for m in ms if m["relation"] == "same"]
    at_p = [m for m in same if m.get("ratio")]
    kinds_at_p = {m.get("kind") for m in at_p}
    kinds_same = {m.get("kind") for m in same}
    if "planet" in kinds_at_p:
        return "known_planet"
    if "fp" in kinds_at_p:
        return "known_fp"
    if "toi" in kinds_at_p:
        return "toi"
    if "pc" in kinds_at_p:
        return "known_pc"
    if "eb" in kinds_same:
        return "known_eb"
    if any(m["relation"] == "neighbour" and m.get("ratio") for m in ms):
        return "contaminated"
    if kinds_same & {"planet", "toi", "pc", "planet_lit"}:
        return "known_host"
    if "binary" in kinds_same:
        return "known_binary"
    if "variable" in kinds_same:
        return "known_variable"
    if any(lo <= p < hi for lo, hi, *_ in ranges):
        return "systematic"
    return "new"
