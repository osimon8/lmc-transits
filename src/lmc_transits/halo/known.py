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

Catalogues (downloaded once, cached under DATA_DIR/catalogs/, ``refresh=True`` re-downloads):

- ExoFOP TOI list (TIC id, period, TFOPWG disposition, J2000 position)
- NASA Exoplanet Archive ``pscomppars`` (confirmed planets; TIC and Gaia DR3 ids)
- TESS Eclipsing Binaries, Prša et al. 2022 (VizieR J/ApJS/258/16; TIC id, period)
- Gaia DR3 ``vari_eclipsing_binary`` (2.2M sources; queried around our stars only)
- AAVSO VSX (VizieR B/vsx/vsx; queried around our stars only)

Each result gets a ``status`` (first matching rule wins):

    known_planet     same star, confirmed planet (archive, or TOI dispositioned CP/KP) at our period
    known_fp         same star, TOI dispositioned FP/FA (false positive / false alarm) at our period
    toi              same star, TOI still under study (PC/APC/…) at our period
    known_eb         same star in an eclipsing-binary catalogue (any period: an EB host
                     makes a planet interpretation unlikely either way)
    contaminated     a neighbour within the radius has a matching period
    known_host       same star hosts a known planet or TOI, but at a different period:
                     possibly an additional planet, worth a close look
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
TESS_EB_CAT = "J/ApJS/258/16/tess-ebs"
VSX_CAT = "B/vsx/vsx"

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
        from astroquery.vizier import Vizier
        log(f"  downloading VizieR {TESS_EB_CAT}…")
        t = Vizier(row_limit=-1, columns=["TIC", "RAJ2000", "DEJ2000", "Per", "BJD0", "Morph"]).get_catalogs(TESS_EB_CAT)[0]
        df = t.to_pandas()
        return pd.DataFrame({"tic": df["TIC"].astype("int64"), "ra": df["RAJ2000"], "dec": df["DEJ2000"],
                             "period": df["Per"], "epoch_bjd": df["BJD0"], "morph": df["Morph"]})
    return _cached("tess_ebs", build, refresh, log)


def gaia_eb_neighbours(stars, radius_arcsec, log=print):
    """Gaia DR3 eclipsing binaries within the radius of each star (one archive job).

    ``stars``: DataFrame with source_id, ra, dec (Gaia epoch 2016.0, like the EB table).
    """
    from astropy.table import Table
    from astroquery.gaia import Gaia
    # Join back on a small row index: the archive does not keep 64-bit integers in uploaded
    # tables exact (they come back rounded, like a float64), so source ids can't be the key.
    sids = np.asarray(stars["source_id"], dtype=np.int64)
    up = Table({"idx": np.arange(len(sids), dtype=np.int32),
                "ra": np.asarray(stars["ra"], float), "dec": np.asarray(stars["dec"], float)})
    q = f"""SELECT c.idx, e.source_id AS eb_source_id, g.ra, g.dec, e.frequency, e.global_ranking,
                   e.derived_primary_ecl_depth, g.phot_g_mean_mag
            FROM tap_upload.cands AS c
            JOIN gaiadr3.gaia_source AS g
              ON 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', c.ra, c.dec, {radius_arcsec / 3600.0}))
            JOIN gaiadr3.vari_eclipsing_binary AS e ON e.source_id = g.source_id"""
    log(f"  Gaia DR3 eclipsing binaries around {len(up)} stars…")
    import tempfile
    from concurrent.futures import ThreadPoolExecutor

    def run(lo, hi, tmp, depth=0):
        # The archive answers HTTP 500 when a cross-match job is too heavy; split and retry.
        path = f"{tmp}/cands{lo}_{hi}.xml"
        up[lo:hi].write(path, format="votable", overwrite=True)
        try:
            job = Gaia.launch_job_async(q, upload_resource=path, upload_table_name="cands", verbose=False)
            return [job.get_results().to_pandas()]
        except Exception as e:
            if hi - lo <= 10 or depth > 4:
                raise
            log(f"  Gaia cross-match of {hi - lo} stars failed ({str(e).strip()[:60]}); splitting")
            mid = (lo + hi) // 2
            return run(lo, mid, tmp, depth + 1) + run(mid, hi, tmp, depth + 1)
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as ex:
        chunks = [(i, min(i + 250, len(up))) for i in range(0, len(up), 250)]
        out = [df for part in ex.map(lambda c: run(*c, tmp), chunks) for df in part]
    df = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    df.columns = [c.lower() for c in df.columns]
    if len(df):
        df["sid"] = sids[df["idx"].astype(int).values]
        df["period"] = 1.0 / df["frequency"]
    return df


def vsx_neighbours(ra2000, dec2000, radius_arcsec, log=print):
    """VSX entries within the radius of each position (J2000). Returns one row per
    (input index, VSX entry), with ``_q`` the 0-based input index."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.vizier import Vizier
    v = Vizier(row_limit=-1, columns=["Name", "RAJ2000", "DEJ2000", "Type", "Period", "max", "min"])
    out = []
    log(f"  VSX around {len(ra2000)} stars…")
    for i in range(0, len(ra2000), 500):
        c = SkyCoord(ra2000[i:i + 500] * u.deg, dec2000[i:i + 500] * u.deg)
        res = v.query_region(c, radius=radius_arcsec * u.arcsec, catalog=VSX_CAT)
        if len(res):
            df = res[0].to_pandas()
            df["_q"] = df["_q"].astype(int) - 1 + i      # VizieR numbers the targets from 1
            out.append(df)
    df = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["_q", "Name", "RAJ2000", "DEJ2000", "Type", "Period"])
    return df.rename(columns={"RAJ2000": "ra", "DEJ2000": "dec", "Name": "name", "Type": "type", "Period": "period"})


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

    r = results.merge(stars[["source_id", "ra", "dec", "pmra", "pmdec"]], on="source_id", how="left").reset_index(drop=True)
    has_pos = r["ra"].notna().values
    ra16, dec16 = r["ra"].values, r["dec"].values
    ra00, dec00 = to_j2000(ra16, dec16, r["pmra"].values, r["pmdec"].values)
    P = r["period"].values.astype(float)
    tic = r["object_id"].astype("int64").values
    sid = r["source_id"].astype("Int64")

    matches = [[] for _ in range(len(r))]

    def add(i, **m):
        matches[i].append({k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in m.items()})

    # Same star, by id.
    toi_by_tic = toi.groupby("tic")
    for i, t in enumerate(tic):
        if t in toi_by_tic.groups:
            for row in toi_by_tic.get_group(t).to_dict("records"):
                add(i, catalog="TOI", relation="same", name=f"TOI-{row['toi']}", disposition=row["disposition"],
                    period=float(row["period"]), ratio=period_ratio(P[i], row["period"], cfg.period_tol), sep_arcsec=0.0,
                    ra=float(row["ra"]), dec=float(row["dec"]))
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
                add(i, catalog="NASA Exoplanet Archive", relation="same", name=row["name"],
                    disposition="confirmed", period=float(row["period"]),
                    ratio=period_ratio(P[i], row["period"], cfg.period_tol), sep_arcsec=0.0,
                    ra=float(row["ra"]), dec=float(row["dec"]))
    eb_by_tic = ebs.groupby("tic")
    for i, t in enumerate(tic):
        if t in eb_by_tic.groups:
            for row in eb_by_tic.get_group(t).to_dict("records"):
                add(i, catalog="TESS EB (Prša+2022)", relation="same", name=f"TIC {t}", disposition=f"EB morph {row['morph']:.2f}",
                    period=float(row["period"]), ratio=period_ratio(P[i], row["period"], cfg.period_tol), sep_arcsec=0.0,
                    ra=float(row["ra"]), dec=float(row["dec"]))

    # Neighbours in the downloaded catalogues (TOIs, TESS EBs), by position.
    pos = np.flatnonzero(has_pos)
    for cat, label, name_of in ((toi, "TOI", lambda row: f"TOI-{row['toi']}"), (ebs, "TESS EB (Prša+2022)", lambda row: f"TIC {row['tic']}")):
        recs = cat.to_dict("records")
        for ii, k, sep in _neighbours_by_position(cat, ra00[pos], dec00[pos], cfg.radius_arcsec):
            i = pos[ii]
            row = recs[k]
            if int(row["tic"]) == tic[i]:
                continue              # same star, handled above
            ratio = period_ratio(P[i], row["period"], cfg.period_tol)
            if ratio:
                add(i, catalog=label, relation="neighbour", name=name_of(row), disposition=row.get("disposition", "EB"),
                    period=float(row["period"]), ratio=ratio, sep_arcsec=sep, ra=float(row["ra"]), dec=float(row["dec"]))

    # Gaia DR3 eclipsing binaries: same star by id, neighbours by position (epoch 2016).
    if len(pos):
        psid = sid[pos].astype("int64").values
        g = cached_neighbours(
            "gaia_eb", psid, ra16[pos], dec16[pos], cfg.radius_arcsec, refresh=refresh, log=log,
            fetch=lambda ix: gaia_eb_neighbours(pd.DataFrame({"source_id": psid[ix], "ra": ra16[pos][ix],
                                                              "dec": dec16[pos][ix]}), cfg.radius_arcsec, log))
        row_of = {int(s): i for i, s in zip(pos, sid[pos])}
        for row in g.to_dict("records"):
            i = row_of[int(row["sid"])]
            same = int(row["eb_source_id"]) == int(row["sid"])
            ratio = period_ratio(P[i], row["period"], cfg.period_tol)
            if same or ratio:
                add(i, catalog="Gaia DR3 EB", relation="same" if same else "neighbour",
                    name=f"Gaia DR3 {int(row['eb_source_id'])}", disposition=f"EB rank {row['global_ranking']:.2f}",
                    period=float(row["period"]), ratio=ratio,
                    sep_arcsec=0.0 if same else float(sep_arcsec(ra16[i], dec16[i], row["ra"], row["dec"])),
                    ra=float(row["ra"]), dec=float(row["dec"]))

        # VSX: same star within same_star_arcsec of the J2000 position, else neighbour.
        def fetch_vsx(ix):
            v = vsx_neighbours(ra00[pos][ix], dec00[pos][ix], cfg.radius_arcsec, log)
            v["sid"] = psid[ix][v["_q"].astype(int).values] if len(v) else pd.Series(dtype="int64")
            return v.drop(columns="_q")
        v = cached_neighbours("vsx", psid, ra00[pos], dec00[pos], cfg.radius_arcsec, fetch_vsx, refresh, log)
        for row in v.to_dict("records"):
            i = row_of[int(row["sid"])]
            sep = float(sep_arcsec(ra00[i], dec00[i], row["ra"], row["dec"]))
            same = sep < cfg.same_star_arcsec
            per = float(row["period"]) if pd.notna(row["period"]) else np.nan
            ratio = period_ratio(P[i], per, cfg.period_tol)
            if same or ratio:
                add(i, catalog="VSX", relation="same" if same else "neighbour", name=str(row["name"]),
                    disposition=str(row["type"]), period=per, ratio=ratio, sep_arcsec=sep,
                    ra=float(row["ra"]), dec=float(row["dec"]))

    ranges = systematic_periods(all_periods if all_periods is not None else P, cfg)
    status = [_status(P[i], matches[i], ranges) for i in range(len(r))]
    out = pd.DataFrame({"object_id": tic, "source_id": sid, "status": status, "matches": matches})
    out.attrs["systematic_ranges"] = ranges
    out.attrs["config"] = asdict(cfg)
    return out


def _is_eb_type(m):
    if m["catalog"] in ("TESS EB (Prša+2022)", "Gaia DR3 EB"):
        return True
    if m["catalog"] == "VSX":
        t = (m.get("disposition") or "").split("|")[0].split("+")[0].split("/")[0].strip(":")
        return t.startswith(VSX_ECLIPSING)
    return False


def _status(p, ms, ranges):
    same = [m for m in ms if m["relation"] == "same"]
    at_p = [m for m in same if m.get("ratio")]
    planet_like = lambda m: m["catalog"] == "NASA Exoplanet Archive" or \
        (m["catalog"] == "TOI" and m.get("disposition") in ("CP", "KP"))
    if any(planet_like(m) for m in at_p):
        return "known_planet"
    if any(m["catalog"] == "TOI" and m.get("disposition") in ("FP", "FA") for m in at_p):
        return "known_fp"
    if any(m["catalog"] == "TOI" for m in at_p):
        return "toi"
    if any(_is_eb_type(m) for m in same):
        return "known_eb"
    if any(m["relation"] == "neighbour" and m.get("ratio") for m in ms):
        return "contaminated"
    if any(m["catalog"] in ("TOI", "NASA Exoplanet Archive") for m in same):
        return "known_host"
    if any(m["catalog"] == "VSX" for m in same):
        return "known_variable"
    if any(lo <= p < hi for lo, hi, *_ in ranges):
        return "systematic"
    return "new"
