"""Chunked reading of long-format light-curve parquet files."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq

LC_COLUMNS = ["object_id", "mjd", "band", "flux", "flux_err", "flag"]


class NotGrouped(Exception):
    pass


def _split(df):
    """Split a frame whose object_ids are contiguous into per-object frames."""
    ids = df["object_id"].to_numpy()
    if len(ids) == 0:
        return []
    cuts = np.flatnonzero(np.diff(ids) != 0) + 1
    starts = np.r_[0, cuts]
    ends = np.r_[cuts, len(ids)]
    return [df.iloc[s:e] for s, e in zip(starts, ends)]


def _iter_sorted(path, batch_rows):
    """Stream objects assuming rows are sorted by object_id (checked)."""
    pf = pq.ParquetFile(path)
    cols = [c for c in LC_COLUMNS if c in pf.schema_arrow.names]
    pending = None
    last_id = None
    for batch in pf.iter_batches(batch_size=batch_rows, columns=cols):
        df = batch.to_pandas()
        ids = df["object_id"].to_numpy()
        if len(ids) == 0:
            continue
        if np.any(np.diff(ids) < 0) or (last_id is not None and ids[0] < last_id):
            raise NotGrouped
        last_id = ids[-1]
        if pending is not None:
            df = pd.concat([pending, df], ignore_index=True)
        groups = _split(df)
        pending = groups.pop()  # the last object may continue in the next batch
        yield from groups
    if pending is not None and len(pending):
        yield pending


def _iter_filtered(path, objects_per_chunk):
    """Fallback for unsorted files: read object_id, then filter chunks of ids."""
    dset = ds.dataset(path, format="parquet")
    ids = np.unique(dset.to_table(columns=["object_id"])["object_id"].to_numpy())
    cols = [c for c in LC_COLUMNS if c in dset.schema.names]
    for i in range(0, len(ids), objects_per_chunk):
        chunk = ids[i:i + objects_per_chunk]
        tab = dset.to_table(columns=cols, filter=pc.field("object_id").isin(chunk))
        df = tab.to_pandas().sort_values(["object_id", "mjd"], kind="stable")
        yield from _split(df.reset_index(drop=True))


def is_sorted(path, batch_rows=2_000_000):
    """True if object_id is non-decreasing through the file (one pass over that column)."""
    last = None
    for batch in pq.ParquetFile(path).iter_batches(batch_size=batch_rows, columns=["object_id"]):
        ids = batch.column(0).to_numpy()
        if len(ids) == 0:
            continue
        if np.any(np.diff(ids) < 0) or (last is not None and ids[0] < last):
            return False
        last = ids[-1]
    return True


def iter_objects(path, limit=None, batch_rows=500_000, objects_per_chunk=5000):
    """Yield one DataFrame per object from ``lightcurves.parquet``.

    Uses a single streaming pass when the file is sorted by object_id (the
    expected layout, checked first with a cheap pass over that column);
    otherwise falls back to filtered reads of chunks of ids.
    """
    path = Path(path)
    gen = _iter_sorted(path, batch_rows) if is_sorted(path) else _iter_filtered(path, objects_per_chunk)
    for n, g in enumerate(gen, 1):
        yield g
        if limit is not None and n >= limit:
            return


def load_magnitudes(objects_path, prefer=("r", "i", "g", "z")):
    """object_id -> reference r-like magnitude from objects.parquet (or {})."""
    objects_path = Path(objects_path)
    if not objects_path.exists():
        return {}
    names = pq.ParquetFile(objects_path).schema_arrow.names
    cols = ["object_id"] + [f"mag_{b}" for b in prefer if f"mag_{b}" in names]
    if len(cols) == 1:
        return {}
    df = pd.read_parquet(objects_path, columns=cols)
    mag = pd.Series(np.nan, index=df.index)
    for c in cols[1:]:
        mag = mag.fillna(df[c])
    return dict(zip(df["object_id"].astype(np.int64), mag.to_numpy(float)))
