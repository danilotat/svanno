"""Internal utility helpers — not part of the public API."""

from __future__ import annotations

import re

import numpy as np
import pandas as pd


def replace_na(series: pd.Series, replacement) -> pd.Series:
    """Fill NA/None values with *replacement*."""
    return series.fillna(replacement)


def replace_null(value, replacement):
    """Return *replacement* if *value* is None, else *value*."""
    return replacement if value is None else value


def pairwise_lc_prefix(s1: pd.Series, s2: pd.Series) -> pd.Series:
    """Vectorised longest common prefix length between two string Series."""
    if len(s1) == 0:
        return pd.Series([], dtype="int64")

    a = s1.to_numpy(dtype=str)
    b = s2.to_numpy(dtype=str)

    result = np.zeros(len(a), dtype=np.int64)
    for i in range(len(a)):
        x, y = a[i], b[i]
        n = min(len(x), len(y))
        j = 0
        while j < n and x[j] == y[j]:
            j += 1
        result[i] = j
    return pd.Series(result, index=s1.index)


def _distance(
    start1: pd.Series, end1: pd.Series, start2: pd.Series, end2: pd.Series
) -> pd.DataFrame:
    """Gap/overlap distance between two sets of 0-based half-open intervals.

    Returns DataFrame with columns:
      min: 0 if intervals overlap, else gap between them
      max: maximum possible distance (outer span minus inner overlap)
    """
    overlap_start = np.maximum(start1.to_numpy(), start2.to_numpy())
    overlap_end = np.minimum(end1.to_numpy(), end2.to_numpy())
    min_dist = np.maximum(0, overlap_start - overlap_end)

    span_start = np.minimum(start1.to_numpy(), start2.to_numpy())
    span_end = np.maximum(end1.to_numpy(), end2.to_numpy())
    max_dist = span_end - span_start

    return pd.DataFrame(
        {"min": min_dist, "max": max_dist},
        index=start1.index,
    )


_RC_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def reverse_complement(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def _parse_bnd_alt(alt: str) -> dict | None:
    """Parse a VCF BND ALT string.

    Returns dict with keys:
      pre_bases, post_bases, bracket, remote_chrom, remote_pos (1-based int)
    or None if not a valid BND ALT.
    """
    m = re.match(r"^([ACGTNacgtn]*)([\\[\\]])([^:]+):(\d+)([\\[\\]])([ACGTNacgtn]*)$", alt)
    if not m:
        return None
    pre, b1, rchrom, rpos, b2, post = m.groups()
    if b1 != b2:
        return None
    return {
        "pre_bases": pre,
        "post_bases": post,
        "bracket": b1,
        "remote_chrom": rchrom,
        "remote_pos": int(rpos),
    }


def _make_unique_names(ids: list[str | None], placeholder: str) -> list[str]:
    """Ensure all IDs are unique strings, filling None/duplicates with placeholders."""
    seen: dict[str, int] = {}
    result = []
    for i, vid in enumerate(ids):
        if not vid:
            vid = f"{placeholder}{i}"
        if vid in seen:
            seen[vid] += 1
            vid = f"{vid}_{seen[vid]}"
        else:
            seen[vid] = 0
        result.append(vid)
    return result
