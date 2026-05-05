"""SV event type and length classification.

Mirrors R's simpleEventType() and simpleEventLength().
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.partner import has_partner, partner


def simple_event_length(bf: BreakpointFrame) -> pd.Series:
    """Integer Series (Int64) of event lengths in bp.

    Returns NA for interchromosomal events, inversions with same strand, or
    events without a partner. For deletions the value is negative, for
    insertions it incorporates ins_len.

    Mirrors R's simpleEventLength().
    """
    df = bf.df
    hp = has_partner(bf)

    pgr = partner(bf)
    pdf = pgr.df

    same_chrom = df["chrom"] == pdf["chrom"]

    # Raw positional distance (0-based half-open)
    raw_dist = (pdf["start"] - df["start"]).abs() - 1

    ins_len = df["ins_len"].fillna(0).astype(int)

    # For deletions: bp1+ on left, bp2- on right → raw_dist is the deletion size
    # Include insertions: add ins_len to raw distance
    length = raw_dist + ins_len

    # NA for: no partner, different chroms, same strand (inversion-like)
    same_strand = df["strand"] == pdf["strand"]
    na_mask = ~hp | ~same_chrom | same_strand

    result = pd.array(length.where(~na_mask, other=pd.NA), dtype="Int64")
    return pd.Series(result, index=df.index)


def simple_event_type(
    bf: BreakpointFrame,
    insertion_length_threshold: float = 0.5,
) -> pd.Series:
    """String Series of SV event types.

    Returns one of: BND, CTX, INV, INS, DEL, DUP.

    Classification logic (mirrors R's simpleEventType):
      - No valid partner → BND
      - Different chromosomes → CTX
      - Same strand (++  or --) → INV
      - ins_len >= |length| * threshold → INS
      - bp1 upstream of bp2 with (+/-) orientation → DEL
      - otherwise → DUP

    Mirrors R's simpleEventType().
    """
    df = bf.df
    hp = has_partner(bf)

    pgr = partner(bf)
    pdf = pgr.df

    same_chrom = df["chrom"] == pdf["chrom"]
    same_strand = df["strand"] == pdf["strand"]

    length = simple_event_length(bf).fillna(0).astype(float)
    ins_len = df["ins_len"].fillna(0).astype(float)

    ins_mask = ins_len >= length.abs() * insertion_length_threshold

    # Deletion-like orientation: + strand bp on left, - strand bp on right
    # i.e. bp1 start < bp2 start and bp1 strand is +, or bp1 start > bp2 start and bp1 strand is -
    left_of_partner = df["start"] < pdf["start"]
    del_orientation = np.logical_xor(
        left_of_partner.to_numpy(dtype=bool, na_value=False),
        (df["strand"] == "-").to_numpy(dtype=bool, na_value=False),
    )

    event_type = pd.Series("BND", index=df.index, dtype="object")

    # CTX
    mask_ctx = hp & ~same_chrom
    event_type[mask_ctx] = "CTX"

    # INV
    mask_inv = hp & same_chrom & same_strand
    event_type[mask_inv] = "INV"

    # INS
    mask_ins = hp & same_chrom & ~same_strand & ins_mask
    event_type[mask_ins] = "INS"

    # DEL / DUP
    mask_simple = hp & same_chrom & ~same_strand & ~ins_mask
    del_mask = mask_simple & pd.Series(del_orientation, index=df.index)
    dup_mask = mask_simple & ~pd.Series(del_orientation, index=df.index)
    event_type[del_mask] = "DEL"
    event_type[dup_mask] = "DUP"

    return event_type
