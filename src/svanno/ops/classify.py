"""SV event type and length classification.

Mirrors R's simpleEventType() and simpleEventLength().
Extends with LINX-style cluster resolved type classification.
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

    ins_len = df.get("ins_len", pd.Series(0, index=df.index)).fillna(0).astype(int)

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
    ins_len = df.get("ins_len", pd.Series(0, index=df.index)).fillna(0).astype(float)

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


# ---------------------------------------------------------------------------
# LINX-style cluster resolved type
# ---------------------------------------------------------------------------

# Mapping from simple_event_type() labels to LINX ResolvedType labels
_SIMPLE_TO_RESOLVED: dict[str, str] = {
    "DEL": "DEL",
    "DUP": "DUP",
    "INV": "INV",
    "INS": "INS",
    "CTX": "UNBAL_TRANS",
    "BND": "UNBAL_TRANS",
}


def cluster_resolved_type(bf: BreakpointFrame) -> pd.Series:
    """Assign a LINX-style ResolvedType to each cluster.

    Requires bf.df to contain a 'cluster_id' column (from cluster_proximity).
    Returns a Series indexed by breakend name with string resolved type values.

    The RESOLVED_EVENT labels follow the LINX taxonomy:
      DEL, DUP, INV, INS, UNBAL_TRANS, LINE_INSERTION,
      RECIP_INV, RECIP_TRANS, TEMPLATED_INS, COMPLEX, INCOMPLETE.
    """
    df = bf.df
    if "cluster_id" not in df.columns:
        raise ValueError("bf.df must contain a 'cluster_id' column. Run cluster_proximity() first.")

    if "partner" in df.columns:
        event_types = simple_event_type(bf)
    else:
        event_types = pd.Series("BND", index=df.index, dtype="object")
    resolved = pd.Series("COMPLEX", index=df.index, dtype="object")

    for cluster_id, group in df.groupby("cluster_id"):
        sv_pairs = _unique_sv_pairs(group)
        n_svs = len(sv_pairs)

        if n_svs == 0:
            # Unpaired single breakends
            for name in group.index:
                resolved[name] = "INCOMPLETE"
            continue

        label = _classify_cluster(sv_pairs, group, df, event_types)
        for bp1, bp2 in sv_pairs:
            resolved[bp1] = label
            if bp2 is not None:
                resolved[bp2] = label

        # Single breakends with no partner in the cluster
        paired = {bp for bp1, bp2 in sv_pairs for bp in (bp1, bp2) if bp is not None}
        for name in group.index:
            if name not in paired:
                resolved[name] = "INCOMPLETE"

    return resolved


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _unique_sv_pairs(
    group: pd.DataFrame,
) -> list[tuple[str, str | None]]:
    """Return one (bp1, bp2) tuple per SV in a cluster group."""
    seen: set[str] = set()
    pairs: list[tuple[str, str | None]] = []
    for name in group.index:
        if name in seen:
            continue
        seen.add(name)
        partner_name = group.at[name, "partner"] if "partner" in group.columns else None
        if pd.notna(partner_name) and partner_name in group.index:
            seen.add(partner_name)
            pairs.append((name, partner_name))
        else:
            pairs.append((name, None))
    return pairs


def _classify_cluster(
    sv_pairs: list[tuple[str, str | None]],
    group: pd.DataFrame,
    df: pd.DataFrame,
    event_types: pd.Series,
) -> str:
    n_svs = len(sv_pairs)

    # Any SV with an unpaired breakend → INCOMPLETE
    if any(bp2 is None for _, bp2 in sv_pairs):
        return "INCOMPLETE"

    if n_svs == 1:
        return _classify_singleton(sv_pairs[0], event_types, df)

    if n_svs == 2:
        return _classify_two_sv(sv_pairs[0], sv_pairs[1], df, event_types)

    return "COMPLEX"


def _classify_singleton(
    sv_pair: tuple[str, str | None],
    event_types: pd.Series,
    df: pd.DataFrame,
) -> str:
    bp1, bp2 = sv_pair

    # LINE_INSERTION override
    if "in_line_element" in df.columns:
        if df.at[bp1, "in_line_element"] and (bp2 and df.at[bp2, "in_line_element"]):
            return "LINE_INSERTION"

    etype = event_types.get(bp1, "BND")
    return _SIMPLE_TO_RESOLVED.get(etype, "UNBAL_TRANS")


def _classify_two_sv(
    sv1: tuple[str, str | None],
    sv2: tuple[str, str | None],
    df: pd.DataFrame,
    event_types: pd.Series,
) -> str:
    bp1a, bp1b = sv1
    bp2a, bp2b = sv2

    c1a, c1b = df.at[bp1a, "chrom"], df.at[bp1b, "chrom"]
    c2a, c2b = df.at[bp2a, "chrom"], df.at[bp2b, "chrom"]
    p1a, p1b = int(df.at[bp1a, "start"]), int(df.at[bp1b, "start"])
    p2a, p2b = int(df.at[bp2a, "start"]), int(df.at[bp2b, "start"])
    s1a, s1b = df.at[bp1a, "strand"], df.at[bp1b, "strand"]
    s2a, s2b = df.at[bp2a, "strand"], df.at[bp2b, "strand"]

    chroms = {c1a, c1b, c2a, c2b}
    all_same_chrom = (c1a == c1b == c2a == c2b)

    if all_same_chrom:
        return _classify_two_sv_same_chrom(
            s1a, s1b, s2a, s2b, p1a, p1b, p2a, p2b
        )

    if len(chroms) == 2:
        sv1_chroms = frozenset({c1a, c1b})
        sv2_chroms = frozenset({c2a, c2b})
        if sv1_chroms == sv2_chroms == chroms:
            return "RECIP_TRANS"

    # Check for TEMPLATED_INS: one SV spans a template segment inserted at
    # the other SV's breakpoint.  One SV is intrachromosomal; the other
    # connects two distant loci.
    if _is_templated_insertion(
        (c1a, p1a, s1a), (c1b, p1b, s1b),
        (c2a, p2a, s2a), (c2b, p2b, s2b),
    ):
        return "TEMPLATED_INS"

    return "COMPLEX"


def _classify_two_sv_same_chrom(
    s1a: str, s1b: str, s2a: str, s2b: str,
    p1a: int, p1b: int, p2a: int, p2b: int,
) -> str:
    sv1_inv = s1a == s1b   # same-strand = inversion-type
    sv2_inv = s2a == s2b

    if sv1_inv and sv2_inv and s1a != s2a:
        # Both are inversions with opposite strand orientations.
        # Check that positions interleave (one breakend from each SV between
        # the breakends of the other) → reciprocal inversion.
        positions = sorted([p1a, p1b, p2a, p2b])
        if len(set(positions)) < 4:
            return "COMPLEX"
        sv1_pos = frozenset({p1a, p1b})
        in_sv1 = [p in sv1_pos for p in positions]
        # Interleaving pattern: [T,F,T,F] or [F,T,F,T]
        if in_sv1 in ([True, False, True, False], [False, True, False, True]):
            return "RECIP_INV"

    return "COMPLEX"


def _is_templated_insertion(
    a1: tuple[str, int, str],
    a2: tuple[str, int, str],
    b1: tuple[str, int, str],
    b2: tuple[str, int, str],
) -> bool:
    """Return True if the two SVs form a TEMPLATED_INS pattern.

    Pattern: SV_A has one breakend on the same chromosome as one breakend of
    SV_B, with the other breakends providing the templated sequence.  This is
    a heuristic: any 2-SV cluster where the four breakends span exactly 3
    distinct chromosomes is considered a candidate templated insertion.
    """
    chroms = {a1[0], a2[0], b1[0], b2[0]}
    return len(chroms) == 3
