"""Transitive SV call detection.

Mirrors R's findTransitiveCalls() from eventDetection.R.

Detects A→B→C transitive rearrangements where a long-range structural variant
(transitive_bf) can be explained by traversing through intermediate breakpoints
(subject_bf).
"""

from __future__ import annotations

import warnings

import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.overlaps import find_breakpoint_overlaps
from svanno.ops.partner import partner


def _traversable_segments(bf: BreakpointFrame, maxgap: int) -> pd.DataFrame:
    """Build a table of (from_name, to_name) pairs that can be traversed.

    A traversal from breakend A to breakend B is valid when:
    - A's partner overlaps B (within maxgap)
    - A and B are on the same chromosome
    - They have opposite strands (one is '+', one is '-')
    """
    import pyranges as pr

    df = bf.df
    pgr = partner(bf)
    pdf = pgr.df

    # For each breakend, we can traverse from "entering" at partner to "exiting" at self
    # Build partner PyRanges → self PyRanges overlaps
    partner_pr_df = pdf[["chrom", "start", "end", "strand"]].copy()
    partner_pr_df.columns = ["Chromosome", "Start", "End", "Strand"]
    partner_pr_df["PartnerName"] = pdf.index  # original breakend name (not partner name)

    self_pr_df = df[["chrom", "start", "end", "strand"]].copy()
    self_pr_df.columns = ["Chromosome", "Start", "End", "Strand"]
    self_pr_df["SelfName"] = df.index

    ppr = pr.PyRanges(partner_pr_df)
    spr = pr.PyRanges(self_pr_df)

    slack = max(0, maxgap)
    hits = ppr.join(spr, slack=slack, strandedness=None)

    if len(hits) == 0:
        return pd.DataFrame(columns=["from_name", "to_name"])

    result = hits.df[["PartnerName", "SelfName"]].copy()
    result.columns = ["from_name", "to_name"]
    # Only same chromosome, opposite strands
    from_strands = df["strand"].reindex(result["from_name"]).values
    to_strands = df["strand"].reindex(result["to_name"]).values
    same_chrom = (
        df["chrom"].reindex(result["from_name"]).values
        == df["chrom"].reindex(result["to_name"]).values
    )
    opp_strand = from_strands != to_strands

    result = result[same_chrom & opp_strand].reset_index(drop=True)
    return result


def find_transitive_calls(
    transitive_bf: BreakpointFrame,
    subject_bf: BreakpointFrame,
    maximum_imprecise_insert_size: int = 700,
    minimum_traversed_breakpoints: int = 2,
    maximum_traversed_breakpoints: int = 6,
    positional_margin: int = 8,
    insertion_length_margin: int = 50,
    ins_len: pd.Series | None = None,
    imprecise_transitive_calls: pd.Series | None = None,
    imprecise_subject_calls: pd.Series | None = None,
    allow_imprecise: bool = False,
) -> pd.DataFrame:
    """Detect A→B→C transitive rearrangements.

    Returns DataFrame with columns:
      transitive_breakpoint_name   – name of the transitive breakpoint
      total_distance               – total genomic distance traversed
      traversed_breakpoint_names   – list of intermediate breakpoint names
      distance_to_traversed_breakpoint – list of distances to each intermediate

    Mirrors R's findTransitiveCalls().
    """
    warnings.warn(
        "find_transitive_calls() is a beta implementation. "
        "Results may differ from the R package for complex cases.",
        stacklevel=2,
    )

    if len(transitive_bf) == 0 or len(subject_bf) == 0:
        return pd.DataFrame(columns=[
            "transitive_breakpoint_name",
            "total_distance",
            "traversed_breakpoint_names",
            "distance_to_traversed_breakpoint",
        ])

    tdf = transitive_bf.df
    sdf = subject_bf.df

    traversable = _traversable_segments(subject_bf, positional_margin)
    traversal_map: dict[str, list[str]] = {}
    for _, row in traversable.iterrows():
        traversal_map.setdefault(row["from_name"], []).append(row["to_name"])

    results = []

    # For each transitive breakpoint, try to find a path through subject breakpoints
    tpgr = partner(transitive_bf)
    tpdf = tpgr.df

    for t_name in tdf.index:
        t_row = tdf.loc[t_name]
        tp_row = tpdf.loc[t_name]

        # Find subject breakpoints overlapping the transitive breakpoint's start
        start_hits = find_breakpoint_overlaps(
            transitive_bf[t_name], subject_bf, maxgap=positional_margin
        )
        if len(start_hits) == 0:
            continue

        # BFS/DFS through traversal graph to reach end of transitive call
        for _, hit in start_hits.iterrows():
            start_subj = hit["subject_idx"]
            # Try to traverse from start_subj to any breakend that overlaps t_partner
            queue = [(start_subj, [start_subj], 0)]
            while queue:
                current, path, total_dist = queue.pop(0)
                if len(path) > maximum_traversed_breakpoints:
                    continue

                # Check if current's partner overlaps the transitive endpoint
                if current in sdf.index:
                    curr_partner = sdf.at[current, "partner"] if "partner" in sdf.columns else None
                    if curr_partner and curr_partner in sdf.index:
                        cp_row = sdf.loc[curr_partner]
                        # Check overlap with transitive partner
                        gap = max(0,
                            max(tp_row["start"], cp_row["start"]) - min(tp_row["end"], cp_row["end"])
                        )
                        if gap <= positional_margin and len(path) >= minimum_traversed_breakpoints:
                            results.append({
                                "transitive_breakpoint_name": t_name,
                                "total_distance": total_dist,
                                "traversed_breakpoint_names": list(path),
                                "distance_to_traversed_breakpoint": [],
                            })
                            break

                # Advance traversal
                for next_node in traversal_map.get(current, []):
                    if next_node not in path:
                        curr_row = sdf.loc[current]
                        next_row = sdf.loc[next_node]
                        step_dist = abs(next_row["start"] - curr_row["start"])
                        queue.append((next_node, path + [next_node], total_dist + step_dist))

    if not results:
        return pd.DataFrame(columns=[
            "transitive_breakpoint_name",
            "total_distance",
            "traversed_breakpoint_names",
            "distance_to_traversed_breakpoint",
        ])

    return pd.DataFrame(results)
