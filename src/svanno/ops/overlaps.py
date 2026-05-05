"""Breakpoint overlap detection.

Mirrors R's findBreakpointOverlaps() and countBreakpointOverlaps().

Both breakends of a pair must overlap for a hit to be reported.
Uses pyranges join_overlaps() on local ends and partner ends separately,
then inner-merges on (query_name, subject_name) to get joint hits.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from svanno._util import _distance
from svanno.core import BreakpointFrame
from svanno.ops.partner import partner


def find_breakpoint_overlaps(
    query: BreakpointFrame,
    subject: BreakpointFrame,
    maxgap: int = -1,
    minoverlap: int = 0,
    ignore_strand: bool = False,
    sizemargin: float | None = None,
    restrict_margin_to_size_multiple: float | None = None,
) -> pd.DataFrame:
    """Return DataFrame with columns [query_idx, subject_idx] of overlapping pairs.

    Both breakends of each pair must overlap for a hit to be reported.
    Mirrors R's findBreakpointOverlaps().

    Parameters
    ----------
    maxgap:
        Maximum gap between intervals (default -1 = must overlap, equivalent to
        pyranges slack=0).
    ignore_strand:
        If True, strand is not considered when matching.
    sizemargin:
        If set, require that the distance between breakends is within
        sizemargin * max(size1, size2) + sizemargin.
    """
    import pyranges as pr

    if len(query) == 0 or len(subject) == 0:
        return pd.DataFrame({"query_idx": pd.Series([], dtype=object),
                             "subject_idx": pd.Series([], dtype=object)})

    # pyranges slack: maxgap=-1 → must overlap → slack=0
    slack = max(0, maxgap)
    strandedness = None if ignore_strand else "same"

    q_df = query.df
    s_df = subject.df
    qp_df = partner(query).df
    sp_df = partner(subject).df

    def _to_pr(df: pd.DataFrame, name_col: str = "Name") -> pr.PyRanges:
        tmp = df[["chrom", "start", "end"]].copy()
        tmp.columns = ["Chromosome", "Start", "End"]
        tmp["Strand"] = df["strand"]
        tmp[name_col] = df.index
        return pr.PyRanges(tmp)

    qpr = _to_pr(q_df)
    spr = _to_pr(s_df)
    pqpr = _to_pr(qp_df)
    pspr = _to_pr(sp_df)

    # Local overlaps (join with strandedness=None, filter strand manually for reliability)
    local = qpr.join(spr, slack=slack, strandedness=None)
    if len(local) == 0:
        return pd.DataFrame({"query_idx": [], "subject_idx": []})
    ldf = local.df
    if not ignore_strand and "Strand" in ldf.columns and "Strand_b" in ldf.columns:
        ldf = ldf[ldf["Strand"].astype(str) == ldf["Strand_b"].astype(str)]
    local_df = ldf[["Name", "Name_b"]].rename(
        columns={"Name": "qname", "Name_b": "sname"}
    )

    # Remote overlaps (partner ends)
    remote = pqpr.join(pspr, slack=slack, strandedness=None)
    if len(remote) == 0:
        return pd.DataFrame({"query_idx": [], "subject_idx": []})
    rdf = remote.df
    if not ignore_strand and "Strand" in rdf.columns and "Strand_b" in rdf.columns:
        rdf = rdf[rdf["Strand"].astype(str) == rdf["Strand_b"].astype(str)]
    remote_df = rdf[["Name", "Name_b"]].rename(
        columns={"Name": "qname", "Name_b": "sname"}
    )
    # Name in remote is the partner's index, but partner() preserves original index
    # so qname here is the original query index (because partner() reindexes to query index)

    # Inner merge: keep pairs where both local and remote ends overlap
    hits = pd.merge(
        local_df.drop_duplicates(),
        remote_df.drop_duplicates(),
        on=["qname", "sname"],
    ).drop_duplicates()

    if len(hits) == 0:
        return pd.DataFrame({"query_idx": [], "subject_idx": []})

    hits = hits.rename(columns={"qname": "query_idx", "sname": "subject_idx"})

    # Size margin filtering
    if sizemargin is not None:
        q_sv = q_df["sv_len"].reindex(hits["query_idx"]).abs().fillna(0).values
        s_sv = s_df["sv_len"].reindex(hits["subject_idx"]).abs().fillna(0).values

        max_size = np.maximum(q_sv, s_sv)
        allowed_margin = sizemargin * max_size + sizemargin

        if restrict_margin_to_size_multiple is not None:
            min_size = np.minimum(q_sv, s_sv)
            allowed_margin = np.minimum(allowed_margin, restrict_margin_to_size_multiple * min_size)

        # Distance between local breakends
        q_starts = q_df["start"].reindex(hits["query_idx"]).values
        q_ends = q_df["end"].reindex(hits["query_idx"]).values
        s_starts = s_df["start"].reindex(hits["subject_idx"]).values
        s_ends = s_df["end"].reindex(hits["subject_idx"]).values

        dist = _distance(
            pd.Series(q_starts), pd.Series(q_ends),
            pd.Series(s_starts), pd.Series(s_ends),
        )
        size_ok = dist["min"].values <= allowed_margin

        # Distance between remote breakends
        qp_starts = qp_df["start"].reindex(hits["query_idx"]).values
        qp_ends = qp_df["end"].reindex(hits["query_idx"]).values
        sp_starts = sp_df["start"].reindex(hits["subject_idx"]).values
        sp_ends = sp_df["end"].reindex(hits["subject_idx"]).values

        rdist = _distance(
            pd.Series(qp_starts), pd.Series(qp_ends),
            pd.Series(sp_starts), pd.Series(sp_ends),
        )
        rsize_ok = rdist["min"].values <= allowed_margin

        hits = hits[size_ok & rsize_ok].reset_index(drop=True)

    return hits.reset_index(drop=True)


def count_breakpoint_overlaps(
    query_bf: BreakpointFrame,
    subject_bf: BreakpointFrame,
    count_only_best: bool = False,
    breakpoint_score_column: str = "qual",
    **overlap_kwargs,
) -> pd.Series:
    """Return integer Series (same length as query_bf) of overlap counts.

    When count_only_best=True, each subject breakpoint's support is assigned
    to the single highest-scoring query breakpoint only.

    Mirrors R's countBreakpointOverlaps().
    """
    hits = find_breakpoint_overlaps(query_bf, subject_bf, **overlap_kwargs)

    if len(hits) == 0:
        return pd.Series(0, index=query_bf.df.index, dtype="Int64")

    if count_only_best:
        # For each subject breakend, keep only the query with highest score
        scores = query_bf.df[breakpoint_score_column].reindex(hits["query_idx"]).fillna(0).values
        hits = hits.copy()
        hits["_score"] = scores
        # Sort descending by score, then keep first per subject
        hits = hits.sort_values("_score", ascending=False)
        hits = hits.drop_duplicates(subset=["subject_idx"], keep="first")

    counts = hits.groupby("query_idx").size()
    result = pd.Series(0, index=query_bf.df.index, dtype="Int64")
    result.update(counts)
    return result
