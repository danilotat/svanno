"""Insertion-duplication overlap detection.

Mirrors R's findInsDupOverlaps() from eventDetection.R.

Matches insertions in query to duplications in subject. This handles the
case where long-read callers report the same event as an insertion while
short-read callers report it as a duplication.
"""

from __future__ import annotations

import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.classify import simple_event_type
from svanno.ops.overlaps import find_breakpoint_overlaps


def find_ins_dup_overlaps(
    query: BreakpointFrame,
    subject: BreakpointFrame,
    maxgap: int = -1,
    max_size_difference: int = 0,
) -> pd.DataFrame:
    """Find insertions in query that match duplications in subject.

    Returns DataFrame with columns [query_hits, subject_hits] (index labels).

    Mirrors R's findInsDupOverlaps().
    """
    q_types = simple_event_type(query)
    s_types = simple_event_type(subject)

    q_ins = query.filter(q_types == "INS")
    s_dup = subject.filter(s_types == "DUP")

    if len(q_ins) == 0 or len(s_dup) == 0:
        return pd.DataFrame(columns=["query_hits", "subject_hits"])

    hits = find_breakpoint_overlaps(q_ins, s_dup, maxgap=maxgap)

    if max_size_difference > 0 and len(hits) > 0:
        q_sv = q_ins.df["sv_len"].abs().reindex(hits["query_idx"]).fillna(0).values
        s_sv = s_dup.df["sv_len"].abs().reindex(hits["subject_idx"]).fillna(0).values
        size_ok = abs(q_sv - s_sv) <= max_size_difference
        hits = hits[size_ok]

    return hits.rename(columns={"query_idx": "query_hits", "subject_idx": "subject_hits"}).reset_index(drop=True)
