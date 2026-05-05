"""Tests for find_breakpoint_overlaps() and count_breakpoint_overlaps()."""

import pandas as pd

from svanno.ops.overlaps import count_breakpoint_overlaps, find_breakpoint_overlaps


class TestFindBreakpointOverlaps:
    def test_self_overlap(self, gridss_bf):
        """A frame should fully overlap with itself."""
        hits = find_breakpoint_overlaps(gridss_bf, gridss_bf)
        assert isinstance(hits, pd.DataFrame)
        assert "query_idx" in hits.columns
        assert "subject_idx" in hits.columns
        # Each breakend should overlap with itself
        self_hits = hits[hits["query_idx"] == hits["subject_idx"]]
        assert len(self_hits) == len(gridss_bf), (
            f"Expected {len(gridss_bf)} self-hits, got {len(self_hits)}"
        )

    def test_empty_query(self, gridss_bf):
        from svanno.core import BreakpointFrame
        hits = find_breakpoint_overlaps(BreakpointFrame.empty(), gridss_bf)
        assert len(hits) == 0

    def test_empty_subject(self, gridss_bf):
        from svanno.core import BreakpointFrame
        hits = find_breakpoint_overlaps(gridss_bf, BreakpointFrame.empty())
        assert len(hits) == 0


class TestCountBreakpointOverlaps:
    def test_self_count(self, gridss_bf):
        counts = count_breakpoint_overlaps(gridss_bf, gridss_bf)
        assert isinstance(counts, pd.Series)
        assert len(counts) == len(gridss_bf)
        # Every breakend should count at least 1 (itself)
        assert (counts >= 1).all(), f"Some breakends have 0 self-overlaps: {counts[counts < 1]}"

    def test_count_only_best(self, gridss_bf):
        counts_all = count_breakpoint_overlaps(gridss_bf, gridss_bf)
        counts_best = count_breakpoint_overlaps(gridss_bf, gridss_bf, count_only_best=True)
        # Best-only counts should be <= all counts
        assert (counts_best <= counts_all).all()
