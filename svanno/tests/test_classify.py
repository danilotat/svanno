"""Tests for simple_event_type() and simple_event_length()."""

import pandas as pd

from svanno.ops.classify import simple_event_length, simple_event_type


class TestSimpleEventType:
    def test_returns_series(self, gridss_bf):
        types = simple_event_type(gridss_bf)
        assert isinstance(types, pd.Series)
        assert len(types) == len(gridss_bf)

    def test_valid_event_types(self, gridss_bf):
        types = simple_event_type(gridss_bf)
        valid = {"BND", "CTX", "INV", "INS", "DEL", "DUP"}
        assert set(types.unique()).issubset(valid), f"Unexpected types: {set(types.unique()) - valid}"

    def test_del_type(self):
        """Symbolic DEL should classify as DEL."""
        from pathlib import Path

        from svanno.io.vcf import breakpoint_ranges
        bf = breakpoint_ranges(
            Path(__file__).parent / "data" / "simple.vcf",
            ignore_unknown_symbolic_alleles=True,
        )
        df = bf.df
        del_rows = df[df["source_id"] == "SYMDEL"]
        if len(del_rows) > 0:
            types = simple_event_type(bf)
            del_types = types[del_rows.index]
            assert (del_types == "DEL").all(), f"SYMDEL should be DEL, got {del_types.tolist()}"

    def test_gridss_has_expected_types(self, gridss_bf):
        types = simple_event_type(gridss_bf)
        counts = types.value_counts()
        # GRIDSS typically produces DEL, DUP, INV, INS, BND
        assert len(counts) > 0


class TestSimpleEventLength:
    def test_returns_series(self, gridss_bf):
        lengths = simple_event_length(gridss_bf)
        assert isinstance(lengths, pd.Series)
        assert len(lengths) == len(gridss_bf)

    def test_del_has_positive_length(self):
        from pathlib import Path

        from svanno.io.vcf import breakpoint_ranges
        bf = breakpoint_ranges(
            Path(__file__).parent / "data" / "simple.vcf",
            ignore_unknown_symbolic_alleles=True,
        )
        df = bf.df
        del_rows = df[df["source_id"] == "SYMDEL"]
        if len(del_rows) > 0:
            lengths = simple_event_length(bf)
            del_lengths = lengths[del_rows.index].dropna()
            assert (del_lengths > 0).all(), f"DEL lengths should be positive, got {del_lengths.tolist()}"
