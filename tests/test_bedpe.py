"""Tests for BEDPE read/write."""

import tempfile
from pathlib import Path

import pandas as pd
import pytest

from svanno.io.bedpe import read_bedpe, to_bedpe_df, write_bedpe


class TestToBedpeDf:
    def test_returns_dataframe(self, gridss_bf):
        bedpe = to_bedpe_df(gridss_bf)
        assert isinstance(bedpe, pd.DataFrame)

    def test_expected_columns(self, gridss_bf):
        bedpe = to_bedpe_df(gridss_bf)
        required = {"chrom1", "start1", "end1", "chrom2", "start2", "end2",
                    "name", "score", "strand1", "strand2"}
        assert required.issubset(set(bedpe.columns))

    def test_deduplicated(self, gridss_bf):
        """Output should have one row per breakpoint pair, not per breakend."""
        bedpe = to_bedpe_df(gridss_bf)
        assert len(bedpe) == len(gridss_bf) // 2


class TestRoundTrip:
    def test_write_read_roundtrip(self, gridss_bf):
        with tempfile.NamedTemporaryFile(suffix=".bedpe", delete=False) as f:
            path = Path(f.name)

        write_bedpe(gridss_bf, path)
        bf2 = read_bedpe(path)

        assert isinstance(bf2.df, pd.DataFrame)
        assert len(bf2) == len(gridss_bf)
        path.unlink()


class TestReadBedpe:
    def test_read_gridss_bedpe(self):
        path = Path(__file__).parent / "data" / "gridss.bedpe"
        if not path.exists():
            pytest.skip("gridss.bedpe not found")
        bf = read_bedpe(path)
        assert isinstance(bf.df, pd.DataFrame)
        assert len(bf) > 0
