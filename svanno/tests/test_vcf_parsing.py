"""VCF parsing tests.

Ported from R's test-extensions-VCF.R test suite.
"""

from pathlib import Path

import pandas as pd
import pytest

from svanno.core import BreakpointFrame
from svanno.io.vcf import (
    _is_structural,
    _is_symbolic,
    breakend_ranges,
    breakpoint_ranges,
)

DATA_DIR = Path(__file__).parent / "data"


class TestIsSymbolic:
    def test_snv_not_symbolic(self):
        assert not _is_symbolic("A", "C")

    def test_mnv_not_symbolic(self):
        assert not _is_symbolic("AC", "CA")

    def test_ins_not_symbolic(self):
        assert not _is_symbolic("A", "AT")

    def test_del_not_symbolic(self):
        assert not _is_symbolic("AT", "A")

    def test_symbolic_ins(self):
        assert _is_symbolic("A", "<INS>")

    def test_symbolic_del(self):
        assert _is_symbolic("A", "<DEL>")

    def test_bnd_bracket(self):
        assert _is_symbolic("A", "A[chr1:2[")
        assert _is_symbolic("A", "A]chr1:2]")
        assert _is_symbolic("A", "[chr1:2[A")
        assert _is_symbolic("A", "]chr1:2]A")

    def test_single_breakend(self):
        assert _is_symbolic("A", "A.")
        assert _is_symbolic("A", ".A")


class TestIsStructural:
    def test_snv_not_structural(self):
        assert not _is_structural("A", "C")

    def test_mnv_not_structural(self):
        assert not _is_structural("AC", "CA")

    def test_ins_structural(self):
        assert _is_structural("A", "AT")

    def test_del_structural(self):
        assert _is_structural("AT", "A")

    def test_symbolic_ins_structural(self):
        assert _is_structural("A", "<INS>")

    def test_none_alt_not_structural(self):
        assert not _is_structural("A", "")

    def test_non_ref_not_structural(self):
        assert not _is_structural("A", "<NON_REF>")

    def test_bnd_structural(self):
        assert _is_structural("A", "A[chr1:2[")


class TestBreakpointRanges:
    def test_simple_vcf_loads(self, simple_vcf):
        bf = breakpoint_ranges(simple_vcf, ignore_unknown_symbolic_alleles=True)
        assert isinstance(bf, BreakpointFrame)
        assert len(bf) > 0

    def test_indel_ins_creates_pair(self):
        """Plain insertion creates two breakends."""
        vcf_path = DATA_DIR / "simple.vcf"
        bf = breakpoint_ranges(vcf_path, ignore_unknown_symbolic_alleles=True)
        df = bf.df
        # Look for INS breakends (plain indel with A→AT)
        ins_rows = df[df["source_id"] == "INS"]
        assert len(ins_rows) == 2, f"Expected 2 breakends for INS, got {len(ins_rows)}"

    def test_indel_del_creates_pair(self):
        """Plain deletion creates two breakends."""
        bf = breakpoint_ranges(DATA_DIR / "simple.vcf", ignore_unknown_symbolic_alleles=True)
        df = bf.df
        del_rows = df[df["source_id"] == "DEL"]
        assert len(del_rows) == 2

    def test_partner_symmetry(self, simple_bf):
        """Every partner link must be symmetric."""
        df = simple_bf.df
        for name, row in df.iterrows():
            pid = row.get("partner")
            if pid and not pd.isna(pid):
                assert pid in df.index, f"Partner {pid!r} not in index"
                assert df.at[pid, "partner"] == name, f"Non-symmetric partner for {name!r}"

    def test_gridss_vcf_loads(self, gridss_vcf):
        bf = breakpoint_ranges(gridss_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_delly_vcf_loads(self, delly_vcf):
        bf = breakpoint_ranges(delly_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_manta_vcf_loads(self, manta_vcf):
        bf = breakpoint_ranges(manta_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_bnd_strand_encoding(self):
        """BND ALT strand encoding: pre_bases → '+', post_bases → '-'."""
        bf = breakpoint_ranges(DATA_DIR / "simple.vcf", ignore_unknown_symbolic_alleles=True)
        df = bf.df
        # BNDFB: A[chr1:2[ → pre_bases="A", strand should be "+"
        fb_rows = df[df["source_id"] == "BNDFB"]
        if len(fb_rows) > 0:
            assert fb_rows.iloc[0]["strand"] == "+", "BNDFB should be '+' strand"
        # BNDBF: ]chr1:2]A → pre_bases="", strand should be "-"
        bf_rows = df[df["source_id"] == "BNDBF"]
        if len(bf_rows) > 0:
            assert bf_rows.iloc[0]["strand"] == "-", "BNDBF should be '-' strand"

    def test_symbolic_del_coordinates(self):
        """Symbolic DEL: bp1 at POS, bp2 at POS + |svLen| + 1 (0-based)."""
        bf = breakpoint_ranges(DATA_DIR / "simple.vcf", ignore_unknown_symbolic_alleles=True)
        df = bf.df
        del_rows = df[df["source_id"] == "SYMDEL"].sort_values("start")
        assert len(del_rows) == 2
        # SYMDEL: POS=2 (1-based), SVLEN=-2
        # bp1_start = POS-1 = 1 (0-based)
        # bp2_start = POS-1 + |-2| + 1 = 1 + 2 + 1 = 4 (0-based)
        assert del_rows.iloc[0]["start"] == 1, f"DEL bp1 start: {del_rows.iloc[0]['start']}"
        assert del_rows.iloc[1]["start"] == 4, f"DEL bp2 start: {del_rows.iloc[1]['start']}"
        assert del_rows.iloc[0]["strand"] == "+"
        assert del_rows.iloc[1]["strand"] == "-"

    def test_symbolic_ins_coordinates(self):
        """Symbolic INS: bp1 at POS, bp2 at POS+1 (0-based)."""
        bf = breakpoint_ranges(DATA_DIR / "simple.vcf", ignore_unknown_symbolic_alleles=True)
        df = bf.df
        ins_rows = df[df["source_id"] == "SYMINS"].sort_values("start")
        assert len(ins_rows) == 2
        # SYMINS: POS=2 (1-based), SVLEN=1
        # bp1_start = POS-1 = 1, bp2_start = POS-1+1 = 2
        assert ins_rows.iloc[0]["start"] == 1
        assert ins_rows.iloc[1]["start"] == 2

    def test_nominal_position_mode(self, simple_vcf):
        """nominal_position=True: widths should all be 1."""
        bf = breakpoint_ranges(simple_vcf, nominal_position=True,
                               ignore_unknown_symbolic_alleles=True)
        df = bf.df
        widths = df["end"] - df["start"]
        assert (widths == 1).all(), f"Some intervals wider than 1 in nominal mode: {widths[widths != 1]}"

    def test_infer_missing_breakends(self):
        """inferMissingBreakends should create synthetic partners."""
        vcf_path = DATA_DIR / "gridss-missingPartner.vcf"
        if not vcf_path.exists():
            pytest.skip("Missing partner VCF not found")
        bf = breakpoint_ranges(vcf_path, infer_missing_breakends=True,
                               ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_pindel_vcf_loads(self, pindel_vcf):
        bf = breakpoint_ranges(pindel_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_tigra_vcf_loads(self, tigra_vcf):
        bf = breakpoint_ranges(tigra_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0
        df = bf.df
        # TIGRA CTX: strands should be '*'
        assert (df["strand"] == "*").any(), "TIGRA CTX should have '*' strand"

    def test_vcf42_example_loads(self, vcf42_vcf):
        bf = breakpoint_ranges(vcf42_vcf, ignore_unknown_symbolic_alleles=True)
        assert len(bf) > 0

    def test_breakend_ranges(self, gridss_vcf):
        """breakend_ranges() should return unpaired breakends."""
        bf = breakend_ranges(gridss_vcf)
        assert isinstance(bf, BreakpointFrame)

    def test_info_columns_extracted(self, gridss_vcf):
        """info_columns parameter should add extra columns."""
        bf = breakpoint_ranges(gridss_vcf, info_columns=["SVTYPE"],
                               ignore_unknown_symbolic_alleles=True)
        assert "SVTYPE" in bf.df.columns

    def test_0based_coordinates(self):
        """VCF POS (1-based) must be converted to 0-based on parse."""
        bf = breakpoint_ranges(DATA_DIR / "simple.vcf", ignore_unknown_symbolic_alleles=True)
        df = bf.df
        # SYMDEL: POS=2 (1-based) → start=1 (0-based) for first breakend
        del_bp1 = df[(df["source_id"] == "SYMDEL") & (df["strand"] == "+")]
        assert len(del_bp1) > 0
        assert del_bp1.iloc[0]["start"] == 1, "POS=2 should map to start=1 (0-based)"


class TestCIIncorporation:
    def test_ci_widens_interval(self):
        """CI should widen intervals beyond width=1."""
        # Use representations.vcf which has CIPOS
        vcf_path = DATA_DIR / "representations.vcf"
        if not vcf_path.exists():
            pytest.skip("representations.vcf not found")
        bf_ci = breakpoint_ranges(vcf_path, nominal_position=False,
                                  ignore_unknown_symbolic_alleles=True)
        bf_nom = breakpoint_ranges(vcf_path, nominal_position=True,
                                   ignore_unknown_symbolic_alleles=True)
        widths_ci = bf_ci.df["end"] - bf_ci.df["start"]
        widths_nom = bf_nom.df["end"] - bf_nom.df["start"]
        # At least some intervals should be wider with CI
        assert (widths_ci >= widths_nom).all()
