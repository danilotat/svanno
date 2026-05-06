"""Tests for annotate_genes() using a synthetic minimal GTF."""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from svanno.core import BreakpointFrame
from svanno.annotation.genes import annotate_genes

from conftest import make_bf


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def minimal_gtf(tmp_path) -> Path:
    """A tiny GTF with one protein-coding gene (TP53-like) on chr17 + strand."""
    # Gene: chr17:1000-9000 (+)
    # Transcript TX1: chr17:1000-9000
    # Exons: 1000-2000, 4000-5000, 7000-9000
    # CDS: 1200-1800, 4000-5000, 7000-8500
    content = textwrap.dedent("""\
        chr17\tENSEMBL\tgene\t1001\t9000\t.\t+\t.\tgene_id "ENSG001"; gene_name "TP53";
        chr17\tENSEMBL\ttranscript\t1001\t9000\t.\t+\t.\tgene_id "ENSG001"; gene_name "TP53"; transcript_id "ENST001"; transcript_biotype "protein_coding";
        chr17\tENSEMBL\texon\t1001\t2000\t.\t+\t.\tgene_id "ENSG001"; transcript_id "ENST001"; exon_number "1";
        chr17\tENSEMBL\texon\t4001\t5000\t.\t+\t.\tgene_id "ENSG001"; transcript_id "ENST001"; exon_number "2";
        chr17\tENSEMBL\texon\t7001\t9000\t.\t+\t.\tgene_id "ENSG001"; transcript_id "ENST001"; exon_number "3";
        chr17\tENSEMBL\tCDS\t1201\t1800\t.\t+\t0\tgene_id "ENSG001"; transcript_id "ENST001";
        chr17\tENSEMBL\tCDS\t4001\t5000\t.\t+\t0\tgene_id "ENSG001"; transcript_id "ENST001";
        chr17\tENSEMBL\tCDS\t7001\t8500\t.\t+\t0\tgene_id "ENSG001"; transcript_id "ENST001";
    """)
    gtf = tmp_path / "test.gtf"
    gtf.write_text(content)
    return gtf



# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestAnnotateGenesEmpty:
    def test_empty_breakpoint_frame_returns_empty_df(self, minimal_gtf):
        bf = BreakpointFrame.empty()
        result = annotate_genes(bf, minimal_gtf)
        assert len(result) == 0
        assert "gene" in result.columns

    def test_breakend_far_from_gene_not_reported(self, minimal_gtf):
        bf = make_bf([
            {"name": "x", "chrom": "chr17", "start": 500_000, "end": 500_001, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        assert len(result) == 0


class TestAnnotateGenesRegionType:
    def test_exonic_breakend(self, minimal_gtf):
        # Position 1500 is within exon 1 (1000–2000, 0-based GTF Start=1001-1)
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1500, "end": 1501, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["region_type"] == "EXONIC"
        assert row["gene"] == "TP53"
        assert row["transcript"] == "ENST001"

    def test_intronic_breakend(self, minimal_gtf):
        # Position 3000 is between exon1 (ends ~2000) and exon2 (starts ~4000)
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 3000, "end": 3001, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["region_type"] == "INTRONIC"

    def test_upstream_breakend(self, minimal_gtf):
        # Position 500 is 500 bp before TSS (1000), within upstream_distance=100_000
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 500, "end": 501, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        assert len(result) > 0
        row = result.loc["bp1"]
        assert row["region_type"] == "UPSTREAM"

    def test_downstream_breakend(self, minimal_gtf):
        # Position 9500 is 500 bp after TES (9000), within downstream_distance=10_000
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 9500, "end": 9501, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        assert len(result) > 0
        row = result.loc["bp1"]
        assert row["region_type"] == "DOWNSTREAM"


class TestAnnotateGenesCodingType:
    def test_coding_region(self, minimal_gtf):
        # Position 1500 is in CDS (1200–1800)
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1500, "end": 1501, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["coding_type"] == "CODING"

    def test_utr5_region(self, minimal_gtf):
        # Position 1100 is in exon 1 (1000-2000) but before CDS start (1200)
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1100, "end": 1101, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["coding_type"] == "UTR5"


class TestAnnotateGenesDisruption:
    def test_exonic_is_disruptive(self, minimal_gtf):
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1500, "end": 1501, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["is_disruptive"] == True  # noqa: E712

    def test_intronic_not_disruptive(self, minimal_gtf):
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 3000, "end": 3001, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["is_disruptive"] == False  # noqa: E712

    def test_near_splice_site_is_disruptive(self, minimal_gtf):
        # Position 2001 is 1 bp from exon1 end (2000) → dist_to_splice=1 ≤ 2
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 2001, "end": 2002, "strand": "+"},
        ])
        result = annotate_genes(bf, minimal_gtf)
        row = result.loc["bp1"]
        assert row["dist_to_splice"] <= 2
        assert row["is_disruptive"] == True  # noqa: E712


class TestAnnotateGenesCanonical:
    def test_canonical_flag_set_when_match(self, minimal_gtf):
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1500, "end": 1501, "strand": "+"},
        ])
        result = annotate_genes(
            bf, minimal_gtf, canonical_transcripts={"TP53": "ENST001"}
        )
        row = result.loc["bp1"]
        assert row["is_canonical"] == True  # noqa: E712

    def test_canonical_flag_false_when_no_match(self, minimal_gtf):
        bf = make_bf([
            {"name": "bp1", "chrom": "chr17", "start": 1500, "end": 1501, "strand": "+"},
        ])
        result = annotate_genes(
            bf, minimal_gtf, canonical_transcripts={"TP53": "ENST999"}
        )
        row = result.loc["bp1"]
        assert row["is_canonical"] == False  # noqa: E712
