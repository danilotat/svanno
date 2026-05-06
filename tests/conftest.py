"""Shared pytest fixtures."""

from pathlib import Path

import pandas as pd
import pytest

from svanno.core import BreakpointFrame
from svanno.io.vcf import breakpoint_ranges

DATA_DIR = Path(__file__).parent / "data"


@pytest.fixture
def simple_vcf():
    return DATA_DIR / "simple.vcf"


@pytest.fixture
def gridss_vcf():
    return DATA_DIR / "gridss.vcf"


@pytest.fixture
def gridss_bf(gridss_vcf):
    return breakpoint_ranges(gridss_vcf, ignore_unknown_symbolic_alleles=True)


@pytest.fixture
def simple_bf(simple_vcf):
    return breakpoint_ranges(simple_vcf, ignore_unknown_symbolic_alleles=True)


@pytest.fixture
def delly_vcf():
    return DATA_DIR / "delly-0.6.8.vcf"


@pytest.fixture
def manta_vcf():
    return DATA_DIR / "manta-1.1.1.vcf"


@pytest.fixture
def pindel_vcf():
    return DATA_DIR / "pindel-0.2.5b6.vcf"


@pytest.fixture
def tigra_vcf():
    return DATA_DIR / "tigra-0.3.7.vcf"


@pytest.fixture
def vcf42_vcf():
    return DATA_DIR / "vcf4.2.example.sv.vcf"


@pytest.fixture
def representations_vcf():
    return DATA_DIR / "representations.vcf"


# ---------------------------------------------------------------------------
# Shared SV construction helpers (used by test_cluster, test_cluster_classify,
# test_gene_annotation)
# ---------------------------------------------------------------------------

def make_bf(rows: list[dict], cluster_id_map: dict[str, int] | None = None) -> BreakpointFrame:
    """Build a BreakpointFrame from a list of row dicts keyed by 'name'."""
    df = pd.DataFrame(rows).set_index("name")
    if "partner" not in df.columns:
        df["partner"] = None
    if "ins_len" not in df.columns:
        df["ins_len"] = pd.array([None] * len(df), dtype="Int64")
    if cluster_id_map is not None:
        df["cluster_id"] = pd.Series(cluster_id_map).reindex(df.index)
    return BreakpointFrame(df)


def del_pair(
    name_a: str, name_b: str, chrom: str, pos_a: int, pos_b: int
) -> list[dict]:
    """Two paired breakends representing a deletion (+/- orientation)."""
    return [
        {"name": name_a, "chrom": chrom, "start": pos_a, "end": pos_a + 1,
         "strand": "+", "partner": name_b},
        {"name": name_b, "chrom": chrom, "start": pos_b, "end": pos_b + 1,
         "strand": "-", "partner": name_a},
    ]


def inv_pair(
    name_a: str, name_b: str, chrom: str, pos_a: int, pos_b: int, strand: str = "+"
) -> list[dict]:
    """Two paired breakends representing an inversion (same strand)."""
    return [
        {"name": name_a, "chrom": chrom, "start": pos_a, "end": pos_a + 1,
         "strand": strand, "partner": name_b},
        {"name": name_b, "chrom": chrom, "start": pos_b, "end": pos_b + 1,
         "strand": strand, "partner": name_a},
    ]


def ctx_pair(
    name_a: str, name_b: str,
    chrom_a: str, pos_a: int,
    chrom_b: str, pos_b: int,
) -> list[dict]:
    """Two paired breakends representing an interchromosomal event."""
    return [
        {"name": name_a, "chrom": chrom_a, "start": pos_a, "end": pos_a + 1,
         "strand": "+", "partner": name_b},
        {"name": name_b, "chrom": chrom_b, "start": pos_b, "end": pos_b + 1,
         "strand": "+", "partner": name_a},
    ]


def centromere_bed(entries: list[tuple[str, int, int]], tmp_path: Path) -> Path:
    """Write a minimal centromere BED file and return its path."""
    bed = tmp_path / "centromeres.bed"
    bed.write_text("\n".join(f"{c}\t{s}\t{e}" for c, s, e in entries) + "\n")
    return bed
