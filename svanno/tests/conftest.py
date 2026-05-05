"""Shared pytest fixtures."""

from pathlib import Path

import pytest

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
