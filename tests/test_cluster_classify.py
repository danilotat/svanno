"""Tests for cluster_resolved_type()."""

from __future__ import annotations

import pandas as pd
import pytest

from svanno.core import BreakpointFrame
from svanno.ops.classify import cluster_resolved_type

from conftest import ctx_pair, del_pair, inv_pair, make_bf


class TestClusterResolvedTypeErrors:
    def test_missing_cluster_id_raises(self):
        bf = make_bf(del_pair("a1", "a2", "chr1", 1_000, 5_000))
        with pytest.raises(ValueError, match="cluster_id"):
            cluster_resolved_type(bf)


class TestSingletonClusters:
    def test_deletion(self):
        bf = make_bf(del_pair("a1", "a2", "chr1", 1_000, 10_000), {"a1": 0, "a2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "DEL"
        assert result["a2"] == "DEL"

    def test_duplication(self):
        rows = [
            {"name": "a1", "chrom": "chr1", "start": 1_000, "end": 1_001, "strand": "-", "partner": "a2"},
            {"name": "a2", "chrom": "chr1", "start": 10_000, "end": 10_001, "strand": "+", "partner": "a1"},
        ]
        bf = make_bf(rows, {"a1": 0, "a2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "DUP"

    def test_inversion(self):
        bf = make_bf(inv_pair("a1", "a2", "chr1", 1_000, 10_000, strand="+"), {"a1": 0, "a2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "INV"

    def test_ctx(self):
        bf = make_bf(ctx_pair("a1", "a2", "chr1", 1_000, "chr2", 5_000), {"a1": 0, "a2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "UNBAL_TRANS"

    def test_line_insertion_override(self):
        rows = del_pair("a1", "a2", "chr1", 1_000, 10_000)
        df = pd.DataFrame(rows).set_index("name")
        df["ins_len"] = pd.array([None, None], dtype="Int64")
        df["cluster_id"] = 0
        df["in_line_element"] = True
        result = cluster_resolved_type(BreakpointFrame(df))
        assert result["a1"] == "LINE_INSERTION"

    def test_unpaired_breakend_is_incomplete(self):
        rows = [{"name": "a1", "chrom": "chr1", "start": 1_000, "end": 1_001, "strand": "+"}]
        df = pd.DataFrame(rows).set_index("name")
        df["cluster_id"] = 0
        result = cluster_resolved_type(BreakpointFrame(df))
        assert result["a1"] == "INCOMPLETE"


class TestTwoSvClusters:
    def test_recip_inv(self):
        # SV1: pos 1000 (+) and 6000 (+); SV2: pos 3000 (-) and 8000 (-)
        # Sorted: 1000(sv1), 3000(sv2), 6000(sv1), 8000(sv2) → interleaved
        rows = (
            inv_pair("a1", "a2", "chr1", 1_000, 6_000, strand="+")
            + inv_pair("b1", "b2", "chr1", 3_000, 8_000, strand="-")
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "RECIP_INV"
        assert result["b1"] == "RECIP_INV"

    def test_recip_inv_not_classified_when_not_interleaved(self):
        # SV1 entirely contains SV2's interval → no interleaving → COMPLEX
        rows = (
            inv_pair("a1", "a2", "chr1", 1_000, 9_000, strand="+")
            + inv_pair("b1", "b2", "chr1", 3_000, 6_000, strand="-")
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "COMPLEX"

    def test_recip_trans(self):
        rows = (
            ctx_pair("a1", "a2", "chr1", 1_000, "chr2", 5_000)
            + ctx_pair("b1", "b2", "chr2", 10_000, "chr1", 20_000)
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "RECIP_TRANS"

    def test_templated_ins(self):
        # Three distinct chromosomes → TEMPLATED_INS
        rows = (
            ctx_pair("a1", "a2", "chr1", 1_000, "chr2", 5_000)
            + ctx_pair("b1", "b2", "chr2", 10_000, "chr3", 20_000)
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "TEMPLATED_INS"

    def test_two_deletions_on_same_chrom_is_complex(self):
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr1", 4_000, 5_000)
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "COMPLEX"


class TestMultiSvClusters:
    def test_three_svs_is_complex(self):
        rows = (
            del_pair("a1", "a2", "chr1", 1_000, 2_000)
            + del_pair("b1", "b2", "chr1", 3_000, 4_000)
            + del_pair("c1", "c2", "chr1", 5_000, 6_000)
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 0, "b2": 0, "c1": 0, "c2": 0})
        result = cluster_resolved_type(bf)
        assert (result == "COMPLEX").all()

    def test_multiple_clusters_classified_independently(self):
        rows = (
            del_pair("a1", "a2", "chr1", 1_000, 2_000)
            + ctx_pair("b1", "b2", "chr1", 10_000, "chr2", 20_000)
        )
        bf = make_bf(rows, {"a1": 0, "a2": 0, "b1": 1, "b2": 1})
        result = cluster_resolved_type(bf)
        assert result["a1"] == "DEL"
        assert result["b1"] == "UNBAL_TRANS"
