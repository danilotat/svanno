"""Tests for proximity clustering (cluster_proximity, assign_chromosome_arms)."""

from __future__ import annotations

from svanno.core import BreakpointFrame
from svanno.ops.cluster import assign_chromosome_arms, cluster_proximity

from conftest import centromere_bed, del_pair, make_bf


class TestClusterProximity:
    def test_single_sv_is_own_cluster(self):
        bf = make_bf(del_pair("a1", "a2", "chr1", 1000, 5000))
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] == ids["a2"]

    def test_distant_svs_different_clusters(self):
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr1", 50_000, 51_000)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] == ids["a2"]
        assert ids["b1"] == ids["b2"]
        assert ids["a1"] != ids["b1"]

    def test_proximal_svs_same_cluster(self):
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr1", 4_000, 5_000)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] == ids["b1"]

    def test_boundary_exactly_at_max_proximity(self):
        # min pairwise distance (a2 at 100, b1 at 5100) = 5000 == max_proximity → merge
        rows = del_pair("a1", "a2", "chr1", 0, 100) + del_pair("b1", "b2", "chr1", 5_100, 5_200)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] == ids["b1"]

    def test_boundary_one_over_max_proximity(self):
        # All 4 pairwise distances > 5000: a2 at 100, b1 at 5101 → min = 5001
        rows = del_pair("a1", "a2", "chr1", 0, 100) + del_pair("b1", "b2", "chr1", 5_101, 5_201)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] != ids["b1"]

    def test_transitive_merge(self):
        # A—B proximal, B—C proximal, A—C not proximal → all same cluster
        rows = (
            del_pair("a1", "a2", "chr1", 0, 100)
            + del_pair("b1", "b2", "chr1", 3_000, 3_100)
            + del_pair("c1", "c2", "chr1", 6_000, 6_100)
        )
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] == ids["b1"] == ids["c1"]

    def test_different_chromosomes_separate_clusters(self):
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr2", 1_000, 2_000)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=5_000)
        assert ids["a1"] != ids["b1"]

    def test_empty_frame(self):
        ids = cluster_proximity(BreakpointFrame.empty())
        assert len(ids) == 0

    def test_returns_series_with_correct_index(self):
        bf = make_bf(del_pair("a1", "a2", "chr1", 1_000, 5_000))
        ids = cluster_proximity(bf)
        assert set(ids.index) == {"a1", "a2"}

    def test_cluster_ids_are_sequential_from_zero(self):
        rows = (
            del_pair("a1", "a2", "chr1", 0, 100)
            + del_pair("b1", "b2", "chr2", 0, 100)
            + del_pair("c1", "c2", "chr3", 0, 100)
        )
        bf = make_bf(rows)
        ids = cluster_proximity(bf)
        assert set(ids.unique()) == {0, 1, 2}


class TestClusterProximityWithArms:
    def test_same_arm_merges_when_same_arm(self, tmp_path):
        bed = centromere_bed([("chr1", 50_000, 60_000)], tmp_path)
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr1", 5_000, 6_000)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=10_000, same_arm=True, centromere_bed=bed)
        assert ids["a1"] == ids["b1"]

    def test_same_arm_blocks_merge_across_arms(self, tmp_path):
        bed = centromere_bed([("chr1", 5_000, 6_000)], tmp_path)
        # a on p-arm (pos 1000 < 5000), b on q-arm (pos 9000 > 5000)
        rows = del_pair("a1", "a2", "chr1", 1_000, 2_000) + del_pair("b1", "b2", "chr1", 9_000, 10_000)
        bf = make_bf(rows)
        ids = cluster_proximity(bf, max_proximity=10_000, same_arm=True, centromere_bed=bed)
        assert ids["a1"] != ids["b1"]


class TestAssignChromosomeArms:
    def test_p_arm_before_centromere(self, tmp_path):
        bed = centromere_bed([("chr1", 10_000, 12_000)], tmp_path)
        bf = make_bf([{"name": "x", "chrom": "chr1", "start": 5_000, "end": 5_001, "strand": "+"}])
        assert assign_chromosome_arms(bf, bed)["x"] == "P"

    def test_q_arm_at_or_after_centromere(self, tmp_path):
        bed = centromere_bed([("chr1", 10_000, 12_000)], tmp_path)
        bf = make_bf([{"name": "x", "chrom": "chr1", "start": 15_000, "end": 15_001, "strand": "+"}])
        assert assign_chromosome_arms(bf, bed)["x"] == "Q"

    def test_unknown_chrom_defaults_to_q(self, tmp_path):
        bed = centromere_bed([("chr1", 10_000, 12_000)], tmp_path)
        bf = make_bf([{"name": "x", "chrom": "chrX", "start": 1_000, "end": 1_001, "strand": "+"}])
        assert assign_chromosome_arms(bf, bed)["x"] == "Q"
