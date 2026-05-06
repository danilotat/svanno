"""Germline SV proximity clustering (LINX Stage 2).

Implements single-linkage clustering of SVs by minimum inter-SV breakend
distance using a union-find data structure.  Equivalent to LINX germline mode.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.partner import has_partner


class _UnionFind:
    """Path-halving union-find with union-by-rank."""

    __slots__ = ("_parent", "_rank")

    def __init__(self, n: int) -> None:
        self._parent = list(range(n))
        self._rank = [0] * n

    def find(self, x: int) -> int:
        while self._parent[x] != x:
            self._parent[x] = self._parent[self._parent[x]]  # path halving
            x = self._parent[x]
        return x

    def union(self, x: int, y: int) -> bool:
        px, py = self.find(x), self.find(y)
        if px == py:
            return False
        if self._rank[px] < self._rank[py]:
            px, py = py, px
        self._parent[py] = px
        if self._rank[px] == self._rank[py]:
            self._rank[px] += 1
        return True


def assign_chromosome_arms(
    bf: BreakpointFrame,
    centromere_bed: str | Path,
) -> pd.Series:
    """Return 'P' or 'Q' arm label for each breakend.

    Breakends with position < centromere start are assigned to the p-arm ('P');
    all others to the q-arm ('Q').  Chromosomes absent from the centromere BED
    default to 'Q'.

    Parameters
    ----------
    bf:
        Input breakpoints.
    centromere_bed:
        BED file with columns chrom, start, end (no header required).
        The minimum start coordinate per chromosome is used as the centromere
        boundary.
    """
    centromeres = pd.read_csv(
        centromere_bed,
        sep="\t",
        header=None,
        comment="#",
        usecols=[0, 1, 2],
        names=["chrom", "start", "end"],
        dtype={"chrom": str, "start": int, "end": int},
    )
    cent_start = centromeres.groupby("chrom")["start"].min()

    df = bf.df
    chroms = df["chrom"].values
    positions = df["start"].values

    arms = []
    for chrom, pos in zip(chroms, positions):
        if chrom in cent_start.index and pos < cent_start[chrom]:
            arms.append("P")
        else:
            arms.append("Q")

    return pd.Series(arms, index=df.index, name="arm", dtype="object")


def cluster_proximity(
    bf: BreakpointFrame,
    max_proximity: int = 5_000,
    same_arm: bool = True,
    centromere_bed: str | Path | None = None,
) -> pd.Series:
    """Germline proximity clustering via union-find.

    Groups SVs whose minimum inter-SV breakend distance is ≤ max_proximity
    on the same chromosome (and optionally the same arm).  Interchromosomal
    SVs (BND/CTX) are additionally grouped when they share the same pair of
    chromosomal arms regardless of distance.

    Returns an integer cluster_id Series indexed by breakend name.  Sequential
    IDs starting from 0 are assigned in the order the cluster roots are first
    encountered.

    Parameters
    ----------
    bf:
        Input breakpoints.  Pairs are identified via the 'partner' column.
    max_proximity:
        Maximum breakend-to-breakend distance (bp) for merging two SVs.
    same_arm:
        When True, only breakends on the same chromosomal arm are compared
        (requires centromere_bed).  Falls back to chromosome-level if
        centromere_bed is None.
    centromere_bed:
        BED with centromere positions.  Required when same_arm=True to
        distinguish p and q arms.
    """
    df = bf.df
    if len(df) == 0:
        return pd.Series(dtype="int64", name="cluster_id")

    # Arm assignments (fallback to uniform 'Q' when centromere data absent)
    if same_arm and centromere_bed is not None:
        arms = assign_chromosome_arms(bf, centromere_bed)
    else:
        arms = pd.Series("Q", index=df.index, dtype="object")

    # ------------------------------------------------------------------
    # Build SV list: one entry per SV pair; single breakends get their own
    # ------------------------------------------------------------------
    hp = has_partner(bf)
    sv_index: dict[str, int] = {}  # breakend_name → sv_idx
    sv_list: list[tuple[str, str | None]] = []  # sv_idx → (bp1, bp2 | None)

    for name in df.index:
        if name in sv_index:
            continue
        if hp.get(name, False) and "partner" in df.columns:
            partner_name = df.at[name, "partner"]
            if pd.notna(partner_name) and partner_name not in sv_index:
                sv_idx = len(sv_list)
                sv_list.append((name, partner_name))
                sv_index[name] = sv_idx
                sv_index[partner_name] = sv_idx
                continue
        sv_idx = len(sv_list)
        sv_list.append((name, None))
        sv_index[name] = sv_idx

    n_svs = len(sv_list)
    uf = _UnionFind(n_svs)

    # ------------------------------------------------------------------
    # For each breakend, record (arm_key, position, sv_idx)
    # Group by arm_key for the sliding-window proximity check
    # ------------------------------------------------------------------
    # arm_key is (chrom, arm) when same_arm else chrom
    by_arm: dict = defaultdict(list)  # arm_key → [(pos, sv_idx)]

    for sv_idx, (bp1, bp2) in enumerate(sv_list):
        chrom1 = df.at[bp1, "chrom"]
        pos1 = int(df.at[bp1, "start"])
        arm1 = arms[bp1]
        key1 = (chrom1, arm1) if same_arm else chrom1
        by_arm[key1].append((pos1, sv_idx))

        if bp2 is not None:
            chrom2 = df.at[bp2, "chrom"]
            pos2 = int(df.at[bp2, "start"])
            arm2 = arms[bp2]
            key2 = (chrom2, arm2) if same_arm else chrom2
            by_arm[key2].append((pos2, sv_idx))

    # Proximity merge: for each arm group, sweep sorted breakends
    for bps in by_arm.values():
        bps_sorted = sorted(bps)  # sort by position
        for i, (pos_i, sv_i) in enumerate(bps_sorted):
            for j in range(i + 1, len(bps_sorted)):
                pos_j, sv_j = bps_sorted[j]
                if pos_j - pos_i > max_proximity:
                    break
                if sv_i != sv_j:
                    uf.union(sv_i, sv_j)

    # ------------------------------------------------------------------
    # Interchromosomal arm-pair grouping (step 4 of germline clustering):
    # BND SVs that share the same pair of chromosomal arms are merged.
    # ------------------------------------------------------------------
    arm_pair_to_svs: dict = defaultdict(list)
    for sv_idx, (bp1, bp2) in enumerate(sv_list):
        if bp2 is None:
            continue
        chrom1, chrom2 = df.at[bp1, "chrom"], df.at[bp2, "chrom"]
        if chrom1 == chrom2:
            continue
        arm1, arm2 = arms[bp1], arms[bp2]
        # Canonical form: sort the pair so lookup is order-independent
        pair = tuple(sorted([(chrom1, arm1), (chrom2, arm2)]))
        arm_pair_to_svs[pair].append(sv_idx)

    for svs_in_pair in arm_pair_to_svs.values():
        for k in range(1, len(svs_in_pair)):
            uf.union(svs_in_pair[0], svs_in_pair[k])

    # ------------------------------------------------------------------
    # Assign sequential cluster IDs
    # ------------------------------------------------------------------
    root_to_cluster: dict[int, int] = {}
    counter = 0
    cluster_ids: dict[str, int] = {}

    for name, sv_idx in sv_index.items():
        root = uf.find(sv_idx)
        if root not in root_to_cluster:
            root_to_cluster[root] = counter
            counter += 1
        cluster_ids[name] = root_to_cluster[root]

    return pd.Series(cluster_ids, dtype="int64", name="cluster_id").reindex(df.index)
