"""Per-breakend gene and transcript annotation (LINX Stage 1).

Intersects BreakpointFrame breakends with a gene model (GTF/GFF) to produce
a tidy DataFrame with one row per (breakend, transcript) pair.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from svanno.core import BreakpointFrame

_GENE_HIT_COLUMNS: list[str] = [
    "gene",
    "transcript",
    "is_canonical",
    "region_type",
    "coding_type",
    "exon_rank",
    "exon_phase",
    "is_disruptive",
    "biotype",
    "dist_to_splice",
]


def annotate_genes(
    bf: BreakpointFrame,
    gtf_path: str | Path,
    canonical_transcripts: dict[str, str] | None = None,
    upstream_distance: int = 100_000,
    downstream_distance: int = 10_000,
) -> pd.DataFrame:
    """Intersect breakends with gene models.

    Returns a tidy DataFrame indexed by breakend name with columns:
    gene, transcript, is_canonical, region_type, coding_type, exon_rank,
    exon_phase, is_disruptive, biotype, dist_to_splice.
    One row per (breakend, transcript) pair.

    Parameters
    ----------
    bf:
        Input breakpoints.
    gtf_path:
        Path to a GTF file (plain or gzip-compressed).
    canonical_transcripts:
        Optional override mapping of gene_symbol → transcript_id.  When
        omitted, canonical isoforms are detected automatically from the
        MANE_Select tag in the GENCODE GTF.
    upstream_distance:
        Window (bp) upstream of the transcript TSS annotated as UPSTREAM.
    downstream_distance:
        Window (bp) downstream of the transcript TES annotated as DOWNSTREAM.
    """
    import pyranges as pr

    df = bf.df
    if len(df) == 0:
        return _empty_gene_hits()

    gtf_df = pr.read_gtf(str(gtf_path)).df

    tx_df = gtf_df[gtf_df["Feature"] == "transcript"].copy()
    exon_df = gtf_df[gtf_df["Feature"] == "exon"].copy()
    cds_df = gtf_df[gtf_df["Feature"] == "CDS"].copy()

    if len(tx_df) == 0:
        return _empty_gene_hits()

    # Build canonical map from GENCODE MANE_Select tags; user dict takes precedence.
    gtf_canonical = _canonical_from_mane_select(tx_df)
    if canonical_transcripts:
        gtf_canonical.update(canonical_transcripts)
    canonical_transcripts = gtf_canonical

    # ------------------------------------------------------------------
    # Build fast lookup tables indexed by transcript_id
    # ------------------------------------------------------------------
    exon_by_tx = _build_feature_lookup(exon_df, "exon_number")
    cds_by_tx = _build_feature_lookup(cds_df, "frame")

    # ------------------------------------------------------------------
    # Create transcript intervals extended by upstream/downstream windows
    # so a single join covers all three region types.
    # ------------------------------------------------------------------
    _TX_COLS = [
        "Chromosome", "Start", "End", "Strand",
        "transcript_id", "gene_name", "transcript_biotype",
    ]
    tx_core = tx_df[_TX_COLS].copy().rename(columns={
        "gene_name": "_gene",
        "transcript_biotype": "_biotype",
    })
    # Preserve original transcript bounds for region-type classification
    tx_core["_tx_start"] = tx_core["Start"]
    tx_core["_tx_end"] = tx_core["End"]

    plus = tx_core["Strand"] == "+"
    # Extended Start
    ext_start = tx_core["Start"].copy()
    ext_start[plus] = (tx_core.loc[plus, "Start"] - upstream_distance).clip(lower=0)
    ext_start[~plus] = (tx_core.loc[~plus, "Start"] - downstream_distance).clip(lower=0)
    # Extended End
    ext_end = tx_core["End"].copy()
    ext_end[plus] = tx_core.loc[plus, "End"] + downstream_distance
    ext_end[~plus] = tx_core.loc[~plus, "End"] + upstream_distance
    tx_core["Start"] = ext_start
    tx_core["End"] = ext_end

    # Point intervals for breakends
    bp_pr = pr.PyRanges(pd.DataFrame({
        "Chromosome": df["chrom"].values,
        "Start": df["start"].values,
        "End": (df["start"] + 1).values,
        "breakend_name": df.index.values,
    }))

    hits_pr = bp_pr.join(pr.PyRanges(tx_core), strandedness=None)
    if len(hits_pr) == 0:
        return _empty_gene_hits()

    hits = hits_pr.df.copy()

    # After join: Start/End = breakend coords; _b-suffixed = transcript cols
    # PyRanges renames conflicting columns with _b suffix
    hits = hits.rename(columns={
        "Start_b": "_ext_start",
        "End_b": "_ext_end",
    })

    # ------------------------------------------------------------------
    # For each (breakend, transcript) hit, compute annotation fields
    # ------------------------------------------------------------------
    rows = _annotate_hits(hits, df, exon_by_tx, cds_by_tx, canonical_transcripts)

    if not rows:
        return _empty_gene_hits()

    result = pd.DataFrame(rows)
    result = result.drop_duplicates(subset=["breakend_name", "transcript"])
    result = result.set_index("breakend_name")
    return result[_GENE_HIT_COLUMNS]


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _canonical_from_mane_select(tx_df: pd.DataFrame) -> dict[str, str]:
    """Return gene_name → transcript_id for GENCODE MANE_Select transcripts."""
    if "tag" not in tx_df.columns:
        return {}
    mask = tx_df["tag"].astype(str).str.contains("MANE_Select", na=False)
    mane = tx_df.loc[mask, ["gene_name", "transcript_id"]].dropna()
    return dict(zip(mane["gene_name"], mane["transcript_id"]))


def _build_feature_lookup(
    df: pd.DataFrame,
    extra_col: str | None,
) -> dict[str, list[tuple[int, int, int | None]]]:
    """transcript_id → [(start, end, extra_int), ...] lookup.

    Used for exons (extra_col='exon_number') and CDS (extra_col='frame').
    Values of None or '.' in extra_col are stored as None.
    """
    if len(df) == 0:
        return {}
    if extra_col and extra_col in df.columns:
        extra = df[extra_col]
    else:
        extra = pd.Series([None] * len(df), index=df.index)

    lookup: dict[str, list] = {}
    for tid, start, end, val in zip(
        df["transcript_id"],
        df["Start"].astype(int),
        df["End"].astype(int),
        extra,
    ):
        val_int: int | None
        try:
            val_int = int(val) if val is not None and str(val) != "." else None
        except (ValueError, TypeError):
            val_int = None
        lookup.setdefault(tid, []).append((start, end, val_int))
    return lookup


def _annotate_hits(
    hits: pd.DataFrame,
    df: pd.DataFrame,
    exon_by_tx: dict,
    cds_by_tx: dict,
    canonical_transcripts: dict[str, str] | None,
) -> list[dict]:
    rows = []
    for _, row in hits.iterrows():
        bp_name = row["breakend_name"]
        if bp_name not in df.index:
            continue
        tid = row["transcript_id"]
        gene = row.get("_gene") or row.get("gene_name")
        biotype = row.get("_biotype") or row.get("transcript_biotype")
        tx_strand = row.get("Strand", "+")
        tx_start = int(row["_tx_start"])
        tx_end = int(row["_tx_end"])
        bp_pos = int(df.at[bp_name, "start"])

        if tx_start <= bp_pos < tx_end:
            region_type, exon_rank, in_exon = _get_intragenic_region(
                bp_pos, tid, exon_by_tx
            )
        else:
            region_type = _get_flanking_region(bp_pos, tx_start, tx_end, tx_strand)
            exon_rank = None
            in_exon = False

        dist_to_splice = _dist_to_splice(bp_pos, tid, exon_by_tx)

        coding_type, exon_phase = _get_coding_type(
            bp_pos, tid, region_type, in_exon, biotype, tx_strand, cds_by_tx
        )

        is_disruptive = False
        if biotype == "protein_coding":
            if region_type == "EXONIC":
                is_disruptive = True
            elif dist_to_splice is not None and dist_to_splice <= 2:
                is_disruptive = True

        is_canonical = bool(
            canonical_transcripts and canonical_transcripts.get(gene) == tid
        )

        rows.append({
            "breakend_name": bp_name,
            "gene": gene,
            "transcript": tid,
            "is_canonical": is_canonical,
            "region_type": region_type,
            "coding_type": coding_type,
            "exon_rank": exon_rank,
            "exon_phase": exon_phase,
            "is_disruptive": is_disruptive,
            "biotype": biotype,
            "dist_to_splice": dist_to_splice,
        })
    return rows


def _get_intragenic_region(
    bp_pos: int,
    tid: str,
    exon_by_tx: dict,
) -> tuple[str, int | None, bool]:
    """Return (region_type, exon_rank, in_exon) for a breakend within a transcript."""
    for start, end, enum in exon_by_tx.get(tid, []):
        if start <= bp_pos < end:
            return "EXONIC", enum, True
    return "INTRONIC", None, False


def _get_flanking_region(
    bp_pos: int,
    tx_start: int,
    tx_end: int,
    tx_strand: str,
) -> str:
    """Return UPSTREAM or DOWNSTREAM for a breakend outside a transcript interval."""
    if tx_strand == "+":
        return "UPSTREAM" if bp_pos < tx_start else "DOWNSTREAM"
    # minus strand: higher genomic position = upstream (5')
    return "UPSTREAM" if bp_pos >= tx_end else "DOWNSTREAM"


def _dist_to_splice(bp_pos: int, tid: str, exon_by_tx: dict) -> int | None:
    exons = exon_by_tx.get(tid)
    if not exons:
        return None
    boundaries = []
    for start, end, _ in exons:
        boundaries.extend([start, end])
    return min(abs(bp_pos - b) for b in boundaries)


def _get_coding_type(
    bp_pos: int,
    tid: str,
    region_type: str,
    in_exon: bool,
    biotype: str | None,
    tx_strand: str,
    cds_by_tx: dict,
) -> tuple[str, int | None]:
    """Return (coding_type, exon_phase)."""
    if region_type not in ("EXONIC", "INTRONIC"):
        return "NON_CODING", None

    cdss = cds_by_tx.get(tid, [])
    if not cdss:
        return "NON_CODING", None

    # Check CDS overlap
    for cds_start, cds_end, frame in cdss:
        if cds_start <= bp_pos < cds_end:
            return "CODING", frame

    if not in_exon:
        return "NON_CODING", None

    # In exon but not CDS — determine UTR side
    cds_starts = [c[0] for c in cdss]
    cds_ends = [c[1] for c in cdss]
    if tx_strand == "+":
        coding_type = "UTR5" if bp_pos < min(cds_starts) else "UTR3"
    else:
        coding_type = "UTR5" if bp_pos >= max(cds_ends) else "UTR3"
    return coding_type, None


def _empty_gene_hits() -> pd.DataFrame:
    df = pd.DataFrame(columns=_GENE_HIT_COLUMNS)
    df.index.name = "breakend_name"
    return df
