"""Reference homology calculation using Smith-Waterman alignment.

Mirrors R's calculateReferenceHomology().
Uses parasail for C-accelerated Smith-Waterman.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.partner import partner
from svanno.seq.extract import extract_breakpoint_sequence, extract_reference_sequence

try:
    import parasail
except ImportError as e:
    raise ImportError("parasail is required: pip install parasail") from e

try:
    import pyfaidx
except ImportError as e:
    raise ImportError("pyfaidx is required: pip install pyfaidx") from e


def _parse_cigar(cigar_bytes: bytes) -> dict[str, int]:
    """Parse parasail CIGAR bytes into operation counts."""
    counts: dict[str, int] = {"M": 0, "I": 0, "D": 0, "S": 0, "H": 0}
    if not cigar_bytes:
        return counts
    text = cigar_bytes.decode("ascii") if isinstance(cigar_bytes, bytes) else cigar_bytes
    for m in re.finditer(r"(\d+)([MIDNSHPX=])", text):
        length, op = int(m.group(1)), m.group(2)
        counts[op] = counts.get(op, 0) + length
    return counts


def _sw_stats(
    query: str,
    ref: str,
    matrix: parasail.Matrix,
    gap_open: int,
    gap_extend: int,
) -> dict:
    """Run Smith-Waterman and return alignment stats."""
    if not query or not ref:
        return {"length": 0, "score": 0, "n_ins": 0, "n_dels": 0}

    result = parasail.sw_trace_striped_16(query, ref, gap_open, gap_extend, matrix)
    cigar = _parse_cigar(result.cigar.decode)
    return {
        "length": result.len_ref,
        "score": result.score,
        "n_ins": cigar.get("I", 0),
        "n_dels": cigar.get("D", 0),
    }


def calculate_reference_homology(
    bf: BreakpointFrame,
    fasta: pyfaidx.Fasta,
    anchor_length: int = 300,
    margin: int = 5,
    match: int = 2,
    mismatch: int = -6,
    gap_opening: int = 5,
    gap_extension: int = 3,
) -> pd.DataFrame:
    """Compute microhomology statistics for each breakend.

    Returns DataFrame with columns:
      exact_hom_len     – length of exact sequence homology
      inexact_hom_len   – length of inexact (mismatched) homology
      inexact_score     – Smith-Waterman score of the inexact alignment

    Mirrors R's calculateReferenceHomology().
    """
    df = bf.df
    pgr = partner(bf)
    pdf = pgr.df

    # Per-breakend anchor length capped by sv_len
    sv_len_abs = df["sv_len"].abs().fillna(np.inf)
    a_lengths = np.minimum(
        anchor_length,
        (sv_len_abs + 1).clip(upper=anchor_length).astype(int),
    )

    inexact_matrix = parasail.matrix_create("ACGTN", match, mismatch)
    exact_penalty = -anchor_length * match
    exact_matrix = parasail.matrix_create("ACGTN", match, exact_penalty)

    bp_length = anchor_length + margin

    inexact_hom_lens = np.zeros(len(df), dtype=float)
    inexact_scores = np.zeros(len(df), dtype=float)
    exact_hom_lens = np.zeros(len(df), dtype=float)

    for i, name in enumerate(df.index):
        a_len = int(a_lengths.iloc[i])

        # Anchor sequence: bases ending at breakend, with trailing Ns removed
        anchor_seq_raw = extract_reference_sequence(
            bf[name], fasta, a_len, following_bases=0
        ).iloc[0]
        # Strip trailing Ns (R: sub(".*N", "", anchor_seq))
        anchor_seq = re.sub(r"N.*", "", anchor_seq_raw)

        # Breakpoint sequence
        var_seq = extract_breakpoint_sequence(
            bf[name], fasta, a_len
        ).iloc[0]

        # Non-breakpoint reference continuation
        nonbp_seq = extract_reference_sequence(
            bf[name], fasta, anchored_bases=0, following_bases=bp_length
        ).iloc[0]
        ref_seq = anchor_seq + nonbp_seq

        if not var_seq or not ref_seq:
            continue

        # Inexact homology
        stats = _sw_stats(var_seq, ref_seq, inexact_matrix, gap_opening, gap_extension)
        ihomlen = stats["length"] - a_len - stats["n_dels"] - stats["n_ins"]
        inexact_hom_lens[i] = max(0, ihomlen)
        inexact_scores[i] = stats["score"]

        # Exact homology: use extreme mismatch penalty to force exact-only extension
        exact_stats = _sw_stats(var_seq, ref_seq, exact_matrix, gap_opening, gap_extension)
        ehomlen = exact_stats["score"] // match if match > 0 else 0
        exact_hom_lens[i] = max(0, ehomlen)

    # Sum across breakend pairs (each breakend contributes half)
    # Mirror R's logic: inexact_bp_hom_len = ihomlen + ihomlen[partner ordinal]
    inexact_paired = np.zeros(len(df), dtype=float)
    exact_paired = np.zeros(len(df), dtype=float)

    for i, name in enumerate(df.index):
        pid = df.at[name, "partner"] if "partner" in df.columns else None
        if pid and pid in df.index:
            j = df.index.get_loc(pid)
            inexact_paired[i] = inexact_hom_lens[i] + inexact_hom_lens[j]
            exact_paired[i] = exact_hom_lens[i] + exact_hom_lens[j]
        else:
            inexact_paired[i] = inexact_hom_lens[i]
            exact_paired[i] = exact_hom_lens[i]

    return pd.DataFrame(
        {
            "exact_hom_len": exact_paired.astype(int),
            "inexact_hom_len": inexact_paired.astype(int),
            "inexact_score": inexact_scores,
        },
        index=df.index,
    )
