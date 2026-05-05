"""Reference sequence extraction around breakpoints.

Mirrors R's extractReferenceSequence() and extractBreakpointSequence().
Uses pyfaidx for FASTA access.
"""

from __future__ import annotations

import math

import pandas as pd

from svanno._util import reverse_complement
from svanno.core import BreakpointFrame
from svanno.ops.partner import partner

try:
    import pyfaidx
except ImportError as e:
    raise ImportError("pyfaidx is required: pip install pyfaidx") from e


def _constrict(bf: BreakpointFrame, pgr: BreakpointFrame) -> pd.Series:
    """Reduce CI-widened intervals to a single nominal position (0-based).

    Mirrors R's .constrict(): the "lower" breakend rounds down to floor(midpoint),
    the "higher" breakend rounds up to ceil(midpoint).
    """
    df = bf.df
    pdf = pgr.df

    mid = (df["start"] + df["end"]) / 2.0

    # lower breakend = smaller chrom/pos or '-' strand; rounds down
    is_lower = (
        (df["chrom"] < pdf["chrom"])
        | ((df["chrom"] == pdf["chrom"]) & (df["start"] <= pdf["start"]))
        | (df["strand"] == "-")
    )
    pos = pd.Series(
        [math.floor(m) if lo else math.ceil(m) for m, lo in zip(mid, is_lower)],
        index=df.index,
        dtype="int64",
    )
    return pos


def _fetch_seq(fasta: pyfaidx.Fasta, chrom: str, start: int, end: int) -> str:
    """Fetch sequence from fasta (0-based half-open). Pads with N at boundaries."""
    try:
        chrom_len = len(fasta[chrom])
    except KeyError:
        return "N" * max(0, end - start)

    clamped_start = max(0, start)
    clamped_end = min(chrom_len, end)

    left_pad = "N" * max(0, clamped_start - start)
    right_pad = "N" * max(0, end - clamped_end)

    if clamped_start >= clamped_end:
        seq = ""
    else:
        seq = str(fasta[chrom][clamped_start:clamped_end])

    return left_pad + seq + right_pad


def extract_reference_sequence(
    bf: BreakpointFrame,
    fasta: pyfaidx.Fasta,
    anchored_bases: int,
    following_bases: int = 0,
) -> pd.Series:
    """Return reference sequence around each breakend.

    For '+' strand: returns [pos - anchored_bases + 1 .. pos + following_bases]
    For '-' strand: returns RC of [pos - following_bases .. pos + anchored_bases]
    where pos is the 0-based nominal breakend position.

    Mirrors R's extractReferenceSequence().
    """
    pgr = partner(bf)
    nom_pos = _constrict(bf, pgr)
    df = bf.df

    seqs = []
    for name, strand, chrom, pos in zip(
        df.index, df["strand"], df["chrom"], nom_pos
    ):
        if strand == "+":
            # Left anchor: bases ending at pos (inclusive); pos is last base of left segment
            seq_start = pos - anchored_bases + 1
            seq_end = pos + following_bases + 1
            seq = _fetch_seq(fasta, chrom, seq_start, seq_end)
        elif strand == "-":
            # Right anchor: bases starting at pos
            seq_start = pos - following_bases
            seq_end = pos + anchored_bases
            seq = _fetch_seq(fasta, chrom, seq_start, seq_end)
            seq = reverse_complement(seq)
        else:
            seq = "N" * (anchored_bases + following_bases)
        seqs.append(seq)

    return pd.Series(seqs, index=df.index, dtype="object")


def extract_breakpoint_sequence(
    bf: BreakpointFrame,
    fasta: pyfaidx.Fasta,
    anchored_bases: int,
    remote_bases: int | None = None,
) -> pd.Series:
    """Return breakpoint sequence: anchor + ins_seq + RC(remote anchor).

    Mirrors R's extractBreakpointSequence().
    """
    if remote_bases is None:
        remote_bases = anchored_bases

    pgr = partner(bf)
    df = bf.df
    pdf = pgr.df

    nom_pos = _constrict(bf, pgr)
    nom_pos_partner = _constrict(pgr, bf)

    seqs = []
    for i, name in enumerate(df.index):
        strand = df.at[name, "strand"]
        chrom = df.at[name, "chrom"]
        pos = nom_pos.iloc[i]

        ins_seq = df.at[name, "ins_seq"] or ""

        pname = pdf.index[i]
        p_strand = pdf.at[pname, "strand"]
        p_chrom = pdf.at[pname, "chrom"]
        p_pos = nom_pos_partner.iloc[i]

        # Anchor sequence
        anchor_seq = extract_reference_sequence(
            bf[name], fasta, anchored_bases, following_bases=0
        ).iloc[0]

        # Remote anchor sequence (from partner, then RC)
        remote_anchor = extract_reference_sequence(
            pgr[pname], fasta, remote_bases, following_bases=0
        ).iloc[0]
        remote_anchor_rc = reverse_complement(remote_anchor)

        seqs.append(anchor_seq + ins_seq + remote_anchor_rc)

    return pd.Series(seqs, index=df.index, dtype="object")
