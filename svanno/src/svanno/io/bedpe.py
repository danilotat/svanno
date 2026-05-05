"""BEDPE import/export.

Mirrors R's breakpointgr2bedpe() and pairs2breakpointgr().
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.partner import partner


def to_bedpe_df(bf: BreakpointFrame) -> pd.DataFrame:
    """Convert BreakpointFrame to BEDPE-style DataFrame (one row per pair).

    Only the "first in pair" breakend (lower chrom/pos) is included per pair,
    so output is deduplicated.

    Columns: chrom1, start1, end1, chrom2, start2, end2, name, score, strand1, strand2

    Mirrors R's breakpointgr2bedpe().
    """
    df = bf.df
    pgr = partner(bf)
    pdf = pgr.df

    # Determine first-in-pair: lower chromosome alphabetically, then lower start
    is_first = (
        (df["chrom"] < pdf["chrom"])
        | ((df["chrom"] == pdf["chrom"]) & (df["start"] <= pdf["start"]))
    )
    # For same-position pairs keep one by index order
    is_first = is_first | (
        (df["chrom"] == pdf["chrom"])
        & (df["start"] == pdf["start"])
        & (df.index < pdf.index)
    )

    first_df = df[is_first].copy()
    first_partner_df = pdf[is_first].copy()

    bedpe = pd.DataFrame({
        "chrom1": first_df["chrom"].values,
        "start1": first_df["start"].values,
        "end1": first_df["end"].values,
        "chrom2": first_partner_df["chrom"].values,
        "start2": first_partner_df["start"].values,
        "end2": first_partner_df["end"].values,
        "name": first_df.index,
        "score": first_df["qual"].fillna(0).values,
        "strand1": first_df["strand"].values,
        "strand2": first_partner_df["strand"].values,
    })
    return bedpe.reset_index(drop=True)


def write_bedpe(bf: BreakpointFrame, path: str | Path) -> None:
    """Write BreakpointFrame to BEDPE file."""
    bedpe = to_bedpe_df(bf)
    bedpe.to_csv(str(path), sep="\t", index=False, header=True)


def read_bedpe(
    path: str | Path,
    rename_score_to_qual: bool = True,
    placeholder_name: str = "bedpe",
    first_suffix: str = "_1",
    second_suffix: str = "_2",
) -> BreakpointFrame:
    """Read BEDPE file → BreakpointFrame.

    Assigns placeholder names if name column is '.' or missing.
    Mirrors R's pairs2breakpointgr().
    """
    # Peek at first non-comment line to detect whether a header row is present
    with open(str(path)) as fh:
        first_line = next((l for l in fh if not l.startswith("#")), "")
    has_header = first_line.startswith("chrom")

    df = pd.read_csv(
        str(path), sep="\t",
        header=0 if has_header else None,
        comment="#",
    )

    # Detect column count; BEDPE requires at least 6 columns
    col_count = df.shape[1]
    if not has_header:
        bedpe_cols = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
        if col_count >= 7:
            bedpe_cols.append("name")
        if col_count >= 8:
            bedpe_cols.append("score")
        if col_count >= 9:
            bedpe_cols.append("strand1")
        if col_count >= 10:
            bedpe_cols.append("strand2")
        df.columns = bedpe_cols + [f"extra_{i}" for i in range(col_count - len(bedpe_cols))]

    # Ensure name column
    if "name" not in df.columns:
        df["name"] = [f"{placeholder_name}{i}" for i in range(len(df))]
    else:
        dot_mask = df["name"].isin([".", "", None])
        df.loc[dot_mask, "name"] = [
            f"{placeholder_name}{i}" for i in df[dot_mask].index
        ]

    # Ensure score column
    if "score" not in df.columns:
        df["score"] = float("nan")

    # Ensure strand columns
    if "strand1" not in df.columns:
        df["strand1"] = "*"
    if "strand2" not in df.columns:
        df["strand2"] = "*"

    qual_col = "score" if not rename_score_to_qual else "qual"

    rows1, rows2 = [], []
    for _, row in df.iterrows():
        n1 = str(row["name"]) + first_suffix
        n2 = str(row["name"]) + second_suffix
        base = {
            "source_id": str(row["name"]),
            "svtype": None,
            "sv_len": None,
            "ins_seq": None,
            "ins_len": 0,
            "event": None,
            "hom_len": 0,
            "ref": None,
            "alt": None,
            "filter": None,
        }
        r1 = {
            **base,
            "chrom": str(row["chrom1"]),
            "start": int(row["start1"]),
            "end": int(row["end1"]),
            "strand": str(row.get("strand1", "*")),
            "partner": n2,
            qual_col: row.get("score", float("nan")),
        }
        r2 = {
            **base,
            "chrom": str(row["chrom2"]),
            "start": int(row["start2"]),
            "end": int(row["end2"]),
            "strand": str(row.get("strand2", "*")),
            "partner": n1,
            qual_col: row.get("score", float("nan")),
        }
        r1["_name"] = n1
        r2["_name"] = n2
        rows1.append(r1)
        rows2.append(r2)

    all_rows = rows1 + rows2
    if not all_rows:
        return BreakpointFrame.empty()

    result_df = pd.DataFrame(all_rows).set_index("_name")
    result_df.index.name = "name"
    return BreakpointFrame(result_df)
