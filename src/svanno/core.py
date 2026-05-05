"""Core data model: BreakpointFrame.

A BreakpointFrame wraps a pandas DataFrame where each row is a **breakend**
and the index holds unique breakend IDs (equivalent to names(gr) in R GRanges).

Coordinate convention: **0-based half-open** (BED/pyranges style).
VCF POS (1-based) is converted on parse; output to VCF adds 1 back.
For a precise call, end = start + 1. CI-widened intervals have end = start + ci_width.

This differs from the R package which uses 1-based closed GRanges internally.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    import pyranges as pr

# Columns that must be present in every BreakpointFrame
REQUIRED_COLUMNS: list[str] = ["chrom", "start", "end", "strand"]

# Full schema with dtypes
SCHEMA: dict[str, str] = {
    "chrom": "object",
    "start": "int64",
    "end": "int64",
    "strand": "object",
    "partner": "object",
    "source_id": "object",
    "svtype": "object",
    "sv_len": "Int64",
    "ins_seq": "object",
    "ins_len": "Int64",
    "event": "object",
    "hom_len": "Int64",
    "ref": "object",
    "alt": "object",
    "qual": "float64",
    "filter": "object",
}


class BreakpointFrame:
    """Paired-breakend representation of structural variants.

    The underlying DataFrame uses the breakend name as its index.
    Coordinates are 0-based half-open (BED convention).
    """

    def __init__(self, df: pd.DataFrame) -> None:
        self._df = df

    # ------------------------------------------------------------------
    # Constructors
    # ------------------------------------------------------------------

    @classmethod
    def empty(cls) -> BreakpointFrame:
        df = pd.DataFrame(
            {col: pd.array([], dtype=dtype) for col, dtype in SCHEMA.items()}
        )
        df.index = pd.Index([], dtype="object", name="name")
        return cls(df)

    @classmethod
    def from_df(cls, df: pd.DataFrame) -> BreakpointFrame:
        """Build from an already-constructed DataFrame."""
        bf = cls(df.copy())
        return bf

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------

    @property
    def df(self) -> pd.DataFrame:
        return self._df

    def __len__(self) -> int:
        return len(self._df)

    def __repr__(self) -> str:
        return f"BreakpointFrame({len(self._df)} breakends)\n{self._df[REQUIRED_COLUMNS + ['partner', 'svtype']].to_string()}"

    def __getitem__(self, key) -> BreakpointFrame:
        """Row selection by boolean mask, label list, or index array."""
        subset = self._df.loc[key]
        if isinstance(subset, pd.Series):
            subset = subset.to_frame().T
        return BreakpointFrame(subset)

    # ------------------------------------------------------------------
    # Interop
    # ------------------------------------------------------------------

    def to_pyranges(self) -> pr.PyRanges:
        """Return a PyRanges view (Chromosome, Start, End, Strand, Name)."""
        import pyranges as pr

        df = self._df.copy()
        df = df.rename(columns={"chrom": "Chromosome", "start": "Start", "end": "End"})
        df["Strand"] = df["strand"]
        df["Name"] = df.index
        return pr.PyRanges(df)

    def concat(self, other: BreakpointFrame) -> BreakpointFrame:
        """Row-concatenate two BreakpointFrames."""
        combined = pd.concat([self._df, other._df])
        if combined.index.duplicated().any():
            raise ValueError("Duplicate breakend names after concatenation.")
        return BreakpointFrame(combined)

    # ------------------------------------------------------------------
    # Validation
    # ------------------------------------------------------------------

    def validate(self, allow_single_breakends: bool = True) -> None:
        """Raise ValueError if structural invariants are violated."""
        df = self._df

        if df.index.duplicated().any():
            dups = df.index[df.index.duplicated()].tolist()
            raise ValueError(f"Duplicate breakend names: {dups}")

        if df.index.isnull().any():
            raise ValueError("Index contains null values.")

        if "partner" not in df.columns:
            return

        non_na_partners = df["partner"].dropna()

        missing = non_na_partners[~non_na_partners.isin(df.index)]
        if len(missing):
            raise ValueError(
                f"partner values not found in index: {missing.tolist()[:5]}"
            )

        # Symmetry check
        asymmetric = []
        for name, p in non_na_partners.items():
            back = df.at[p, "partner"]
            if pd.isna(back) or back != name:
                asymmetric.append((name, p, back))
        if asymmetric:
            raise ValueError(
                f"Non-symmetric partner relationships (first 3): {asymmetric[:3]}"
            )

        if not allow_single_breakends and df["partner"].isna().any():
            missing_partner = df.index[df["partner"].isna()].tolist()
            raise ValueError(
                f"Single breakends not allowed: {missing_partner[:5]}"
            )

    def filter(self, mask: pd.Series | np.ndarray) -> BreakpointFrame:
        """Return subset using a boolean mask aligned to the DataFrame index."""
        return BreakpointFrame(self._df.loc[mask])
