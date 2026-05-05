"""CI centre-alignment of breakpoint positions.

Mirrors R's align_breakpoints() — adjusts nominal VCF positions to the
centre of the confidence interval window. Operates on a BreakpointFrame
(in-place equivalent) and returns a modified copy.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from svanno.core import BreakpointFrame


def align_breakpoints(
    bf: BreakpointFrame,
    align: str = "centre",
    is_higher_breakend: pd.Series | None = None,
) -> BreakpointFrame:
    """Return a copy of bf with breakpoint positions centred within their CI.

    Only applicable when the frame was parsed with nominal_position=True
    and CI metadata is available. This function re-centres the nominal
    position within [start + cistartoffset, start + cistartoffset + ciwidth].

    Mirrors R's align_breakpoints().
    """
    if align != "centre":
        raise NotImplementedError("Only 'centre' alignment is implemented.")

    if len(bf) == 0:
        return bf

    df = bf.df.copy()

    if "_cistartoffset" not in df.columns or "_ciwidth" not in df.columns:
        raise ValueError(
            "BreakpointFrame has no CI metadata columns. "
            "Parse with nominal_position=True to retain CI for alignment."
        )

    ciso = df["_cistartoffset"].fillna(0).astype(float)
    ciw = df["_ciwidth"].fillna(0).astype(float)

    # Determine which breakend is "higher" (used to break ties at midpoint)
    if is_higher_breakend is None:
        partner_col = df.get("partner", pd.Series(index=df.index, dtype=object))
        is_higher_breakend = df.index > partner_col.fillna("")

    # Orientation of each pair: same strand → opposite direction adjustment
    same_strand_pairs = pd.Series(False, index=df.index)
    if "partner" in df.columns:
        partner_strands = df["strand"].reindex(df["partner"].values, fill_value="*")
        partner_strands.index = df.index
        same_strand_pairs = df["strand"] == partner_strands

    # Target position = nominal + ci_start_offset + ci_width / 2
    ci_target = df["start"] + ciso + ciw / 2.0
    adjust_by = ci_target - df["start"]

    # Rounding: higher breakend in same-strand pair rounds up; others round down
    round_up = is_higher_breakend & same_strand_pairs
    adjust_rounded = np.where(round_up, np.ceil(adjust_by), np.floor(adjust_by)).astype(int)

    # Only adjust records that have non-zero adjustment
    needs_adjust = adjust_rounded != 0
    df.loc[needs_adjust, "start"] += adjust_rounded[needs_adjust]
    df.loc[needs_adjust, "end"] = df.loc[needs_adjust, "start"] + 1

    # Update CI to be relative to new position
    df["_cistartoffset"] = (ciso - adjust_rounded).astype(int)

    return BreakpointFrame(df)
