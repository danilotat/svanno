"""Partner breakend operations: partner(), has_partner()."""

from __future__ import annotations

import pandas as pd

from svanno.core import BreakpointFrame


def partner(
    bf: BreakpointFrame,
    self_partner_single_breakends: bool = False,
) -> BreakpointFrame:
    """Return a BreakpointFrame of partner breakends (one row per input row).

    Each output row is the partner of the corresponding input row.
    Rows with no partner raise KeyError unless self_partner_single_breakends=True,
    in which case single breakends are their own partner.
    """
    df = bf.df
    if "partner" not in df.columns:
        raise ValueError("BreakpointFrame has no 'partner' column.")

    partner_ids = df["partner"].copy()
    if self_partner_single_breakends:
        partner_ids = partner_ids.fillna(pd.Series(df.index, index=df.index))

    missing = partner_ids[~partner_ids.isin(df.index)]
    if len(missing) > 0:
        raise KeyError(
            f"Partner IDs not found in frame: {missing.tolist()[:5]}"
        )

    result_df = df.loc[partner_ids.values]
    result_df = result_df.copy()
    result_df.index = df.index  # keep original row ordering / names as index
    return BreakpointFrame(result_df)


def has_partner(
    bf: BreakpointFrame,
    self_partner_single_breakends: bool = False,
) -> pd.Series:
    """Return boolean Series: True if breakend has a valid partner in this frame."""
    df = bf.df
    if "partner" not in df.columns:
        return pd.Series(False, index=df.index)

    partner_ids = df["partner"]
    if self_partner_single_breakends:
        return pd.Series(True, index=df.index)

    return partner_ids.notna() & partner_ids.isin(df.index)
