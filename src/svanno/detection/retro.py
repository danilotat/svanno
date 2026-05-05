"""Retroposed transcript insertion detection — deprecated stub.

The implementation has been moved to the dedicated svaRetro package.
This stub is included for API compatibility only.
"""

from __future__ import annotations

import warnings

from svanno.core import BreakpointFrame


def rt_detect(
    bf: BreakpointFrame,
    genes,
    maxgap: int = 100,
    minscore: float = 0.3,
):
    """Detect retroposed transcript insertions.

    .. deprecated::
        This function is deprecated. Consider the dedicated svaRetro package.

    Mirrors R's rtDetect() from eventDetection.R.
    """
    warnings.warn(
        "rt_detect() is deprecated and not fully implemented. "
        "Consider the dedicated svaRetro package.",
        DeprecationWarning,
        stacklevel=2,
    )
    return None
