"""NUMT (Nuclear Mitochondrial DNA) fusion detection — deprecated stub.

The implementation has been moved to the dedicated svaNumt package.
This stub is included for API compatibility only.
"""

from __future__ import annotations

import warnings

from svanno.core import BreakpointFrame


def numt_detect(
    bf: BreakpointFrame,
    non_standard_chromosomes: bool = False,
    max_ins_dist: int = 1000,
) -> BreakpointFrame:
    """Detect NUMT fusion events.

    .. deprecated::
        This function is deprecated. Consider the dedicated svaNumt package.

    Mirrors R's numtDetect() from eventDetection.R.
    """
    warnings.warn(
        "numt_detect() is deprecated and not fully implemented. "
        "Consider the dedicated svaNumt package.",
        DeprecationWarning,
        stacklevel=2,
    )
    # Return empty frame as stub
    return BreakpointFrame.empty()
