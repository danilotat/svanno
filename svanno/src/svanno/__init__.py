"""svanno — Structural variant annotation toolkit.

Python reimplementation of the Bioconductor StructuralVariantAnnotation R package.

Core concept: every structural variant is represented as a pair of breakends
stored in a BreakpointFrame (pandas DataFrame wrapper). Each breakend has a
'partner' field linking to its counterpart.

Coordinate convention: 0-based half-open (BED/pyranges style).
VCF POS (1-based) is converted on parse; output adds 1 back.
"""

from svanno.core import BreakpointFrame
from svanno.detection.ins_dup import find_ins_dup_overlaps
from svanno.detection.numt import numt_detect
from svanno.detection.retro import rt_detect
from svanno.detection.transitive import find_transitive_calls
from svanno.io.bedpe import read_bedpe, to_bedpe_df, write_bedpe
from svanno.io.vcf import (
    breakend_ranges,
    breakpoint_ranges,
    is_structural,
    is_symbolic,
)
from svanno.io.vcf_write import breakpoint_frame_to_vcf
from svanno.ops.align import align_breakpoints
from svanno.ops.classify import simple_event_length, simple_event_type
from svanno.ops.overlaps import count_breakpoint_overlaps, find_breakpoint_overlaps
from svanno.ops.partner import has_partner, partner
from svanno.seq.extract import extract_breakpoint_sequence, extract_reference_sequence
from svanno.seq.homology import calculate_reference_homology

__version__ = "0.1.0"
__all__ = [
    "BreakpointFrame",
    # IO
    "breakpoint_ranges",
    "breakend_ranges",
    "is_structural",
    "is_symbolic",
    "to_bedpe_df",
    "read_bedpe",
    "write_bedpe",
    "breakpoint_frame_to_vcf",
    # Ops
    "partner",
    "has_partner",
    "simple_event_type",
    "simple_event_length",
    "find_breakpoint_overlaps",
    "count_breakpoint_overlaps",
    "align_breakpoints",
    # Seq
    "extract_reference_sequence",
    "extract_breakpoint_sequence",
    "calculate_reference_homology",
    # Detection
    "find_transitive_calls",
    "find_ins_dup_overlaps",
    "numt_detect",
    "rt_detect",
]
