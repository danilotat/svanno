"""Write BreakpointFrame back to VCF in BND notation.

Mirrors R's breakpointGRangesToVCF().
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from svanno.core import BreakpointFrame
from svanno.ops.partner import partner


def _bnd_alt(
    strand: str,
    ins_seq: str,
    ref: str,
    partner_chrom: str,
    partner_pos_1based: int,
    partner_strand: str,
) -> str:
    """Reconstruct VCF BND ALT string from breakend properties.

    The bracket type encodes the partner strand:
      partner '+' strand → ']' bracket
      partner '-' strand → '[' bracket
    """
    r = ref or "N"
    ins = ins_seq or ""
    bracket = "]" if partner_strand == "+" else "["
    loc = f"{partner_chrom}:{partner_pos_1based}"

    if strand == "+":
        # pre_bases present: format is {ref}{ins}{bracket}{loc}{bracket}
        return f"{r}{ins}{bracket}{loc}{bracket}"
    else:
        # post_bases present: format is {bracket}{loc}{bracket}{ins}{ref}
        return f"{bracket}{loc}{bracket}{ins}{r}"


def breakpoint_frame_to_vcf(
    bf: BreakpointFrame,
    output_path: str | Path,
    reference_name: str = "unknown",
) -> None:
    """Write BreakpointFrame to VCF in BND notation.

    Only paired breakends are written. The output is a minimal VCF with
    a basic header, CHROM/POS/ID/REF/ALT/QUAL/FILTER/INFO columns.
    INFO contains SVTYPE=BND and MATEID pointing to the partner.
    """
    df = bf.df
    pgr = partner(bf)
    pdf = pgr.df

    output_path = Path(output_path)

    header_lines = [
        "##fileformat=VCFv4.2",
        f"##reference={reference_name}",
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">',
        '##INFO=<ID=EVENT,Number=1,Type=String,Description="ID of event associated to breakend">',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    ]

    rows = []
    for name in df.index:
        row = df.loc[name]
        p_row = pdf.loc[name]

        chrom = row["chrom"]
        pos_1based = int(row["start"]) + 1
        ref = row.get("ref") or "N"
        alt = _bnd_alt(
            strand=row["strand"],
            ins_seq=row.get("ins_seq") or "",
            ref=ref,
            partner_chrom=p_row["chrom"],
            partner_pos_1based=int(p_row["start"]) + 1,
            partner_strand=p_row["strand"],
        )
        qual = row.get("qual")
        qual_str = f"{qual:.4g}" if qual is not None and not pd.isna(qual) else "."
        filt = row.get("filter") or "PASS"
        partner_id = row.get("partner") or "."
        event = row.get("event")

        info_parts = ["SVTYPE=BND", f"MATEID={partner_id}"]
        if event and not pd.isna(event):
            info_parts.append(f"EVENT={event}")
        info = ";".join(info_parts)

        rows.append(
            f"{chrom}\t{pos_1based}\t{name}\t{ref}\t{alt}\t{qual_str}\t{filt}\t{info}"
        )

    with open(output_path, "w") as fh:
        for line in header_lines:
            fh.write(line + "\n")
        for line in rows:
            fh.write(line + "\n")
