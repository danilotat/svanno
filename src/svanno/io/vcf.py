"""VCF parsing: breakpoint_ranges(), breakend_ranges(), is_structural(), is_symbolic().

Coordinates are 0-based half-open (BED convention) throughout.
VCF POS (1-based) is converted on read; output to VCF adds 1 back.

Supported VCF dialects:
  - Plain indels (non-symbolic, len(REF) != len(ALT))
  - Symbolic DEL / INS / DUP / RPL / UNK
  - Symbolic INV  (generates up to 4 breakends; respects INV3/INV5 flags)
  - BND bracket notation  (]chr:pos] or [chr:pos[)
  - DELLY TRA  (CHR2 + CT INFO fields)
  - TIGRA CTX  (CHR2 + END INFO fields, no direction)
  - Single breakends with '.' ALT  (only via breakend_ranges / unpartnered_breakends=True)
"""

from __future__ import annotations

import re
import warnings
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd

try:
    import cyvcf2
except ImportError as e:
    raise ImportError("cyvcf2 is required: pip install cyvcf2") from e

from svanno._util import _make_unique_names
from svanno.core import SCHEMA, BreakpointFrame

# SV types that are explicitly not structural variant alleles
_SKIP_SVTYPES = frozenset({
    "CNV", "*", "NON_REF",
    "U", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N",
})

_BND_REGEX = re.compile(r"^([ACGTNacgtn]*)([\[\]])([^:\[\]]+):(\d+)([\[\]])([ACGTNacgtn]*)$")


# ---------------------------------------------------------------------------
# Public predicates
# ---------------------------------------------------------------------------

def is_symbolic(vcf_path: str | Path) -> pd.Series:
    """Return boolean Series (index = VCF record ID) indicating symbolic alleles."""
    results = []
    vcf = cyvcf2.VCF(str(vcf_path))
    for v in vcf:
        alt = v.ALT[0] if v.ALT else ""
        results.append({"id": v.ID or ".", "value": _is_symbolic(v.REF, alt)})
    vcf.close()
    df = pd.DataFrame(results)
    return pd.Series(df["value"].values, index=df["id"], dtype=bool)


def is_structural(vcf_path: str | Path) -> pd.Series:
    """Return boolean Series indicating structural variants."""
    results = []
    vcf = cyvcf2.VCF(str(vcf_path))
    for v in vcf:
        alt = v.ALT[0] if v.ALT else ""
        results.append({"id": v.ID or ".", "value": _is_structural(v.REF, alt)})
    vcf.close()
    df = pd.DataFrame(results)
    return pd.Series(df["value"].values, index=df["id"], dtype=bool)


# ---------------------------------------------------------------------------
# Primary entry points
# ---------------------------------------------------------------------------

def breakpoint_ranges(
    vcf_path: str | Path,
    *,
    nominal_position: bool = False,
    placeholder_name: str = "svrecord",
    suffix: str = "_bp",
    info_columns: list[str] | None = None,
    unpartnered_breakends: bool = False,
    infer_missing_breakends: bool = False,
    ignore_unknown_symbolic_alleles: bool = False,
    record_filter: Callable | None = None,
) -> BreakpointFrame:
    """Parse VCF → BreakpointFrame of paired breakends.

    Mirrors R's breakpointRanges(). Coordinates are 0-based half-open.
    """
    return _parse_vcf(
        vcf_path=vcf_path,
        nominal_position=nominal_position,
        placeholder_name=placeholder_name,
        suffix=suffix,
        info_columns=info_columns or [],
        unpartnered_breakends=unpartnered_breakends,
        infer_missing_breakends=infer_missing_breakends,
        ignore_unknown_symbolic_alleles=ignore_unknown_symbolic_alleles,
        record_filter=record_filter,
    )


def breakend_ranges(
    vcf_path: str | Path,
    **kwargs,
) -> BreakpointFrame:
    """Parse VCF → BreakpointFrame of single (unpaired) breakends.

    Mirrors R's breakendRanges() (equivalent to breakpoint_ranges with
    unpartnered_breakends=True).
    """
    return breakpoint_ranges(vcf_path, unpartnered_breakends=True, **kwargs)


# ---------------------------------------------------------------------------
# Internal predicates
# ---------------------------------------------------------------------------

def _is_symbolic(ref: str, alt: str) -> bool:  # ref unused, matches R's .isSymbolic(r, a)
    return bool(alt) and any(c in alt for c in ("<", "[", "]", "."))


def _is_structural(ref: str, alt: str) -> bool:
    if not alt or alt in ("<NON_REF>",):
        return False
    if _is_symbolic(ref, alt):
        return True
    return len(ref) != len(alt)


def _svtype_from_alt(alt: str) -> str | None:
    """Extract SVTYPE from <TYPE> notation in ALT, or return None."""
    m = re.match(r"^<([^>]+)>$", alt)
    if m:
        return m.group(1).split(":")[0]
    return None


def _sv_len(
    pos_0based: int,
    ref: str,
    alt: str,
    svtype: str | None,
    info_svlen,
    info_end,
) -> int | None:
    """Compute SV length. Priority: SVLEN > END-POS > len(ALT)-len(REF)."""
    if info_svlen is not None:
        v = info_svlen
        if isinstance(v, (list, tuple)):
            v = v[0]
        if v is not None:
            return int(v)
    if info_end is not None:
        return int(info_end) - (pos_0based + 1)  # END is 1-based inclusive
    if not _is_symbolic(ref, alt):
        return len(alt) - len(ref)
    return None


def _get_info(variant: cyvcf2.Variant, field: str):
    """Safely get INFO field, returning None if absent or error."""
    try:
        return variant.INFO.get(field)
    except Exception:
        return None


def _ci_params(cipos) -> tuple[int, int]:
    """Parse CIPOS tuple → (cistartoffset, ciwidth). Returns (0, 0) if None."""
    if cipos is None:
        return 0, 0
    if isinstance(cipos, (list, tuple)) and len(cipos) >= 2:
        a, b = int(cipos[0]), int(cipos[1])
        return a, b - a
    return 0, 0


def _apply_ci(start: int, cistartoffset: int, ciwidth: int) -> tuple[int, int]:
    """Return (new_start, new_end) after incorporating CI."""
    new_start = start + cistartoffset
    new_end = new_start + ciwidth + 1
    return new_start, new_end


def _calc_right_ci(
    cistartoffset: np.ndarray,
    ciwidth: np.ndarray,
    svtype: list[str | None],
    svlen: np.ndarray,
    ciend,
    cilen,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute CI for the right (mate) breakend. Mirrors R's .calc_right_confidence_interval."""
    n = len(cistartoffset)
    out_ciso = cistartoffset.copy().astype(float)
    out_ciw = ciwidth.copy().astype(float)

    if ciend is not None:
        for i, ce in enumerate(ciend):
            if ce is not None and len(ce) >= 2:
                a, b = int(ce[0]), int(ce[1])
                out_ciso[i] = a
                out_ciw[i] = b - a

    if cilen is not None:
        for i, cl in enumerate(cilen):
            if cl is not None and len(cl) >= 2:
                stype = svtype[i] if i < len(svtype) else None
                if stype != "INS":
                    a, b = int(cl[0]), int(cl[1])
                    out_ciso[i] += a
                    out_ciw[i] += b - a

    return out_ciso.astype(int), out_ciw.astype(int)


# ---------------------------------------------------------------------------
# Row builder helpers
# ---------------------------------------------------------------------------

def _make_row(
    name: str,
    chrom: str,
    start: int,  # 0-based
    strand: str,
    ref: str,
    alt: str,
    qual: float | None,
    filter_: str | None,
    source_id: str,
    partner: str | None,
    svtype: str | None,
    sv_len: int | None,
    ins_seq: str,
    ins_len: int,
    event: str | None,
    hom_len: int,
    cistartoffset: int,
    ciwidth: int,
    extra: dict | None = None,
) -> dict:
    row = {
        "chrom": chrom,
        "start": start,
        "end": start + 1,
        "strand": strand,
        "partner": partner,
        "source_id": source_id,
        "svtype": svtype,
        "sv_len": sv_len,
        "ins_seq": ins_seq or None,
        "ins_len": ins_len,
        "event": event,
        "hom_len": hom_len,
        "ref": ref,
        "alt": alt,
        "qual": qual,
        "filter": filter_,
        "_cistartoffset": cistartoffset,
        "_ciwidth": ciwidth,
        "_name": name,
    }
    if extra:
        row.update(extra)
    return row


def _rows_to_frame(rows: list[dict], info_columns: list[str]) -> BreakpointFrame:
    if not rows:
        return BreakpointFrame.empty()
    df = pd.DataFrame(rows)
    df = df.set_index("_name")
    df.index.name = "name"
    # Cast standard columns
    for col, dtype in SCHEMA.items():
        if col in df.columns:
            try:
                df[col] = df[col].astype(dtype)
            except (ValueError, TypeError):
                pass
    return BreakpointFrame(df)


# ---------------------------------------------------------------------------
# Main parser
# ---------------------------------------------------------------------------

def _parse_vcf(
    vcf_path: str | Path,
    nominal_position: bool,
    placeholder_name: str,
    suffix: str,
    info_columns: list[str],
    unpartnered_breakends: bool,
    infer_missing_breakends: bool,
    ignore_unknown_symbolic_alleles: bool,
    record_filter: Callable | None,
) -> BreakpointFrame:

    vcf = cyvcf2.VCF(str(vcf_path))
    records: list[dict] = []  # raw VCF record dicts before breakend expansion
    raw_variants: list = []

    for v in vcf:
        if not v.ALT:
            continue
        alt = v.ALT[0]
        if not _is_structural(v.REF, alt):
            continue
        if record_filter is not None and not record_filter(v):
            continue
        if len(v.ALT) > 1:
            warnings.warn(
                f"Multi-allelic record {v.ID!r} at {v.CHROM}:{v.POS} — "
                "only first ALT processed.",
                stacklevel=2,
            )
        raw_variants.append(v)

    vcf.close()

    if not raw_variants:
        return BreakpointFrame.empty()

    # --- Assign unique IDs ---
    ids = _make_unique_names(
        [v.ID for v in raw_variants], placeholder=placeholder_name
    )

    # --- Pre-process shared fields ---
    pre = []
    for vid, v in zip(ids, raw_variants):
        alt = v.ALT[0]
        ref = v.REF
        pos_0based = v.POS - 1  # convert 1-based VCF POS to 0-based
        # Determine svtype
        svtype = v.INFO.get('SVTYPE')
        if not svtype:
            svtype = _svtype_from_alt(alt)
            if svtype is None:
                svtype = _get_info(v, "SVTYPE")
                if isinstance(svtype, bytes):
                    svtype = svtype.decode()
            # Force BND for bracket / single-end notation
            if svtype is not None and "[" in alt or "]" in alt:
                svtype = "BND"
            if alt.startswith(".") or alt.endswith("."):
                svtype = "BND"
            # Strip subtype qualifier (e.g. DEL:ME:ALU → DEL)
            if svtype:
                svtype = svtype.split(":")[0]

        # QUAL / FILTER
        qual = float(v.QUAL) if v.QUAL is not None else None
        filt = v.FILTER if v.FILTER else "PASS"

        # Microhomology / CI
        hom_len = 0
        cistartoffset = 0
        ciwidth = 0

        homseq = _get_info(v, "HOMSEQ")
        if homseq and homseq != ".":
            ciwidth = len(str(homseq))

        homlen = _get_info(v, "HOMLEN")
        if homlen is not None:
            ciwidth = int(homlen)

        hom_len = ciwidth  # HOMLEN stored separately

        cipos = _get_info(v, "CIPOS")
        if cipos is not None:
            a, w = _ci_params(cipos)
            cistartoffset = a
            ciwidth = w

        event = _get_info(v, "EVENT")
        if isinstance(event, bytes):
            event = event.decode()

        svlen = _sv_len(
            pos_0based, ref, alt, svtype,
            _get_info(v, "SVLEN"),
            _get_info(v, "END"),
        )

        # Extra info columns
        extra = {}
        for col in info_columns:
            extra[col] = _get_info(v, col)

        pre.append({
            "vid": vid,
            "v": v,
            "alt": alt,
            "ref": ref,
            "pos": pos_0based,
            "svtype": svtype,
            "qual": qual,
            "filter": filt,
            "hom_len": hom_len,
            "cistartoffset": cistartoffset,
            "ciwidth": ciwidth,
            "event": event,
            "svlen": svlen,
            "extra": extra,
            "processed": False,
        })

    out_rows: list[dict] = []
    processed_flags = [False] * len(pre)

    # --- Skip non-SV symbolic alleles ---
    for i, p in enumerate(pre):
        svtype = p["svtype"]
        if svtype in _SKIP_SVTYPES:
            processed_flags[i] = True
            continue
        svclaim = _get_info(p["v"], "SVCLAIM")
        if svclaim == "D":
            processed_flags[i] = True

    # --- Plain indels ---
    indel_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i]
        and not _is_symbolic(p["ref"], p["alt"])
        and len(p["alt"]) > 0
    ]
    for i in indel_idx:
        processed_flags[i] = True
        if unpartnered_breakends:
            continue
        p = pre[i]
        ref, alt = p["ref"], p["alt"]
        pos = p["pos"]

        # Common prefix length
        lcp = 0
        for a, b in zip(ref.lower(), alt.lower()):
            if a == b:
                lcp += 1
            else:
                break

        sv_len = len(alt) - len(ref)
        ins_seq = alt[lcp:]
        ins_len = len(ins_seq)

        # bp1: last base of common prefix (0-based)
        bp1_start = pos + lcp - 1  # 0-based
        bp2_start = pos + len(ref)  # 0-based: first position after ref span

        n1 = p["vid"] + suffix + "1"
        n2 = p["vid"] + suffix + "2"

        row1 = _make_row(
            name=n1, chrom=p["v"].CHROM, start=bp1_start, strand="+",
            ref=ref, alt=alt, qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n2, svtype=p["svtype"] or "BND",
            sv_len=sv_len, ins_seq=ins_seq, ins_len=ins_len,
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        )
        row2 = _make_row(
            name=n2, chrom=p["v"].CHROM, start=bp2_start, strand="-",
            ref=ref, alt=alt, qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n1, svtype=p["svtype"] or "BND",
            sv_len=sv_len, ins_seq=ins_seq, ins_len=ins_len,
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        )
        out_rows.extend([row1, row2])

    # --- Symbolic DEL / INS / DUP / RPL / UNK ---
    sym_basic_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i]
        and p["svtype"] in ("DEL", "INS", "DUP", "RPL", "UNK")
    ]
    for i in sym_basic_idx:
        processed_flags[i] = True
        if unpartnered_breakends:
            continue
        p = pre[i]
        svtype = p["svtype"]
        pos = p["pos"]  # 0-based
        v = p["v"]

        is_dup = svtype == "DUP"
        is_ins = svtype == "INS"
        is_ukn = svtype == "UNK"

        sv_len = p["svlen"]
        ins_len = abs(sv_len) if (is_ins and sv_len is not None) else 0

        ntlen = _get_info(v, "NTLEN")
        if ntlen is not None:
            ins_len = int(ntlen) if not isinstance(ntlen, (list, tuple)) else int(ntlen[0])

        # Compute end position (0-based, exclusive)
        end_info = _get_info(v, "END")
        if is_ins:
            end_pos_0based = pos  # same position: INS has zero-width span
        elif sv_len is not None:
            end_pos_0based = pos + abs(sv_len)
        elif end_info is not None:
            end_pos_0based = int(end_info) - 1  # END is 1-based inclusive → 0-based
        else:
            warnings.warn(f"Variant {p['vid']!r}: undefined length, skipping.", stacklevel=2)
            continue

        # Breakend positions (0-based)
        if is_dup or is_ukn:
            bp1_start = pos + 1
            bp2_start = end_pos_0based
        else:
            # DEL / INS / RPL
            bp1_start = pos
            bp2_start = end_pos_0based + 1

        if is_dup:
            bp1_strand, bp2_strand = "-", "+"
        elif is_ukn:
            bp1_strand, bp2_strand = "*", "*"
        else:
            bp1_strand, bp2_strand = "+", "-"

        # Right CI
        ciend_raw = _get_info(v, "CIEND")
        cilen_raw = _get_info(v, "CILEN")
        # Wrap to list if needed for vectorised helper
        arr_cso = np.array([p["cistartoffset"]], dtype=int)
        arr_cw = np.array([p["ciwidth"]], dtype=int)
        ciend_list = [ciend_raw]
        cilen_list = [cilen_raw]
        mate_cso, mate_cw = _calc_right_ci(arr_cso, arr_cw, [svtype], np.array([sv_len or 0]), ciend_list, cilen_list)

        n1 = p["vid"] + suffix + "1"
        n2 = p["vid"] + suffix + "2"

        row1 = _make_row(
            name=n1, chrom=v.CHROM, start=bp1_start, strand=bp1_strand,
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n2, svtype=svtype,
            sv_len=sv_len, ins_seq="", ins_len=ins_len,
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        )
        row2 = _make_row(
            name=n2, chrom=v.CHROM, start=bp2_start, strand=bp2_strand,
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n1, svtype=svtype,
            sv_len=sv_len, ins_seq="", ins_len=ins_len,
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=int(mate_cso[0]), ciwidth=int(mate_cw[0]),
            extra=p["extra"],
        )
        out_rows.extend([row1, row2])

    # --- Symbolic INV ---
    inv_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i] and p["svtype"] == "INV"
    ]
    for i in inv_idx:
        processed_flags[i] = True
        if unpartnered_breakends:
            continue
        p = pre[i]
        pos = p["pos"]
        v = p["v"]
        sv_len = p["svlen"]

        end_info = _get_info(v, "END")
        if sv_len is not None:
            end_0based = pos + abs(sv_len)
        elif end_info is not None:
            end_0based = int(end_info) - 1
        else:
            warnings.warn(f"INV {p['vid']!r}: undefined length, skipping.", stacklevel=2)
            continue

        has_plus = True
        has_minus = True
        inv3 = _get_info(v, "INV3")
        inv5 = _get_info(v, "INV5")
        if inv3:
            has_minus = False
        if inv5:
            has_plus = False

        # Right CI for cgr2/cgr4
        ciend_raw = _get_info(v, "CIEND")
        cilen_raw = _get_info(v, "CILEN")
        arr_cso = np.array([p["cistartoffset"]], dtype=int)
        arr_cw = np.array([p["ciwidth"]], dtype=int)
        mate_cso, mate_cw = _calc_right_ci(
            arr_cso, arr_cw, ["INV"], np.array([sv_len or 0]),
            [ciend_raw], [cilen_raw]
        )
        r_cso = int(mate_cso[0])
        r_cw = int(mate_cw[0])

        vid = p["vid"]
        n1 = vid + suffix + "1"
        n2 = vid + suffix + "2"
        n3 = vid + suffix + "3"
        n4 = vid + suffix + "4"

        def _inv_row(name, start, strand, cistartoffset, ciwidth, partner):
            return _make_row(
                name=name, chrom=v.CHROM, start=start, strand=strand,
                ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
                source_id=vid, partner=partner, svtype="INV",
                sv_len=sv_len, ins_seq="", ins_len=0,
                event=p["event"], hom_len=p["hom_len"],
                cistartoffset=cistartoffset, ciwidth=ciwidth,
                extra=p["extra"],
            )

        # cgr1 (-- pair left): start = pos + 1, strand = '-'
        # cgr2 (-- pair right): start = end + 1, strand = '-'
        # cgr3 (++ pair left): start = pos, strand = '+'
        # cgr4 (++ pair right): start = end, strand = '+'
        if has_minus:
            out_rows.append(_inv_row(n1, pos + 1, "-", p["cistartoffset"], p["ciwidth"], n2))
            out_rows.append(_inv_row(n2, end_0based + 1, "-", r_cso, r_cw, n1))
        if has_plus:
            out_rows.append(_inv_row(n3, pos, "+", p["cistartoffset"], p["ciwidth"], n4))
            out_rows.append(_inv_row(n4, end_0based, "+", r_cso, r_cw, n3))

    # --- BND bracket notation ---
    bnd_bracket_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i]
        and p["svtype"] == "BND"
        and ("[" in p["alt"] or "]" in p["alt"])
    ]
    bnd_by_name: dict[str, dict] = {}  # vid → pre-record for partner lookup

    for i in bnd_bracket_idx:
        processed_flags[i] = True
        p = pre[i]
        alt = p["alt"]
        m = _BND_REGEX.match(alt)
        if not m:
            if not ignore_unknown_symbolic_alleles:
                raise ValueError(f"Cannot parse BND ALT {alt!r} for record {p['vid']!r}")
            continue

        pre_bases, b1, remote_chrom, remote_pos_str, b2, post_bases = m.groups()
        remote_pos_1based = int(remote_pos_str)

        strand = "+" if pre_bases else "-"
        v = p["v"]

        # LongRanger IMPRECISE_DIR overrides strand
        if _get_info(v, "IMPRECISE_DIR"):
            strand = "*"

        # Resolve partner ID
        partner_id = None
        parid = _get_info(v, "PARID")
        if parid:
            partner_id = str(parid)
        if partner_id is None:
            mateid = _get_info(v, "MATEID")
            if mateid:
                if isinstance(mateid, (list, tuple)):
                    if len(mateid) > 1:
                        warnings.warn(
                            f"Multiple MATEID for {p['vid']!r}, using first.", stacklevel=2
                        )
                    partner_id = str(mateid[0])
                else:
                    partner_id = str(mateid)

        ref_len = len(p["ref"])
        ins_seq = pre_bases[ref_len:] + post_bases[:-ref_len] if post_bases else pre_bases[ref_len:]

        row = _make_row(
            name=p["vid"], chrom=v.CHROM, start=p["pos"], strand=strand,
            ref=p["ref"], alt=alt, qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=partner_id, svtype="BND",
            sv_len=None, ins_seq=ins_seq, ins_len=len(ins_seq),
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        )
        row["_remote_chrom"] = remote_chrom
        row["_remote_pos_1based"] = remote_pos_1based
        row["_b1"] = b1
        bnd_by_name[p["vid"]] = row

    # Post-process BND rows: resolve sv_len, handle missing partners
    all_bnd_names = set(bnd_by_name.keys())
    final_bnd_rows: list[dict] = []

    for vid, row in bnd_by_name.items():
        partner_id = row["partner"]
        missing_partner = partner_id is None or partner_id not in all_bnd_names

        if missing_partner:
            if unpartnered_breakends:
                row.pop("_remote_chrom", None)
                row.pop("_remote_pos_1based", None)
                row.pop("_b1", None)
                final_bnd_rows.append(row)
                continue
            if infer_missing_breakends:
                remote_chrom = row.pop("_remote_chrom")
                remote_pos_1based = row.pop("_remote_pos_1based")
                b1 = row.pop("_b1")
                remote_pos_0based = remote_pos_1based - 1

                # Infer remote breakend strand from bracket orientation
                remote_strand = "-" if b1 == "[" else "+"

                # Original breakend gets a synthetic partner name
                n_inferred = f"svrecord{len(bnd_by_name)}_{vid}_bp2"
                row["partner"] = n_inferred

                # Build synthetic ALT for inferred partner
                orig_strand = row["strand"]
                orig_chrom = row["chrom"]
                orig_pos_1based = row["start"] + 1
                if remote_strand == "+":
                    inferred_alt = f"N{']' if orig_strand == '+' else '['}{orig_chrom}:{orig_pos_1based}{']' if orig_strand == '+' else '['}".replace("N", "")
                    inferred_alt = f"N{']' if orig_strand == '+' else '['}{orig_chrom}:{orig_pos_1based}{']' if orig_strand == '+' else '['}N"
                    inferred_alt = (
                        ("" if remote_strand == "-" else "N")
                        + ("]" if orig_strand == "+" else "[")
                        + f"{orig_chrom}:{orig_pos_1based}"
                        + ("]" if orig_strand == "+" else "[")
                        + ("N" if remote_strand == "-" else "")
                    )
                else:
                    inferred_alt = (
                        ("]" if orig_strand == "+" else "[")
                        + f"{orig_chrom}:{orig_pos_1based}"
                        + ("]" if orig_strand == "+" else "[")
                        + "N"
                    )

                inferred_row = _make_row(
                    name=n_inferred,
                    chrom=remote_chrom,
                    start=remote_pos_0based,
                    strand=remote_strand,
                    ref="N",
                    alt=inferred_alt,
                    qual=row["qual"],
                    filter_=row["filter"],
                    source_id=row["source_id"],
                    partner=vid,
                    svtype="BND",
                    sv_len=None,
                    ins_seq="",
                    ins_len=0,
                    event=row["event"],
                    hom_len=0,
                    cistartoffset=0,
                    ciwidth=0,
                )
                final_bnd_rows.append(row)
                final_bnd_rows.append(inferred_row)
                all_bnd_names.add(n_inferred)
            else:
                warnings.warn(
                    f"Removing unpaired BND {vid!r}. "
                    "Use infer_missing_breakends=True to recover.",
                    stacklevel=2,
                )
                row.pop("_remote_chrom", None)
                row.pop("_remote_pos_1based", None)
                row.pop("_b1", None)
        else:
            row.pop("_remote_chrom", None)
            row.pop("_remote_pos_1based", None)
            row.pop("_b1", None)
            final_bnd_rows.append(row)

    # Compute sv_len for BND pairs
    name_to_bnd = {r["_name"]: r for r in final_bnd_rows}
    for row in final_bnd_rows:
        if row.get("sv_len") is None:
            partner_id = row.get("partner")
            if partner_id and partner_id in name_to_bnd:
                pr = name_to_bnd[partner_id]
                if row["chrom"] == pr["chrom"]:
                    raw_dist = abs(row["start"] - pr["start"]) - 1
                    # deletion-like: + strand on left side, - strand on right
                    ins_len = row.get("ins_len", 0) or 0
                    # sign: negative for deletion-like, positive otherwise
                    left = row if row["start"] <= pr["start"] else pr
                    right = pr if row["start"] <= pr["start"] else row
                    if left["strand"] != right["strand"]:
                        if left["strand"] == "+" and right["strand"] == "-":
                            row["sv_len"] = -(raw_dist - ins_len)
                        else:
                            row["sv_len"] = raw_dist + ins_len
                    else:
                        row["sv_len"] = raw_dist + ins_len

    out_rows.extend(final_bnd_rows)

    # --- Single breakend notation (. in ALT) ---
    single_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i]
        and p["svtype"] == "BND"
        and ("." in p["alt"])
    ]
    for i in single_idx:
        processed_flags[i] = True
        p = pre[i]
        if not unpartnered_breakends:
            continue
        alt = p["alt"]
        if not alt:
            strand = "*"
        elif alt[0] == ".":
            strand = "-"
        else:
            strand = "+"
        # trim anchor base and '.' symbol
        ins_seq = alt[1:-1] if len(alt) > 1 else ""
        row = _make_row(
            name=p["vid"], chrom=p["v"].CHROM, start=p["pos"], strand=strand,
            ref=p["ref"], alt=alt, qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=None, svtype="BND",
            sv_len=None, ins_seq=ins_seq, ins_len=len(ins_seq),
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        )
        out_rows.append(row)

    # --- DELLY TRA ---
    tra_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i] and p["svtype"] == "TRA"
    ]
    for i in tra_idx:
        processed_flags[i] = True
        if unpartnered_breakends:
            continue
        p = pre[i]
        v = p["v"]

        chr2 = _get_info(v, "CHR2")
        ct = _get_info(v, "CT")
        end_info = _get_info(v, "END")

        if chr2 is None or ct is None:
            raise ValueError(
                f"DELLY TRA variant {p['vid']!r} missing CHR2 or CT INFO fields."
            )
        if isinstance(chr2, bytes):
            chr2 = chr2.decode()
        if isinstance(ct, bytes):
            ct = ct.decode()

        ct_to_strands = {
            "3to3": ("+", "+"),
            "3to5": ("+", "-"),
            "5to3": ("-", "+"),
            "5to5": ("-", "-"),
        }
        if ct not in ct_to_strands:
            raise ValueError(f"Unknown CT value {ct!r} for variant {p['vid']!r}")
        s1, s2 = ct_to_strands[ct]

        inslen = _get_info(v, "INSLEN") or 0

        mate_pos_0based = int(end_info) - 1 if end_info else 0

        # Right CI
        ciend_raw = _get_info(v, "CIEND")
        arr_cso = np.array([p["cistartoffset"]], dtype=int)
        arr_cw = np.array([p["ciwidth"]], dtype=int)
        mate_cso, mate_cw = _calc_right_ci(
            arr_cso, arr_cw, ["TRA"], np.array([0]),
            [ciend_raw], [None]
        )

        n1 = p["vid"] + suffix + "1"
        n2 = p["vid"] + suffix + "2"

        out_rows.append(_make_row(
            name=n1, chrom=v.CHROM, start=p["pos"], strand=s1,
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n2, svtype="TRA",
            sv_len=None, ins_seq="", ins_len=int(inslen),
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        ))
        out_rows.append(_make_row(
            name=n2, chrom=str(chr2), start=mate_pos_0based, strand=s2,
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n1, svtype="TRA",
            sv_len=None, ins_seq="", ins_len=int(inslen),
            event=p["event"], hom_len=0,
            cistartoffset=int(mate_cso[0]), ciwidth=int(mate_cw[0]),
            extra=p["extra"],
        ))

    # --- TIGRA CTX ---
    ctx_idx = [
        i for i, p in enumerate(pre)
        if not processed_flags[i] and p["svtype"] == "CTX"
    ]
    for i in ctx_idx:
        processed_flags[i] = True
        if unpartnered_breakends:
            continue
        p = pre[i]
        v = p["v"]

        chr2 = _get_info(v, "CHR2")
        end_info = _get_info(v, "END")

        if chr2 is None:
            raise ValueError(f"TIGRA CTX variant {p['vid']!r} missing CHR2.")
        if isinstance(chr2, bytes):
            chr2 = chr2.decode()

        mate_pos_0based = int(end_info) - 1 if end_info else 0

        ciend_raw = _get_info(v, "CIEND")
        arr_cso = np.array([p["cistartoffset"]], dtype=int)
        arr_cw = np.array([p["ciwidth"]], dtype=int)
        mate_cso, mate_cw = _calc_right_ci(
            arr_cso, arr_cw, ["CTX"], np.array([0]),
            [ciend_raw], [None]
        )

        n1 = p["vid"] + suffix + "1"
        n2 = p["vid"] + suffix + "2"

        out_rows.append(_make_row(
            name=n1, chrom=v.CHROM, start=p["pos"], strand="*",
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n2, svtype="CTX",
            sv_len=None, ins_seq="", ins_len=0,
            event=p["event"], hom_len=p["hom_len"],
            cistartoffset=p["cistartoffset"], ciwidth=p["ciwidth"],
            extra=p["extra"],
        ))
        out_rows.append(_make_row(
            name=n2, chrom=str(chr2), start=mate_pos_0based, strand="*",
            ref=p["ref"], alt=p["alt"], qual=p["qual"], filter_=p["filter"],
            source_id=p["vid"], partner=n1, svtype="CTX",
            sv_len=None, ins_seq="", ins_len=0,
            event=p["event"], hom_len=0,
            cistartoffset=int(mate_cso[0]), ciwidth=int(mate_cw[0]),
            extra=p["extra"],
        ))

    # --- Unrecognised ---
    unrecog = [
        pre[i]["vid"] for i, _ in enumerate(pre)
        if not processed_flags[i]
    ]
    if unrecog and not ignore_unknown_symbolic_alleles:
        raise ValueError(
            f"Unrecognised format for {len(unrecog)} variants. "
            "Set ignore_unknown_symbolic_alleles=True to skip. "
            f"First few: {unrecog[:5]}"
        )

    if not out_rows:
        return BreakpointFrame.empty()

    # --- Build DataFrame ---
    df = pd.DataFrame(out_rows)
    df = df.rename(columns={"_name": "__name__"})
    df = df.set_index("__name__")
    df.index.name = "name"

    # --- Incorporate CI ---
    if not nominal_position and "_cistartoffset" in df.columns:
        new_starts = df["start"] + df["_cistartoffset"]
        new_ends = new_starts + df["_ciwidth"] + 1
        df["start"] = new_starts
        df["end"] = new_ends

    # Drop CI temp columns
    df = df.drop(columns=["_cistartoffset", "_ciwidth"], errors="ignore")

    # --- Cast schema columns ---
    for col, dtype in SCHEMA.items():
        if col in df.columns:
            try:
                df[col] = df[col].astype(dtype)
            except (ValueError, TypeError):
                pass

    bf = BreakpointFrame(df)

    # --- Remove promiscuous partner links (partner's partner != self) ---
    if not unpartnered_breakends and "partner" in df.columns:
        partner_col = df["partner"].dropna()
        valid_partners = partner_col[partner_col.isin(df.index)]
        # Check symmetry
        bad_mask = pd.Series(False, index=df.index)
        for name, pid in valid_partners.items():
            if pid in df.index:
                back = df.at[pid, "partner"] if "partner" in df.columns else None
                if back != name:
                    bad_mask[name] = True
        if bad_mask.any():
            warnings.warn(
                f"Removing {bad_mask.sum()} breakends with non-symmetric partner links.",
                stacklevel=2,
            )
            bf = BreakpointFrame(df[~bad_mask])

    return bf
