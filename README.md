# svanno

License: [PolyForm Strict 1.0.0](LICENSE)

Python reimplementation of the [StructuralVariantAnnotation](https://bioconductor.org/packages/StructuralVariantAnnotation) Bioconductor R package. Reads, annotates, and converts structural variants from VCF files.

## Overview

Structural variants (SVs) are represented as pairs of breakends. Every breakend in a `BreakpointFrame` has a `partner` field that links it to the other end of the same rearrangement. This breakend-centric model directly mirrors the R package's GRanges approach.

**Coordinate convention:** all positions are 0-based half-open (BED/pyranges style). VCF POS values (1-based) are converted on read; writing back to VCF converts them back.

## Installation

Requires Python >= 3.11.

```bash
pip install svanno
```

For development, using [uv](https://docs.astral.sh/uv/):

```bash
git clone <repo>
cd svanno
uv sync --dev
```

## Supported VCF formats

- Standard BND bracket notation (`]chr:pos]ALT`, `[chr:pos[ALT`)
- Symbolic alleles: `<DEL>`, `<INS>`, `<DUP>`, `<INV>`
- DELLY TRA (`CHR2` + `CT` INFO fields)
- TIGRA CTX (`CHR2` + `END` INFO fields)
- Plain indels (non-symbolic, `len(REF) != len(ALT)`)
- Single breakends (dot notation, via `breakend_ranges`)

## Python API

### Reading a VCF

```python
from svanno import breakpoint_ranges

bf = breakpoint_ranges("sample.vcf")
print(bf.df.head())
```

`BreakpointFrame.df` is a pandas DataFrame. The index holds unique breakend names. Key columns:

| Column | Description |
|--------|-------------|
| `chrom`, `start`, `end` | Genomic interval (0-based half-open) |
| `strand` | `+`, `-`, or `*` |
| `partner` | Index of the paired breakend |
| `svtype` | DEL, DUP, INV, INS, BND, TRA, CTX |
| `sv_len` | Event size in bp |
| `ins_seq`, `ins_len` | Inserted sequence and its length |
| `qual`, `filter` | VCF QUAL and FILTER fields |

Options:

```python
breakpoint_ranges(
    "sample.vcf",
    nominal_position=False,       # widen interval by CIPOS/HOMLEN (default)
    infer_missing_breakends=True, # synthesise partners for unpaired BNDs
    ignore_unknown_symbolic_alleles=True,
    info_columns=["SVLEN", "END"],
)
```

For single (unpaired) breakends:

```python
from svanno import breakend_ranges
bf = breakend_ranges("sample.vcf")
```

### Partner operations

```python
from svanno import partner, has_partner

pgr = partner(bf)           # BreakpointFrame of partner breakends
mask = has_partner(bf)      # boolean Series
paired_bf = bf.filter(mask)
```

### Event classification

```python
from svanno import simple_event_type, simple_event_length

types   = simple_event_type(bf)    # Series: DEL / DUP / INV / INS / CTX / BND
lengths = simple_event_length(bf)  # Series (Int64): event size, NA for complex
```

### Overlap detection

```python
from svanno import find_breakpoint_overlaps, count_breakpoint_overlaps

# Both breakends of each pair must overlap for a hit
hits   = find_breakpoint_overlaps(query_bf, subject_bf, maxgap=50, sizemargin=0.25)
counts = count_breakpoint_overlaps(query_bf, subject_bf, count_only_best=True)
```

### Format conversion

```python
from svanno import to_bedpe_df, write_bedpe, read_bedpe

bedpe_df = to_bedpe_df(bf)          # pandas DataFrame, one row per pair
write_bedpe(bf, "output.bedpe")
bf2 = read_bedpe("input.bedpe")
```

```python
from svanno import breakpoint_frame_to_vcf
breakpoint_frame_to_vcf(bf, "output.vcf", reference_name="hg38")
```

### Sequence analysis

Requires a reference FASTA accessible via [pyfaidx](https://github.com/mdshw5/pyfaidx).

```python
import pyfaidx
from svanno import (
    extract_reference_sequence,
    extract_breakpoint_sequence,
    calculate_reference_homology,
)

fasta = pyfaidx.Fasta("hg38.fa")

ref_seqs = extract_reference_sequence(bf, fasta, anchored_bases=100)
bp_seqs  = extract_breakpoint_sequence(bf, fasta, anchored_bases=100)

hom = calculate_reference_homology(bf, fasta)
# hom: DataFrame with exact_hom_len, inexact_hom_len, inexact_score
```

### Complex event detection

```python
from svanno import find_transitive_calls, find_ins_dup_overlaps

# Transitive A-B-C rearrangements
transitive = find_transitive_calls(imprecise_bf, precise_bf)

# Insertions in query matched to duplications in subject
matches = find_ins_dup_overlaps(query_bf, subject_bf)
```

## CLI

All commands write tabular data to stdout (or `--output FILE`) and progress/summary lines to stderr.

### parse

Parse a VCF and emit a TSV of all breakends.

```
svanno parse [OPTIONS] VCF

  -n, --nominal-position    Do not widen positions by CI/HOMLEN
  -m, --infer-missing       Infer synthetic partners for unpaired BNDs
  -u, --ignore-unknown      Skip unrecognised symbolic allele types
  -I, --info FIELD          Extra INFO fields to include (repeatable)
      --unpartnered         Include single breakends (dot notation)
  -o, --output FILE         Output file (default: stdout)
  -f, --format [tsv|csv]    Output format (default: tsv)
```

```bash
svanno parse sample.vcf
svanno parse sample.vcf --info SVLEN -o breakends.tsv
```

### classify

Classify SVs by event type and length.

```
svanno classify [OPTIONS] VCF

  -t, --insertion-threshold FLOAT   ins_len / |sv_len| cutoff for INS (default: 0.5)
  [common parse options]
```

```bash
svanno classify sample.vcf
svanno classify sample.vcf -t 0.3 -o classified.tsv
```

Output columns: `name`, `chrom`, `start`, `end`, `strand`, `partner`, `svtype`, `event_type`, `event_length`, `qual`.

### overlaps

Count paired breakpoint overlaps between two VCF files. Both breakends of a pair must overlap for a hit to count.

```
svanno overlaps [OPTIONS] QUERY_VCF SUBJECT_VCF

  -g, --maxgap INTEGER      Max gap (bp) between matching breakends (default: -1, must touch)
  -s, --sizemargin FLOAT    Allowed positional margin as fraction of SV size
      --ignore-strand       Do not require matching strand
  -b, --count-only-best     Assign support to highest-QUAL query per subject breakpoint
  -u, --ignore-unknown      Skip unrecognised symbolic alleles
  -o, --output FILE
  -f, --format [tsv|csv]
```

```bash
svanno overlaps query.vcf truth.vcf
svanno overlaps query.vcf truth.vcf --maxgap 50 --sizemargin 0.25 -o overlaps.tsv
```

### to-bedpe

Convert a VCF to BEDPE format. Output has one row per breakpoint pair.

```
svanno to-bedpe [OPTIONS] VCF

  --no-header               Omit column header
  [common parse options]
```

```bash
svanno to-bedpe sample.vcf -o sample.bedpe
svanno to-bedpe sample.vcf | bedtools ...
```

### from-bedpe

Convert a BEDPE file back to VCF in BND notation.

```
svanno from-bedpe [OPTIONS] BEDPE

  -r, --reference TEXT      Reference name for the ##reference VCF header (default: unknown)
  -o, --output FILE
```

```bash
svanno from-bedpe sample.bedpe -o sample.vcf
svanno from-bedpe sample.bedpe --reference hg38 -o sample.vcf
```

## Design notes

- `BreakpointFrame` wraps a pandas DataFrame and does not depend on pyranges for storage. PyRanges is used only for overlap computations and can be swapped without affecting the data model.
- Confidence interval widening: by default, `breakpoint_ranges` incorporates `CIPOS`/`CIEND`/`HOMLEN` into the interval width. Pass `nominal_position=True` to keep all intervals at width 1.
- The `numt_detect` and `rt_detect` functions are present as deprecated stubs. Their implementations have moved to the dedicated `svaNumt` and `svaRetro` packages in the R ecosystem.

## Dependencies

| Package | Role |
|---------|------|
| [cyvcf2](https://github.com/brentp/cyvcf2) | Fast VCF reading/writing |
| [pyranges](https://github.com/biocore-ntnu/pyranges) | Genomic interval overlap queries |
| [pandas](https://pandas.pydata.org) / [numpy](https://numpy.org) | Tabular data and arrays |
| [pyfaidx](https://github.com/mdshw5/pyfaidx) | Reference FASTA access |
| [parasail](https://github.com/jeffdaily/parasail-python) | Smith-Waterman alignment for homology |
| [click](https://click.palletsprojects.com) | CLI |
