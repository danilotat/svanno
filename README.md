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

### Handling unpaired breakends (`infer_missing_breakends`)

VCF BND records come in pairs: each record encodes the remote coordinate in its ALT string (e.g. `]chr7:1234567]N`). If only one of the two records is present — common when a caller emits a single-ended call or when a VCF has been subset — the unpaired breakend is dropped with a warning by default.

With `infer_missing_breakends=True`, svanno synthesises a partner at the remote coordinate extracted from the ALT bracket notation. Strand is inferred from the bracket direction (`[` → `+`, `]` → `-`). The synthetic record gets the same QUAL and FILTER as the original but carries no INFO columns.

```python
bf = breakpoint_ranges("subset.vcf", infer_missing_breakends=True)
```

Use this when:
- Working with VCFs that have been filtered to one breakend per pair.
- The remote coordinate in ALT is reliable and you need all events to be paired for downstream operations.

Avoid it when the missing partner is absent because the call is genuinely single-ended (use `breakend_ranges` instead).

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

### SV clustering

Groups SVs into proximity clusters (LINX germline Stage 2). SVs whose minimum inter-SV breakend distance is ≤ `max_proximity` on the same chromosomal arm are merged via union-find.

```python
from svanno.ops.cluster import cluster_proximity, assign_chromosome_arms

# Optional: label each breakend as 'P' (p-arm) or 'Q' (q-arm)
arms = assign_chromosome_arms(bf, centromere_bed="centromeres.bed")

# Assign cluster IDs (integer Series, one per breakend)
cluster_ids = cluster_proximity(
    bf,
    max_proximity=5_000,    # bp threshold (default 5 kb)
    same_arm=True,          # restrict to same chromosomal arm
    centromere_bed="centromeres.bed",
)
```

Interchromosomal SVs (BND/CTX) that share the same pair of chromosomal arms are grouped regardless of distance.

### LINX resolved event types

Assigns a LINX-style `ResolvedType` label to each cluster. Requires a `cluster_id` column produced by `cluster_proximity()`.

```python
from svanno.core import BreakpointFrame
from svanno.ops.classify import cluster_resolved_type

# Attach cluster IDs to the frame first
df = bf.df.copy()
df["cluster_id"] = cluster_ids
bf_clustered = BreakpointFrame.from_df(df)

resolved = cluster_resolved_type(bf_clustered)
# Series of strings: DEL / DUP / INV / INS / UNBAL_TRANS /
#   LINE_INSERTION / RECIP_INV / RECIP_TRANS / TEMPLATED_INS /
#   COMPLEX / INCOMPLETE
```

| ResolvedType | Description |
|---|---|
| `DEL` | Single-SV deletion |
| `DUP` | Single-SV duplication |
| `INV` | Single-SV inversion |
| `INS` | Insertion-dominant SV |
| `UNBAL_TRANS` | Unbalanced translocation (BND/CTX) |
| `LINE_INSERTION` | Both breakends in LINE elements |
| `RECIP_INV` | Two-SV balanced reciprocal inversion |
| `RECIP_TRANS` | Two-SV balanced reciprocal translocation |
| `TEMPLATED_INS` | Two-SV templated insertion |
| `COMPLEX` | Multi-SV cluster, no simple pattern resolved |
| `INCOMPLETE` | Unpaired breakends or orientation inconsistencies |

### Gene and transcript annotation

Intersects breakends with a gene model (GTF/GFF) to produce one row per (breakend, transcript) pair (LINX Stage 1).

```python
from svanno.annotation.genes import annotate_genes

hits = annotate_genes(
    bf,
    gtf_path="gencode.v47.gtf.gz",
    canonical_transcripts={"TP53": "ENST00000269305"},  # optional
    upstream_distance=100_000,
    downstream_distance=10_000,
)
```

Output columns:

| Column | Description |
|---|---|
| `gene` | HGNC symbol |
| `transcript` | Ensembl transcript ID |
| `is_canonical` | Whether this is the canonical isoform |
| `region_type` | `UPSTREAM` / `INTRONIC` / `EXONIC` / `DOWNSTREAM` |
| `coding_type` | `UTR5` / `UTR3` / `CODING` / `NON_CODING` |
| `exon_rank` | Exon number (1-based) |
| `exon_phase` | Reading frame at this exon boundary |
| `is_disruptive` | True when in a coding exon or within 2 bp of a splice site |
| `biotype` | Transcript biotype (`protein_coding`, `lincRNA`, …) |
| `dist_to_splice` | Distance to nearest splice site (bp) |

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

All commands write tabular data to stdout (or `--output FILE`) and progress/summary lines to stderr. Coordinates are 0-based half-open (BED convention).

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

### annotate-genes

Intersect breakends with a gene model and emit per-(breakend, transcript) gene impact rows.

```
svanno annotate-genes [OPTIONS] VCF GTF

  -u, --upstream INT        Window (bp) upstream of TSS labelled UPSTREAM (default: 100000)
  -d, --downstream INT      Window (bp) downstream of TES labelled DOWNSTREAM (default: 10000)
  -c, --canonical FILE      TSV with columns gene,transcript_id for canonical isoform mapping
  [common parse options]
  -o, --output FILE
  -f, --format [tsv|csv]
```

```bash
svanno annotate-genes sample.vcf gencode.v47.gtf.gz
svanno annotate-genes sample.vcf gencode.v47.gtf.gz --canonical mane.tsv -o hits.tsv
```

### cluster

Assign SVs to proximity clusters and emit the breakend table with an added `cluster_id` column.

```
svanno cluster [OPTIONS] VCF

  -p, --max-proximity INT   Max inter-SV breakend distance (bp) for merging (default: 5000)
  -C, --centromere-bed FILE BED file with centromere positions for arm-aware clustering
      --no-same-arm         Disable arm-aware clustering
  [common parse options]
  -o, --output FILE
  -f, --format [tsv|csv]
```

```bash
svanno cluster sample.vcf
svanno cluster sample.vcf --max-proximity 10000 --centromere-bed centromeres.bed -o clustered.tsv
```

### classify-cluster

Cluster SVs and assign LINX resolved event types in one step. Emits the breakend table with `cluster_id` and `RESOLVED_EVENT` columns.

```
svanno classify-cluster [OPTIONS] VCF

  -p, --max-proximity INT   Max inter-SV breakend distance (bp) (default: 5000)
  -C, --centromere-bed FILE BED file with centromere positions
      --no-same-arm         Disable arm-aware clustering
  [common parse options]
  -o, --output FILE
  -f, --format [tsv|csv]
```

```bash
svanno classify-cluster sample.vcf
svanno classify-cluster sample.vcf --max-proximity 10000 -o resolved.tsv
```

`RESOLVED_EVENT` values follow the LINX taxonomy: `DEL`, `DUP`, `INV`, `INS`, `UNBAL_TRANS`, `LINE_INSERTION`, `RECIP_INV`, `RECIP_TRANS`, `TEMPLATED_INS`, `COMPLEX`, `INCOMPLETE`.

## Design notes

- `BreakpointFrame` wraps a pandas DataFrame and does not depend on pyranges for storage. PyRanges is used only for overlap computations and can be swapped without affecting the data model.
- Confidence interval widening: by default, `breakpoint_ranges` incorporates `CIPOS`/`CIEND`/`HOMLEN` into the interval width. Pass `nominal_position=True` to keep all intervals at width 1.
- The LINX porting follows the germline-mode pipeline: per-breakend gene annotation (`annotation/genes.py`), proximity clustering (`ops/cluster.py`), and resolved-type classification (`ops/classify.py`). Cancer-specific stages (copy-number integration, BFB/ecDNA detection) are out of scope.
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
