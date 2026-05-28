"""svanno command-line interface.

Commands
--------
  parse            Parse a VCF into a breakend TSV table.
  classify         Classify SVs by type and length.
  overlaps         Count breakpoint overlaps between two VCF files.
  to-bedpe         Convert a VCF to BEDPE format.
  from-bedpe       Convert a BEDPE file to VCF BND notation.
  annotate-genes   Annotate breakends with gene/transcript impacts.
  cluster          Assign SVs to proximity clusters.
  classify-cluster Assign LINX resolved types to clusters.

Usage
-----
  svanno --help
  svanno parse input.vcf
  svanno classify input.vcf
  svanno overlaps query.vcf subject.vcf
  svanno to-bedpe input.vcf -o output.bedpe
  svanno from-bedpe input.bedpe -o output.vcf
  svanno annotate-genes input.vcf genes.gtf
  svanno cluster input.vcf
  svanno classify-cluster input.vcf

Coordinates in all tabular output are 0-based half-open (BED convention).
"""

from __future__ import annotations

import sys
from pathlib import Path

import click
import pandas as pd


# ---------------------------------------------------------------------------
# Shared options
# ---------------------------------------------------------------------------

def _vcf_parse_options(fn):
    """Common VCF parsing options applied to multiple commands."""
    fn = click.option(
        "--nominal-position", "-n", is_flag=True, default=False,
        help="Use nominal VCF position only; do not widen by CI/HOMLEN.",
    )(fn)
    fn = click.option(
        "--infer-missing", "-m", is_flag=True, default=False,
        help="Infer synthetic partner breakends for unpaired BND records.",
    )(fn)
    fn = click.option(
        "--ignore-unknown", "-u", is_flag=True, default=False,
        help="Silently skip unrecognised symbolic allele types.",
    )(fn)
    fn = click.option(
        "--info", "-I", multiple=True, metavar="FIELD",
        help="Extra VCF INFO fields to include as columns (repeatable).",
    )(fn)
    return fn


def _output_option(fn):
    fn = click.option(
        "--output", "-o", default="-", metavar="FILE",
        help="Output file path (default: stdout).",
    )(fn)
    return fn


def _format_option(fn):
    fn = click.option(
        "--format", "-f", "fmt",
        type=click.Choice(["tsv", "csv"], case_sensitive=False),
        default="tsv",
        show_default=True,
        help="Output format for tabular data.",
    )(fn)
    return fn


def _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info):
    """Helper: parse VCF into BreakpointFrame, print to stderr on error."""
    from svanno.io.vcf import breakpoint_ranges

    try:
        return breakpoint_ranges(
            vcf,
            nominal_position=nominal_position,
            infer_missing_breakends=infer_missing,
            ignore_unknown_symbolic_alleles=ignore_unknown,
            info_columns=list(info) if info else None,
        )
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc


def _write_table(df: pd.DataFrame, output: str, fmt: str) -> None:
    """Write DataFrame to output (file path or '-' for stdout)."""
    sep = "\t" if fmt == "tsv" else ","
    if output == "-":
        df.to_csv(sys.stdout, sep=sep, index=True)
    else:
        df.to_csv(output, sep=sep, index=True)
        click.echo(f"Wrote {len(df)} rows to {output}", err=True)


# ---------------------------------------------------------------------------
# CLI group
# ---------------------------------------------------------------------------

@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(package_name="svanno")
def cli():
    """svanno — structural variant annotation toolkit.

    Python reimplementation of the Bioconductor StructuralVariantAnnotation
    R package. All coordinate output is 0-based half-open (BED convention).
    """


# ---------------------------------------------------------------------------
# parse
# ---------------------------------------------------------------------------

@cli.command("parse")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@_vcf_parse_options
@_output_option
@_format_option
@click.option(
    "--unpartnered", is_flag=True, default=False,
    help="Include unpartnered single breakends (dot notation).",
)
def cmd_parse(vcf, nominal_position, infer_missing, ignore_unknown, info,
              output, fmt, unpartnered):
    """Parse a VCF and emit a breakend table.

    Each row is one breakend. Columns include chrom, start, end, strand,
    partner, svtype, sv_len, ins_len, qual, filter, and any requested INFO
    fields (--info FIELD).

    \b
    Examples:
      svanno parse sample.vcf
      svanno parse sample.vcf --info SVLEN --info END -o breakends.tsv
    """
    from svanno.io.vcf import breakpoint_ranges

    try:
        bf = breakpoint_ranges(
            vcf,
            nominal_position=nominal_position,
            infer_missing_breakends=infer_missing,
            ignore_unknown_symbolic_alleles=ignore_unknown,
            info_columns=list(info) if info else None,
            unpartnered_breakends=unpartnered,
        )
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc

    click.echo(f"Parsed {len(bf)} breakends from {Path(vcf).name}", err=True)
    _write_table(bf.df, output, fmt)


# ---------------------------------------------------------------------------
# classify
# ---------------------------------------------------------------------------

@cli.command("classify")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@_vcf_parse_options
@_output_option
@_format_option
@click.option(
    "--insertion-threshold", "-t", default=0.5, show_default=True,
    metavar="FLOAT",
    help="ins_len / |sv_len| ratio above which an event is called INS.",
)
@click.option(
    "--report", "report_output",
    default=None,
    type=click.Path(dir_okay=False),
    metavar="HTML",
    help="Write an HTML summary report to this path.",
)
def cmd_classify(vcf, nominal_position, infer_missing, ignore_unknown, info,
                 output, fmt, insertion_threshold, report_output):
    """Classify structural variants by type and length.

    Outputs a table with columns: name, svtype, event_type, event_length.
    event_type is one of: BND, CTX, INV, INS, DEL, DUP.

    \b
    Examples:
      svanno classify sample.vcf
      svanno classify sample.vcf --insertion-threshold 0.3 -o classified.tsv
    """
    from svanno.ops.classify import simple_event_type, simple_event_length

    bf = _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info)
    click.echo(f"Parsed {len(bf)} breakends from {Path(vcf).name}", err=True)

    types = simple_event_type(bf, insertion_length_threshold=insertion_threshold)
    lengths = simple_event_length(bf)

    out = pd.DataFrame(
        {
            "chrom": bf.df["chrom"],
            "start": bf.df["start"],
            "end": bf.df["end"],
            "strand": bf.df["strand"],
            "partner": bf.df.get("partner", pd.NA),
            "svtype": bf.df.get("svtype", pd.NA),
            "event_type": types,
            "event_length": lengths,
            "qual": bf.df.get("qual", pd.NA),
        },
        index=bf.df.index,
    )

    click.echo(
        f"Event type counts:\n{types.value_counts().to_string()}", err=True
    )
    _write_table(out, output, fmt)

    if report_output:
        from svanno.report import generate_classify_report
        generate_classify_report(out, report_output, vcf_path=vcf)
        click.echo(f"Report written to {report_output}", err=True)


# ---------------------------------------------------------------------------
# overlaps
# ---------------------------------------------------------------------------

@cli.command("overlaps")
@click.argument("query_vcf", type=click.Path(exists=True, dir_okay=False))
@click.argument("subject_vcf", type=click.Path(exists=True, dir_okay=False))
@_output_option
@_format_option
@click.option("--maxgap", "-g", default=-1, show_default=True,
              help="Maximum gap (bp) between overlapping breakends. -1 = must touch.")
@click.option("--sizemargin", "-s", default=None, type=float,
              help="Fraction of SV size allowed as positional margin.")
@click.option("--ignore-strand", is_flag=True, default=False,
              help="Do not require matching strand for overlap.")
@click.option("--count-only-best", "-b", is_flag=True, default=False,
              help="Assign each subject breakpoint's support to its best-QUAL query only.")
@click.option("--ignore-unknown", "-u", is_flag=True, default=False,
              help="Silently skip unrecognised symbolic allele types.")
def cmd_overlaps(query_vcf, subject_vcf, output, fmt, maxgap, sizemargin,
                 ignore_strand, count_only_best, ignore_unknown):
    """Count breakpoint overlaps between QUERY and SUBJECT VCF files.

    For each breakend in QUERY, reports the number of overlapping paired
    breakpoints in SUBJECT (both breakends of each pair must overlap).

    \b
    Examples:
      svanno overlaps query.vcf truth.vcf
      svanno overlaps query.vcf truth.vcf --maxgap 50 --sizemargin 0.25
    """
    from svanno.io.vcf import breakpoint_ranges
    from svanno.ops.overlaps import count_breakpoint_overlaps

    try:
        q_bf = breakpoint_ranges(query_vcf, ignore_unknown_symbolic_alleles=ignore_unknown)
        s_bf = breakpoint_ranges(subject_vcf, ignore_unknown_symbolic_alleles=ignore_unknown)
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc

    click.echo(
        f"Query: {len(q_bf)} breakends  Subject: {len(s_bf)} breakends", err=True
    )

    counts = count_breakpoint_overlaps(
        q_bf, s_bf,
        count_only_best=count_only_best,
        maxgap=maxgap,
        ignore_strand=ignore_strand,
        sizemargin=sizemargin,
    )

    out = pd.DataFrame(
        {
            "chrom": q_bf.df["chrom"],
            "start": q_bf.df["start"],
            "end": q_bf.df["end"],
            "strand": q_bf.df["strand"],
            "partner": q_bf.df.get("partner", pd.NA),
            "svtype": q_bf.df.get("svtype", pd.NA),
            "overlap_count": counts,
        },
        index=q_bf.df.index,
    )

    n_supported = (counts > 0).sum()
    click.echo(
        f"{n_supported}/{len(q_bf)} breakends have ≥1 overlap in subject.", err=True
    )
    _write_table(out, output, fmt)


# ---------------------------------------------------------------------------
# to-bedpe
# ---------------------------------------------------------------------------

@cli.command("to-bedpe")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@_vcf_parse_options
@_output_option
@click.option(
    "--no-header", is_flag=True, default=False,
    help="Omit the BEDPE column header line.",
)
def cmd_to_bedpe(vcf, nominal_position, infer_missing, ignore_unknown, info,
                 output, no_header):
    """Convert a VCF to BEDPE format (one row per breakpoint pair).

    Output columns: chrom1 start1 end1 chrom2 start2 end2 name score
    strand1 strand2.  Coordinates are 0-based half-open.

    \b
    Examples:
      svanno to-bedpe sample.vcf -o sample.bedpe
      svanno to-bedpe sample.vcf | head
    """
    from svanno.io.bedpe import to_bedpe_df

    bf = _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info)
    bedpe = to_bedpe_df(bf)
    click.echo(f"Converted {len(bf)} breakends → {len(bedpe)} pairs", err=True)

    sep = "\t"
    if output == "-":
        bedpe.to_csv(sys.stdout, sep=sep, index=False, header=not no_header)
    else:
        bedpe.to_csv(output, sep=sep, index=False, header=not no_header)
        click.echo(f"Wrote {len(bedpe)} pairs to {output}", err=True)


# ---------------------------------------------------------------------------
# from-bedpe
# ---------------------------------------------------------------------------

@cli.command("from-bedpe")
@click.argument("bedpe", type=click.Path(exists=True, dir_okay=False))
@_output_option
@click.option(
    "--reference", "-r", default="unknown", show_default=True,
    help="Reference genome name for the VCF ##reference header.",
)
def cmd_from_bedpe(bedpe, output, reference):
    """Convert a BEDPE file to VCF BND notation.

    Each BEDPE row produces two VCF records (one per breakend) in BND
    notation. The output VCF uses MATEID to link paired breakends.

    \b
    Examples:
      svanno from-bedpe sample.bedpe -o sample.vcf
      svanno from-bedpe sample.bedpe --reference hg38 -o out.vcf
    """
    from svanno.io.bedpe import read_bedpe
    from svanno.io.vcf_write import breakpoint_frame_to_vcf
    import tempfile

    try:
        bf = read_bedpe(bedpe)
    except Exception as exc:
        raise click.ClickException(f"Failed to read BEDPE: {exc}") from exc

    click.echo(f"Read {len(bf)} breakends from {Path(bedpe).name}", err=True)

    if output == "-":
        with tempfile.NamedTemporaryFile(suffix=".vcf", delete=False) as tmp:
            tmp_path = tmp.name
        breakpoint_frame_to_vcf(bf, tmp_path, reference_name=reference)
        with open(tmp_path) as fh:
            sys.stdout.write(fh.read())
        Path(tmp_path).unlink()
    else:
        breakpoint_frame_to_vcf(bf, output, reference_name=reference)
        click.echo(f"Wrote VCF to {output}", err=True)


# ---------------------------------------------------------------------------
# annotate-genes
# ---------------------------------------------------------------------------

@cli.command("annotate-genes")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@click.argument("gtf", type=click.Path(exists=True, dir_okay=False))
@click.option("--nominal-position", "-n", is_flag=True, default=False,
              help="Use nominal VCF position only; do not widen by CI/HOMLEN.")
@click.option("--infer-missing", "-m", is_flag=True, default=False,
              help="Infer synthetic partner breakends for unpaired BND records.")
@click.option("--ignore-unknown", is_flag=True, default=False,
              help="Silently skip unrecognised symbolic allele types.")
@click.option("--info", "-I", multiple=True, metavar="FIELD",
              help="Extra VCF INFO fields to include as columns (repeatable).")
@_output_option
@_format_option
@click.option(
    "--upstream", "-u", default=100_000, show_default=True, metavar="INT",
    help="Window (bp) upstream of TSS annotated as UPSTREAM.",
)
@click.option(
    "--downstream", "-d", default=10_000, show_default=True, metavar="INT",
    help="Window (bp) downstream of TES annotated as DOWNSTREAM.",
)
@click.option(
    "--canonical", "-c", default=None, metavar="FILE",
    type=click.Path(exists=True, dir_okay=False),
    help="TSV with columns gene,transcript_id overriding MANE_Select canonical detection.",
)
def cmd_annotate_genes(vcf, gtf, nominal_position, infer_missing, ignore_unknown, info,
                       output, fmt, upstream, downstream, canonical):
    """Annotate breakends with per-transcript gene impact.

    Intersects each breakend with the gene model in GTF, producing one row
    per (breakend, transcript) pair with columns: gene, transcript,
    is_canonical, region_type, coding_type, exon_rank, exon_phase,
    is_disruptive, biotype, dist_to_splice.

    \b
    Examples:
      svanno annotate-genes sample.vcf gencode.gtf.gz
      svanno annotate-genes sample.vcf gencode.gtf.gz --canonical mane.tsv -o hits.tsv
    """
    from svanno.annotation.genes import annotate_genes

    bf = _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info)
    click.echo(f"Parsed {len(bf)} breakends from {Path(vcf).name}", err=True)

    canonical_map: dict[str, str] | None = None
    if canonical:
        canon_df = pd.read_csv(canonical, sep="\t")
        canonical_map = dict(zip(canon_df.iloc[:, 0], canon_df.iloc[:, 1]))

    try:
        hits = annotate_genes(
            bf,
            gtf,
            canonical_transcripts=canonical_map,
            upstream_distance=upstream,
            downstream_distance=downstream,
        )
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc

    click.echo(f"Gene hits: {len(hits)} (breakend, transcript) pairs", err=True)
    _write_table(hits, output, fmt)


# ---------------------------------------------------------------------------
# cluster
# ---------------------------------------------------------------------------

@cli.command("cluster")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@_vcf_parse_options
@_output_option
@_format_option
@click.option(
    "--max-proximity", "-p", default=5_000, show_default=True, metavar="INT",
    help="Maximum inter-SV breakend distance (bp) for merging two SVs.",
)
@click.option(
    "--centromere-bed", "-C", default=None, metavar="FILE",
    type=click.Path(exists=True, dir_okay=False),
    help="BED file with centromere positions (chrom, start, end).  Required "
         "for arm-aware clustering.",
)
@click.option(
    "--no-same-arm", is_flag=True, default=False,
    help="Disable arm-aware clustering; compare all breakends on the same chromosome.",
)
def cmd_cluster(vcf, nominal_position, infer_missing, ignore_unknown, info,
                output, fmt, max_proximity, centromere_bed, no_same_arm):
    """Assign SVs to proximity clusters.

    Adds a cluster_id column to the breakend table.  SVs whose nearest
    inter-SV breakend distance is ≤ max_proximity are grouped together.

    \b
    Examples:
      svanno cluster sample.vcf
      svanno cluster sample.vcf --max-proximity 10000 --centromere-bed centromeres.bed
    """
    from svanno.ops.cluster import cluster_proximity

    bf = _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info)
    click.echo(f"Parsed {len(bf)} breakends from {Path(vcf).name}", err=True)

    try:
        cluster_ids = cluster_proximity(
            bf,
            max_proximity=max_proximity,
            same_arm=not no_same_arm,
            centromere_bed=centromere_bed,
        )
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc

    out = bf.df.copy()
    out["cluster_id"] = cluster_ids
    n_clusters = cluster_ids.nunique()
    click.echo(f"Assigned {len(bf)} breakends to {n_clusters} clusters", err=True)
    _write_table(out, output, fmt)


# ---------------------------------------------------------------------------
# classify-cluster
# ---------------------------------------------------------------------------

@cli.command("classify-cluster")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@_vcf_parse_options
@_output_option
@_format_option
@click.option(
    "--max-proximity", "-p", default=5_000, show_default=True, metavar="INT",
    help="Max inter-SV breakend distance (bp) used when clustering.",
)
@click.option(
    "--centromere-bed", "-C", default=None, metavar="FILE",
    type=click.Path(exists=True, dir_okay=False),
    help="BED file with centromere positions for arm-aware clustering.",
)
@click.option(
    "--no-same-arm", is_flag=True, default=False,
    help="Disable arm-aware clustering.",
)
def cmd_classify_cluster(vcf, nominal_position, infer_missing, ignore_unknown, info,
                         output, fmt, max_proximity, centromere_bed, no_same_arm):
    """Cluster SVs and assign LINX resolved event types.

    First clusters SVs by proximity (cluster_proximity), then assigns a
    LINX-style ResolvedType to each cluster (cluster_resolved_type).
    The result is emitted as a RESOLVED_EVENT column in the breakend table.

    \b
    Examples:
      svanno classify-cluster sample.vcf
      svanno classify-cluster sample.vcf --max-proximity 10000 -o classified.tsv
    """
    from svanno.ops.classify import cluster_resolved_type
    from svanno.ops.cluster import cluster_proximity

    bf = _parse_bf(vcf, nominal_position, infer_missing, ignore_unknown, info)
    click.echo(f"Parsed {len(bf)} breakends from {Path(vcf).name}", err=True)

    try:
        cluster_ids = cluster_proximity(
            bf,
            max_proximity=max_proximity,
            same_arm=not no_same_arm,
            centromere_bed=centromere_bed,
        )
    except Exception as exc:
        raise click.ClickException(str(exc)) from exc

    # Attach cluster_id so cluster_resolved_type can read it
    df_with_cluster = bf.df.copy()
    df_with_cluster["cluster_id"] = cluster_ids
    from svanno.core import BreakpointFrame
    bf_clustered = BreakpointFrame.from_df(df_with_cluster)

    resolved = cluster_resolved_type(bf_clustered)

    out = df_with_cluster.copy()
    out["RESOLVED_EVENT"] = resolved

    counts = resolved.value_counts()
    click.echo(f"Resolved event types:\n{counts.to_string()}", err=True)
    _write_table(out, output, fmt)
