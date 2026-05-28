from __future__ import annotations

import re

import pandas as pd


_CHROM_KEY_RE = re.compile(r"^(?:chr)?(\d+|X|Y|M|MT)$", re.IGNORECASE)


def _hex_to_rgba(hex_color: str, alpha: float) -> str:
    h = hex_color.lstrip("#")
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    return f"rgba({r},{g},{b},{alpha})"


def _chrom_sort_key(name: str) -> tuple:
    m = _CHROM_KEY_RE.match(str(name))
    if not m:
        return (2, name)
    raw = m.group(1).upper()
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (0, order.get(raw, int(raw))) if raw not in order else (1, order[raw])


def _deduplicate(df: pd.DataFrame) -> pd.DataFrame:
    """Keep one row per event: unpaired BNDs and the lexically-first breakend of each pair."""
    partner = df.get("partner", pd.Series(pd.NA, index=df.index))
    no_partner = partner.isna()
    is_first = df.index < partner.fillna("")
    return df[no_partner | is_first]


def classify_sections(df: pd.DataFrame, vcf_path: str) -> list[dict]:
    import plotly.graph_objects as go

    deduped = _deduplicate(df)
    total = len(deduped)
    type_counts = deduped["event_type"].value_counts().to_dict()

    _type_colours = {
        "DEL": "#E05A5A", "DUP": "#5A9EE0", "INV": "#F5A623",
        "INS": "#7ED321", "CTX": "#9B59B6", "BND": "#95A5A6",
    }

    # --- Events per chromosome (stacked by event type) ---
    per_chrom_type = (
        deduped.groupby(["chrom", "event_type"], observed=True)
        .size()
        .reset_index(name="count")
    )
    chrom_order = (
        per_chrom_type["chrom"]
        .drop_duplicates()
        .sort_values(key=lambda s: s.map(_chrom_sort_key))
        .astype(str)
        .tolist()
    )
    type_order = [t for t in _type_colours if t in per_chrom_type["event_type"].values]
    fig_chrom = go.Figure()
    for etype in type_order:
        subset = per_chrom_type[per_chrom_type["event_type"] == etype]
        fig_chrom.add_trace(go.Bar(
            name=etype,
            x=subset["chrom"].astype(str),
            y=subset["count"],
            marker_color=_type_colours[etype],
            hovertemplate=f"{etype} — %{{x}}: %{{y}}<extra></extra>",
        ))
    fig_chrom.update_layout(
        barmode="stack",
        title="Events per chromosome",
        xaxis_title="Chromosome",
        yaxis_title="Event count",
        xaxis=dict(categoryorder="array", categoryarray=chrom_order, showgrid=False),
        yaxis=dict(gridcolor="#E8ECF0"),
        plot_bgcolor="white",
        paper_bgcolor="white",
        font_family="Inter, system-ui, sans-serif",
        margin=dict(t=50, b=60, l=60, r=20),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
    )

    # --- Event size distribution per type (boxplot) ---
    size_data = deduped[["event_type", "event_length", "chrom", "start", "end"]].copy()
    size_data["event_length"] = size_data["event_length"].abs()
    size_data = size_data.dropna(subset=["event_length"])

    present_types = [t for t in _type_colours if t in size_data["event_type"].values]

    fig_size = go.Figure()
    for etype in present_types:
        subset = size_data[size_data["event_type"] == etype]
        fig_size.add_trace(go.Box(
            y=subset["event_length"],
            name=etype,
            customdata=subset[["chrom", "start", "end"]].values,
            marker_color=_type_colours[etype],
            line_color=_type_colours[etype],
            fillcolor=_hex_to_rgba(_type_colours[etype], 0.25),
            boxpoints="all",
            jitter=0.3,
            pointpos=0,
            hovertemplate=(
                "<b>%{y:,.0f} bp</b><br>"
                "%{customdata[0]}:%{customdata[1]:,}–%{customdata[2]:,}"
                "<extra></extra>"
            ),
        ))
    fig_size.update_layout(
        title="Event size by type",
        xaxis_title="Event type",
        yaxis_title="Size (bp)",
        plot_bgcolor="white",
        paper_bgcolor="white",
        font_family="Inter, system-ui, sans-serif",
        margin=dict(t=50, b=60, l=80, r=20),
        xaxis=dict(showgrid=False),
        yaxis=dict(gridcolor="#E8ECF0"),
        showlegend=False,
    )

    def _fig_html(fig: go.Figure) -> str:
        return fig.to_html(full_html=False, include_plotlyjs=False, config={"responsive": True})

    return [
        {
            "title": "Classification summary",
            "figures": [_fig_html(fig_chrom), _fig_html(fig_size)],
        }
    ], {
        "total_events": total,
        "type_counts": type_counts,
        "vcf_path": vcf_path,
    }
