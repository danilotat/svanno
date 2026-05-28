from __future__ import annotations

import pandas as pd


def generate_classify_report(df: pd.DataFrame, output_path: str, vcf_path: str = "") -> None:
    from svanno.report._deps import require_report_deps
    require_report_deps()

    from svanno.report.classify import classify_sections
    from svanno.report.render import render_report

    sections, metadata = classify_sections(df, vcf_path=vcf_path)
    render_report(sections, metadata, output_path)
