import click


def require_report_deps() -> None:
    missing = []
    try:
        import plotly  # noqa: F401
    except ImportError:
        missing.append("plotly")
    try:
        import jinja2  # noqa: F401
    except ImportError:
        missing.append("jinja2")
    if missing:
        raise click.ClickException(
            f"Report generation requires extra dependencies ({', '.join(missing)}). "
            "Install them with: pip install 'svanno[report]'"
        )
