from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path


_TEMPLATES_DIR = Path(__file__).parent / "templates"


def render_report(sections: list[dict], metadata: dict, output_path: str) -> None:
    from jinja2 import Environment, FileSystemLoader, select_autoescape

    env = Environment(
        loader=FileSystemLoader(str(_TEMPLATES_DIR)),
        autoescape=select_autoescape(["html"]),
    )
    tmpl = env.get_template("report.html")
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    html = tmpl.render(sections=sections, now=now, **metadata)
    Path(output_path).write_text(html, encoding="utf-8")
