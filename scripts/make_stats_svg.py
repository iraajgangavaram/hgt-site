"""Build the stats panel for the top of the README.

Three numbers that say what the tool is for: how many Bioconda package downloads,
how many candidates it has sifted without a false call, and how long it takes.
The figures are static so the current values are visible immediately.

    python scripts/make_stats_svg.py

The download count is read from docs/stats.json, which the update-stats workflow
refreshes nightly from the Anaconda API. It counts download events, not distinct
users, and excludes PyPI and other installation routes. The other two come
from the benchmark and change only when the benchmark is rerun, so they are
kept here.

"""

import json
from pathlib import Path

WIDTH, HEIGHT = 900, 116

THEMES = {
    "light": {
        "value": "#141312", "label": "#6d6a65", "rule": "#e2dfda",
        "accent": "#157954", "unit": "#8d8a84",
    },
    "dark": {
        "value": "#f0efec", "label": "#9b968e", "rule": "#2b2f36",
        "accent": "#4fd1a0", "unit": "#7e8a97",
    },
}


def build(theme_name, downloads):
    t = THEMES[theme_name]
    columns = [
        (downloads, lambda v: f"{v:,}", "Bioconda downloads", "download events, not unique users"),
        (123926, lambda v: f"{v:,}", "candidates sifted", "across 18 benchmark runs"),
        (0, lambda v: str(v), "false positives", "in every one of them"),
    ]
    step = WIDTH / len(columns)
    body = []

    for i, (target, fmt, label, sub) in enumerate(columns):
        x = step * (i + 0.5)
        body.append(
            f'<text x="{x}" y="58" font-size="38" font-weight="700" '
            f'fill="{t["value"]}" text-anchor="middle" '
            f'font-variant-numeric="tabular-nums">{fmt(target)}</text>'
        )
        colour = t["accent"] if label == "false positives" else t["label"]
        body.append(
            f'<text x="{x:.0f}" y="84" font-size="14" font-weight="600" fill="{colour}" '
            f'text-anchor="middle">{label}</text>'
        )
        body.append(
            f'<text x="{x:.0f}" y="104" font-size="12" fill="{t["unit"]}" '
            f'text-anchor="middle">{sub}</text>'
        )
        if i:
            body.append(
                f'<line x1="{step * i:.0f}" y1="26" x2="{step * i:.0f}" y2="100" '
                f'stroke="{t["rule"]}" stroke-width="1"/>'
            )

    head = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" '
        f'viewBox="0 0 {WIDTH} {HEIGHT}" '
        f"font-family=\"-apple-system,'Segoe UI',Helvetica,Arial,sans-serif\" role=\"img\" "
        f'aria-label="{downloads:,} Bioconda download events, not unique users. 123,926 candidate sites sifted across 18 '
        f'benchmark runs, with zero false positives in every one of them.">'
    )
    return "\n".join([head, *body, "</svg>"])


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    stats = json.loads((root / "docs" / "stats.json").read_text())
    downloads = int(stats["conda_downloads"])
    for name in THEMES:
        path = root / "docs" / "images" / f"stats-{name}.svg"
        path.write_text(build(name, downloads))
        print(f"wrote {path} ({path.stat().st_size:,} bytes)")
