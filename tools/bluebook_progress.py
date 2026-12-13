#!/usr/bin/env python3
"""Track this fork's Blue Book suite score over time.

Each scored run of tools/bluebook_baseline.py writes benchmarks/bluebook/<label>.json.
This script keeps a small history of those runs and redraws the progress chart shown in
the README. Only aggregate numbers are used: overall and per-chapter counts.

Usage:
    python tools/bluebook_progress.py add LABEL [--note TEXT]   # append a run to the history
    python tools/bluebook_progress.py chart                     # redraw the chart
    python tools/bluebook_progress.py compare OLD NEW           # markdown: change from OLD to NEW

Files:
    benchmarks/bluebook/history.csv     one row per measured run
    benchmarks/bluebook/progress.svg    the chart (no plotting library needed)
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from xml.sax.saxutils import escape

REPO_ROOT = Path(__file__).resolve().parents[1]
BENCH = REPO_ROOT / "benchmarks" / "bluebook"
HISTORY = BENCH / "history.csv"
CHART = BENCH / "progress.svg"
FIELDS = ["date_utc", "label", "fork_commit", "suite_commit", "cases", "exact",
          "typography_tolerant", "no_name", "chapters", "note"]
STATUSES = ["all pass", "some pass", "none pass", "no cases yet", "exempt"]


def load_run(label: str) -> dict:
    path = BENCH / f"{label}.json"
    if not path.exists():
        sys.exit(f"error: {path} not found; run tools/bluebook_baseline.py --label {label} first")
    return json.loads(path.read_text())


def read_history() -> list[dict]:
    if not HISTORY.exists():
        return []
    with HISTORY.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_history(rows: list[dict]) -> None:
    with HISTORY.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def chapters_field(run: dict) -> str:
    return ";".join(f"{ch}:{d['exact']}/{d['cases']}" for ch, d in run["chapters"].items())


def parse_chapters(field: str) -> dict[str, tuple[int, int]]:
    out = {}
    for part in filter(None, field.split(";")):
        ch, frac = part.split(":")
        n, m = frac.split("/")
        out[ch] = (int(n), int(m))
    return out


def cmd_add(args) -> None:
    run = load_run(args.label)
    if run.get("fork_namer_uncommitted_changes"):
        sys.exit("error: that run was scored with uncommitted changes in nispo/; "
                 "commit the namer change and rescore before adding it to the history")
    rows = [r for r in read_history() if r["label"] != args.label]
    c = run["cases"]
    rows.append({
        "date_utc": run["date_utc"], "label": args.label,
        "fork_commit": run["fork_commit"][:7], "suite_commit": run["suite_commit"][:7],
        "cases": c["total"], "exact": c["exact"], "typography_tolerant": c["typography_tolerant"],
        "no_name": c["no_name"], "chapters": chapters_field(run), "note": args.note or "",
    })
    rows.sort(key=lambda r: r["date_utc"])
    write_history(rows)
    print(f"history: {len(rows)} run(s); added {args.label}", file=sys.stderr)
    cmd_chart(args)


# A colour-blind-safe qualitative palette (Okabe-Ito plus greys), one per chapter.
CHAPTER_COLOURS = ["#E69F00", "#56B4E9", "#009E73", "#999933", "#0072B2", "#D55E00",
                   "#CC79A7", "#7F7F7F", "#A6761D", "#666666"]


def cmd_chart(args=None) -> None:
    rows = read_history()
    if not rows:
        sys.exit("error: history is empty; add a run first")
    W, H = 760, 420
    left, right, top, bottom = 60, 150, 50, 80
    pw, ph = W - left - right, H - top - bottom
    n = len(rows)
    xs = [left + (pw * (i + 0.5) / n) for i in range(n)]

    def y(p):  # p in 0..100
        return top + ph * (1 - p / 100)

    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" font-family="Helvetica, Arial, sans-serif" font-size="12">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
           f'<text x="{left}" y="24" font-size="15" font-weight="bold" fill="#222">'
           'Exact IUPAC preferred names on the Blue Book test suite</text>',
           f'<text x="{left}" y="40" fill="#555">Share of suite cases named exactly; '
           'thick line = all cases, thin lines = Blue Book chapters</text>']
    for p in range(0, 101, 20):
        svg.append(f'<line x1="{left}" x2="{left + pw}" y1="{y(p):.1f}" y2="{y(p):.1f}" '
                   'stroke="#e3e3e3"/>')
        svg.append(f'<text x="{left - 8}" y="{y(p) + 4:.1f}" text-anchor="end" fill="#555">{p}%</text>')
    for i, r in enumerate(rows):
        svg.append(f'<text x="{xs[i]:.1f}" y="{top + ph + 18}" text-anchor="middle" fill="#222">'
                   f'{escape(r["label"])}</text>')
        svg.append(f'<text x="{xs[i]:.1f}" y="{top + ph + 33}" text-anchor="middle" fill="#777">'
                   f'{escape(r["date_utc"][:10])} · {escape(r["fork_commit"])}</text>')
        svg.append(f'<text x="{xs[i]:.1f}" y="{top + ph + 48}" text-anchor="middle" fill="#777">'
                   f'{escape(r["cases"])} cases</text>')

    def series(points, colour, width, label, dot):
        pts = " ".join(f"{x:.1f},{y(p):.1f}" for x, p in points)
        if len(points) > 1:
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{colour}" '
                       f'stroke-width="{width}" stroke-linejoin="round"/>')
        for x, p in points:
            svg.append(f'<circle cx="{x:.1f}" cy="{y(p):.1f}" r="{dot}" fill="{colour}"/>')
        return points[-1][1], label, colour

    ends = []
    chapter_series: dict[str, list] = {}
    for i, r in enumerate(rows):
        for ch, (k, m) in parse_chapters(r["chapters"]).items():
            if m:
                chapter_series.setdefault(ch, []).append((xs[i], 100 * k / m))
    for j, (ch, pts) in enumerate(sorted(chapter_series.items(), key=lambda kv: int(kv[0][2:]))):
        ends.append(series(pts, CHAPTER_COLOURS[j % len(CHAPTER_COLOURS)], 1.5, ch, 2.5))
    overall = [(xs[i], 100 * int(r["exact"]) / int(r["cases"])) for i, r in enumerate(rows)]
    ends.append(series(overall, "#111111", 3.5, "All cases", 4.5))
    for x, p in overall:
        svg.append(f'<text x="{x:.1f}" y="{y(p) - 9:.1f}" text-anchor="middle" font-weight="bold" '
                   f'fill="#111">{p:.1f}%</text>')

    # Legend at the right: overall first, then chapters in order, each with its latest value.
    ends.sort(key=lambda e: (e[1] != "All cases", int(e[1][2:]) if e[1].startswith("P-") else 0))
    for k, (p, label, colour) in enumerate(ends):
        ly = top + 8 + 18 * k
        width = 3.5 if label == "All cases" else 1.5
        weight = ' font-weight="bold"' if label == "All cases" else ""
        svg.append(f'<line x1="{left + pw + 12}" x2="{left + pw + 32}" y1="{ly - 4}" y2="{ly - 4}" '
                   f'stroke="{colour}" stroke-width="{width}"/>')
        svg.append(f'<text x="{left + pw + 38}" y="{ly}" fill="#222"{weight}>'
                   f'{escape(label)} {p:.1f}%</text>')
    svg.append("</svg>")
    CHART.write_text("\n".join(svg) + "\n", encoding="utf-8")
    print(f"wrote {CHART}", file=sys.stderr)


def cmd_compare(args) -> None:
    old, new = load_run(args.old), load_run(args.new)
    co, cn = old["cases"], new["cases"]
    lines = [f"## Change from {args.old}", ""]
    if old["suite_commit"] != new["suite_commit"]:
        lines += [f"Note: different suite commits ({old['suite_commit'][:7]} vs "
                  f"{new['suite_commit'][:7]}), so the counts are not directly comparable.", ""]
    lines += ["| | " + args.old + " | " + args.new + " | change |", "|---|---:|---:|---:|"]
    for key, name in [("exact", "Exact"), ("typography_tolerant", "Typography-tolerant"),
                      ("no_name", "No name returned")]:
        lines.append(f"| {name} | {co[key]} | {cn[key]} | {cn[key] - co[key]:+d} |")
    lines += ["", "### By chapter (exact)", "", "| Chapter | " + args.old + " | " + args.new
              + " | change |", "|---|---:|---:|---:|"]
    for ch, d in new["chapters"].items():
        o = old["chapters"].get(ch, {"exact": 0})
        lines.append(f"| {ch} | {o['exact']} | {d['exact']} | {d['exact'] - o['exact']:+d} |")
    so, sn = old["sections_summary"], new["sections_summary"]
    lines += ["", "### By Blue Book section", "", "| Status | " + args.old + " | " + args.new
              + " | change |", "|---|---:|---:|---:|"]
    for k in STATUSES:
        lines.append(f"| {k} | {so.get(k, 0)} | {sn.get(k, 0)} | {sn.get(k, 0) - so.get(k, 0):+d} |")
    moved = []
    for sec, v in new["sections"].items():
        w = old["sections"].get(sec)
        if w is None or "pass" not in v or w == v:
            continue
        before = f"{w.get('pass', '-')}/{w.get('cases', '-')} ({w['status']})"
        moved.append(f"| {sec} | {before} | {v['pass']}/{v['cases']} ({v['status']}) |")
    lines += ["", "Sections whose pass count changed:", ""]
    if moved:
        lines += [f"| Section | {args.old} | {args.new} |", "|---|---|---|"] + moved
    else:
        lines.append("None.")
    print("\n".join(lines) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("add", help="append a scored run to the history and redraw the chart")
    a.add_argument("label")
    a.add_argument("--note", help="short description of the change, e.g. 'suffix choice fix'")
    a.set_defaults(func=cmd_add)
    c = sub.add_parser("chart", help="redraw the chart from the history")
    c.set_defaults(func=cmd_chart)
    d = sub.add_parser("compare", help="print a markdown comparison of two scored runs")
    d.add_argument("old")
    d.add_argument("new")
    d.set_defaults(func=cmd_compare)
    args = ap.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
