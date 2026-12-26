#!/usr/bin/env python3
"""Track this fork's Blue Book suite score over time.

Each scored run of tools/bluebook_baseline.py writes benchmarks/bluebook/runs/<label>.json.
This script keeps a small history of those runs and redraws the progress chart beside it.
Only aggregate numbers are used: overall and per-chapter counts.

Usage:
    python tools/bluebook_progress.py add LABEL [--note TEXT]   # append a run to the history
    python tools/bluebook_progress.py chart [--check]           # redraw (or check) the chart

After a merge, history.csv needs no hand edits (it merges line by line); run `chart` and
commit progress.svg as generated. A conflict in progress.svg is resolved the same way.
    python tools/bluebook_progress.py compare OLD NEW           # markdown: change from OLD to NEW

Files:
    benchmarks/bluebook/runs/history.csv        one row per measured run
    benchmarks/bluebook/runs/updated-opsin.csv  round trip of those runs with the updated OPSIN
    benchmarks/bluebook/runs/progress.svg       the chart (no plotting library needed)
"""

from __future__ import annotations

import argparse
import datetime as _dt
import csv
import json
import sys
from pathlib import Path
from xml.sax.saxutils import escape

REPO_ROOT = Path(__file__).resolve().parents[1]
BENCH = REPO_ROOT / "benchmarks" / "bluebook" / "runs"
HISTORY = BENCH / "history.csv"
CHART = BENCH / "progress.svg"
UPDATED = BENCH / "updated-opsin.csv"  # apart from history.csv, whose rows merge line by line
UPDATED_FIELDS = ["label", "opsin_version", "same_structure", "named", "standard_unreadable",
                  "true_breaks", "name_unparsed"]
FIELDS = ["date_utc", "label", "fork_commit", "suite_commit", "cases", "exact",
          "typography_tolerant", "no_name", "chapters", "opsin_same_structure", "opsin_named",
          "opsin_standard_unreadable", "opsin_true_breaks", "opsin_name_unparsed",
          "full_median_ms", "full_mean_ms", "fast_median_ms", "fast_mean_ms", "fork_opsin_checks",
          "note"]
STATUSES = ["all pass", "some pass", "none pass", "no cases yet", "exempt"]


def load_run(label: str) -> dict:
    path = BENCH / f"{label}.json"
    if not path.exists():
        sys.exit(f"error: {path} not found; run tools/bluebook_baseline.py --label {label} first")
    return json.loads(path.read_text())


def read_history() -> list[dict]:
    """Rows of history.csv, one per label, oldest first.

    history.csv merges line by line (.gitattributes: merge=union), so after two branches
    each add a run it can hold both rows in either order, a repeated header, or an older
    copy of a re-scored label. Reading normalises all of that: the chart is a pure function
    of this list, and `chart` rewrites the file in this normal form.
    """
    if not HISTORY.exists():
        return []
    with HISTORY.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("label") and r["label"] != "label"]
    latest: dict[str, dict] = {}
    for r in rows:
        if r["label"] not in latest or r["date_utc"] >= latest[r["label"]]["date_utc"]:
            latest[r["label"]] = {k: (r.get(k) or "") for k in FIELDS}
    return sorted(latest.values(), key=lambda r: r["date_utc"])


def write_history(rows: list[dict]) -> None:
    with HISTORY.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_updated() -> dict[str, dict]:
    """Round trip with the updated OPSIN by run label (the last row wins after a merge)."""
    if not UPDATED.exists():
        return {}
    with UPDATED.open(newline="", encoding="utf-8") as fh:
        return {r["label"]: r for r in csv.DictReader(fh) if r.get("label") and r["label"] != "label"}


def write_updated(rows: dict[str, dict]) -> None:
    with UPDATED.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=UPDATED_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows.values())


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
        "fork_opsin_checks": args.fork_checks or "",
    })
    rt, sp = run.get("opsin_roundtrip") or {}, run.get("speed") or {}
    if rt:
        rows[-1].update(opsin_same_structure=rt["same_structure"], opsin_named=rt["named"])
        if "standard_name_unreadable" in rt:
            rows[-1].update(opsin_standard_unreadable=rt["standard_name_unreadable"],
                            opsin_true_breaks=rt["true_breaks"],
                            opsin_name_unparsed=rt["name_unparsed"])
    for mode in ("full", "fast"):
        if sp.get(mode):
            rows[-1][f"{mode}_median_ms"] = sp[mode]["median_ms"]
            rows[-1][f"{mode}_mean_ms"] = sp[mode]["mean_ms"]
    rows.sort(key=lambda r: r["date_utc"])
    write_history(rows)
    up = run.get("updated_opsin_roundtrip")
    if up:
        updated = read_updated()
        updated[args.label] = {
            "label": args.label, "opsin_version": up.get("version", ""),
            "same_structure": up["same_structure"], "named": up["named"],
            "standard_unreadable": up["standard_name_unreadable"],
            "true_breaks": up["true_breaks"], "name_unparsed": up["name_unparsed"]}
        write_updated(updated)
    print(f"history: {len(rows)} run(s); added {args.label}", file=sys.stderr)
    cmd_chart(args)


# A colour-blind-safe qualitative palette (Okabe-Ito plus greys), one per chapter.
CHAPTER_COLOURS = ["#E69F00", "#56B4E9", "#009E73", "#999933", "#0072B2", "#D55E00",
                   "#CC79A7", "#7F7F7F", "#A6761D", "#666666"]


def _num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def cmd_chart(args=None) -> None:
    """Three stacked panels sharing one x axis (one column per run):
    1. exact preferred names, overall and by chapter;
    2. OPSIN round trip on the same cases (names that parse back to the input), with a band
       for cases whose standard IUPAC name OPSIN 2.9 cannot read, and the round trip of the
       same names with the updated OPSIN;
    3. naming speed, median and mean milliseconds per molecule in full and fast mode.
    """
    rows = read_history()
    if not rows:
        sys.exit("error: history is empty; add a run first")
    if not (args is not None and getattr(args, "check", False)):
        write_history(rows)
    W = 800
    left, right = 60, 190
    pw = W - left - right
    n = len(rows)
    # A real time axis: each run sits at the time it was scored, so many runs on one day
    # stay in order without crowding labels; ticks mark days only.
    times = [_dt.datetime.strptime(r["date_utc"], "%Y-%m-%dT%H:%M:%SZ") for r in rows]
    span = max((times[-1] - times[0]).total_seconds(), 3600.0)
    pad = max(span * 0.04, 1800.0)
    t_lo = times[0] - _dt.timedelta(seconds=pad)
    t_hi = times[-1] + _dt.timedelta(seconds=pad)
    total = (t_hi - t_lo).total_seconds()

    def tx(t):
        return left + pw * (t - t_lo).total_seconds() / total

    xs = [tx(t) for t in times]
    svg_body: list[str] = []

    def panel(top, ph, title, subtitle, lo, hi, ticks, fmt):
        def y(v):
            return top + ph * (1 - (v - lo) / (hi - lo))
        svg_body.append(f'<text x="{left}" y="{top - 22}" font-size="14" font-weight="bold" '
                        f'fill="#222">{escape(title)}</text>')
        svg_body.append(f'<text x="{left}" y="{top - 8}" fill="#555">{escape(subtitle)}</text>')
        for t in ticks:
            svg_body.append(f'<line x1="{left}" x2="{left + pw}" y1="{y(t):.1f}" y2="{y(t):.1f}" '
                            'stroke="#e3e3e3"/>')
            svg_body.append(f'<text x="{left - 8}" y="{y(t) + 4:.1f}" text-anchor="end" '
                            f'fill="#555">{fmt(t)}</text>')
        return y

    legend_rows: list[list] = []

    def series(y, points, colour, width, label, dot, value_fmt, dash=""):
        points = [(x, v) for x, v in points if v is not None]
        if not points:
            return
        pts = " ".join(f"{x:.1f},{y(v):.1f}" for x, v in points)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        if len(points) > 1:
            svg_body.append(f'<polyline points="{pts}" fill="none" stroke="{colour}" '
                            f'stroke-width="{width}" stroke-linejoin="round"{dash_attr}/>')
        for x, v in points:
            svg_body.append(f'<circle cx="{x:.1f}" cy="{y(v):.1f}" r="{dot}" fill="{colour}"/>')
        legend_rows[-1].append((label, colour, width, dash, value_fmt(points[-1][1])))

    def legend(top):
        for k, (label, colour, width, dash, value) in enumerate(legend_rows[-1]):
            ly = top + 8 + 17 * k
            dash_attr = f' stroke-dasharray="{dash}"' if dash and dash != "box" else ""
            weight = ' font-weight="bold"' if width > 3 and dash != "box" else ""
            if dash == "box":
                svg_body.append(f'<rect x="{left + pw + 12}" y="{ly - 10}" width="20" height="12" '
                                f'fill="{colour}"/>')
            elif width:
                svg_body.append(f'<line x1="{left + pw + 12}" x2="{left + pw + 32}" y1="{ly - 4}" '
                                f'y2="{ly - 4}" stroke="{colour}" stroke-width="{width}"{dash_attr}/>')
            svg_body.append(f'<text x="{left + pw + 38}" y="{ly}" fill="#222"{weight}>'
                            f'{escape((label + " " + value).strip())}</text>')

    pct_fmt = lambda v: f"{v:.1f}%"  # noqa: E731

    # Panel 1: exact preferred names.
    top1, ph1 = 70, 230
    y1 = panel(top1, ph1, "Exact IUPAC preferred names on the Blue Book test suite",
               "Share of suite cases named exactly; thick line = all cases, thin lines = chapters",
               0, 100, range(0, 101, 20), lambda t: f"{t:g}%")
    legend_rows.append([])
    overall = [(xs[i], 100 * int(r["exact"]) / int(r["cases"])) for i, r in enumerate(rows)]
    series(y1, overall, "#111111", 3.5, "All cases", 4.5, pct_fmt)
    chapter_series: dict[str, list] = {}
    for i, r in enumerate(rows):
        for ch, (k, m) in parse_chapters(r["chapters"]).items():
            if m:
                chapter_series.setdefault(ch, []).append((xs[i], 100 * k / m))
    for j, (ch, pts) in enumerate(sorted(chapter_series.items(), key=lambda kv: int(kv[0][2:]))):
        series(y1, pts, CHAPTER_COLOURS[j % len(CHAPTER_COLOURS)], 1.5, ch, 2.5, pct_fmt)
    legend(top1)

    # Panel 2: OPSIN round trip, with a band on top for cases whose standard name OPSIN
    # cannot read (so no correct name for them can come back with this OPSIN).
    top2, ph2 = top1 + ph1 + 75, 140

    def share(r, col):
        v, named = _num(r.get(col)), _num(r.get("opsin_named"))
        return 100 * v / named if v is not None and named else None

    rt = [(xs[i], share(r, "opsin_same_structure")) for i, r in enumerate(rows)]
    band = [(xs[i], share(r, "opsin_standard_unreadable")) for i, r in enumerate(rows)]
    known = [v for _, v in rt if v is not None]
    lo2 = max(0, (min(known) if known else 80) - 5)
    lo2 = 5 * int(lo2 // 5)
    y2 = panel(top2, ph2, "OPSIN round trip on the same cases",
               "Names parsed back to the input; updated OPSIN allows radicals; shaded: standard name 2.9 can't read",
               lo2, 100, range(lo2, 101, 5), lambda t: f"{t:g}%")
    legend_rows.append([])
    stacked = [(x, v, b) for (x, v), (_, b) in zip(rt, band) if v is not None and b is not None]
    band_colour = "#9ecae1"
    if stacked:
        upper = " ".join(f"{x:.1f},{y2(min(100, v + b)):.1f}" for x, v, b in stacked)
        lower = " ".join(f"{x:.1f},{y2(v):.1f}" for x, v, _ in reversed(stacked))
        if len(stacked) > 1:
            svg_body.append(f'<polygon points="{upper} {lower}" fill="{band_colour}" '
                            'fill-opacity="0.75" stroke="none"/>')
        else:
            x, v, b = stacked[0]
            svg_body.append(f'<rect x="{x - 6:.1f}" y="{y2(min(100, v + b)):.1f}" width="12" '
                            f'height="{y2(v) - y2(min(100, v + b)):.1f}" fill="{band_colour}"/>')
    updated = read_updated()
    series(y2, [(xs[i], 100 * int(u["same_structure"]) / int(u["named"])) for i, r in enumerate(rows)
                if (u := updated.get(r["label"]))], "#D55E00", 3, "Updated OPSIN", 4, pct_fmt)
    series(y2, rt, "#0072B2", 3, "OPSIN 2.9", 4, pct_fmt)
    if stacked:
        legend_rows[-1].append(("OPSIN 2.9 can't read", band_colour, 1, "box", ""))
        legend_rows[-1].append(("the standard name", band_colour, 0, "",
                                f"+{stacked[-1][2]:.1f}%"))
        breaks = _num(rows[-1].get("opsin_true_breaks"))
        if breaks is not None:
            legend_rows[-1].append((f"True breaks (2.9): {int(breaks)}", band_colour, 0, "", ""))
    legend(top2)

    # Panel 3: speed.
    top3, ph3 = top2 + ph2 + 75, 120
    speed_cols = [("full_median_ms", "Full, median", "#D55E00", ""), ("full_mean_ms", "Full, mean", "#D55E00", "5,4"),
                  ("fast_median_ms", "Fast, median", "#009E73", ""), ("fast_mean_ms", "Fast, mean", "#009E73", "5,4")]
    vals = [_num(r.get(c)) for r in rows for c, *_ in speed_cols]
    vals = [v for v in vals if v is not None]
    hi3 = max(vals) * 1.25 if vals else 10
    step = next(s for s in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if hi3 / s <= 6)
    hi3 = step * (int(hi3 // step) + 1)
    y3 = panel(top3, ph3, "Naming speed on the same cases",
               "Milliseconds per molecule (lower is better); compare only runs on the same machine (see each run's notes)",
               0, hi3, range(0, int(hi3) + 1, step), lambda t: f"{t:g} ms")
    legend_rows.append([])
    for col, label, colour, dash in speed_cols:
        series(y3, [(xs[i], _num(r.get(col))) for i, r in enumerate(rows)], colour, 2, label, 3,
               lambda v: f"{v:.1f} ms", dash)
    legend(top3)

    # Shared x axis under the last panel: a line at each midnight (UTC) through every panel,
    # and each day's date centred on its part of the axis.
    base = top3 + ph3
    grid = []
    day = _dt.datetime(t_lo.year, t_lo.month, t_lo.day)
    while day < t_hi:
        start, end = max(day, t_lo), min(day + _dt.timedelta(days=1), t_hi)
        if day > t_lo:
            grid.append(f'<line x1="{tx(day):.1f}" x2="{tx(day):.1f}" y1="{top1}" y2="{base + 6}" '
                        'stroke="#bbbbbb" stroke-dasharray="2,3"/>')
        width = tx(end) - tx(start)
        if width >= 40:
            svg_body.append(f'<text x="{(tx(start) + tx(end)) / 2:.1f}" y="{base + 20}" '
                            f'text-anchor="middle" fill="#222">{day.strftime("%b")} {day.day}</text>')
        day += _dt.timedelta(days=1)
    svg_body[:0] = grid
    svg_body.append(f'<line x1="{left}" x2="{left + pw}" y1="{base}" y2="{base}" stroke="#999"/>')
    for x in xs:
        svg_body.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{base}" y2="{base + 5}" stroke="#555"/>')
    svg_body.append(f'<text x="{left}" y="{base + 40}" fill="#777">Each tick is one scored run, '
                    f'at its time (UTC); run names and commits are in history.csv.</text>')
    H = base + 62
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" font-family="Helvetica, Arial, sans-serif" font-size="12">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>', *svg_body, "</svg>"]
    text = "\n".join(svg) + "\n"
    if args is not None and getattr(args, "check", False):
        if not CHART.exists() or CHART.read_text(encoding="utf-8") != text:
            sys.exit(f"error: {CHART.name} is not the chart drawn from history.csv; "
                     "run: python tools/bluebook_progress.py chart")
        print(f"{CHART.name} matches history.csv", file=sys.stderr)
        return
    CHART.write_text(text, encoding="utf-8")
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
    ro, rn = old.get("opsin_roundtrip"), new.get("opsin_roundtrip")
    if ro and rn:
        lines.append(f"| OPSIN round trip (same structure) | {ro['same_structure']} of {ro['named']} "
                     f"| {rn['same_structure']} of {rn['named']} "
                     f"| {rn['same_structure'] - ro['same_structure']:+d} |")
    for mode in ("full", "fast"):
        so_, sn_ = (old.get("speed") or {}).get(mode), (new.get("speed") or {}).get(mode)
        if so_ and sn_:
            for k, label in (("median_ms", "median"), ("mean_ms", "mean")):
                lines.append(f"| {mode.capitalize()} mode {label} ms per molecule | {so_[k]:g} | {sn_[k]:g} "
                             f"| {100 * (sn_[k] - so_[k]) / so_[k]:+.1f}% |")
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
    a.add_argument("--fork-checks", help="the fork's own OPSIN checks for this commit, as passed/total")
    a.set_defaults(func=cmd_add)
    c = sub.add_parser("chart", help="redraw the chart from the history (also tidies "
                       "history.csv after a line-by-line merge)")
    c.add_argument("--check", action="store_true",
                   help="change nothing; fail if progress.svg differs from the chart drawn "
                   "from history.csv")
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
