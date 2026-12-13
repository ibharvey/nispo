#!/usr/bin/env python3
"""Score NISPO against the private Blue Book test suite (ibharvey/nispo-test-suite).

The suite itself is private and is never copied into this repository. This script reads
it from a local checkout (or clones it, if you have access), names every case with this
repository's NISPO, and writes only aggregate scores: counts overall, per Blue Book
chapter and per Blue Book section number. No names, SMILES or book text are written.

Usage:
    python tools/bluebook_baseline.py --suite /path/to/nispo-test-suite
    python tools/bluebook_baseline.py --fetch            # needs read access to the suite
    NISPO_TEST_SUITE=/path/to/nispo-test-suite python tools/bluebook_baseline.py

Outputs (default label "baseline"):
    benchmarks/bluebook/<label>.json   full scores, including per-section pass counts
    benchmarks/bluebook/<label>.md     short summary table
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SUITE_URL = "https://github.com/ibharvey/nispo-test-suite"
DEFAULT_OUT = REPO_ROOT / "benchmarks" / "bluebook"


def fail(msg: str, code: int = 2) -> None:
    print(f"error: {msg}", file=sys.stderr)
    sys.exit(code)


def git_head(path: Path) -> str:
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return "unknown"


def namer_tree_clean() -> bool:
    """True when nispo/ has no uncommitted changes, so the fork commit describes the namer."""
    try:
        out = subprocess.run(["git", "-C", str(REPO_ROOT), "status", "--porcelain", "--", "nispo"],
                             check=True, capture_output=True, text=True).stdout
        return out.strip() == ""
    except Exception:
        return False


def find_suite(args) -> tuple[Path, tempfile.TemporaryDirectory | None]:
    if args.fetch:
        tmp = tempfile.TemporaryDirectory(prefix="nispo-test-suite-")
        dest = Path(tmp.name) / "suite"
        cmd = ["git", "clone", "--depth", "1"]
        if args.ref:
            cmd += ["--branch", args.ref]
        cmd += [SUITE_URL, str(dest)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            fail(f"could not clone {SUITE_URL}. The suite is private: you need read access "
                 f"to it, or pass --suite with a local checkout.\n{res.stderr.strip()}")
        return dest, tmp
    path = args.suite or os.environ.get("NISPO_TEST_SUITE")
    if not path:
        fail("no test suite given. The Blue Book suite is private and is not part of this "
             f"repository. Pass --suite PATH (a checkout of {SUITE_URL}), set NISPO_TEST_SUITE, "
             "or use --fetch if you have read access.")
    return Path(path).expanduser().resolve(), None


def load_suite(suite: Path):
    tests = suite / "tests"
    for f in ("bluebook_spec.py", "bluebook_coverage.py", "bluebook_index.yaml"):
        if not (tests / f).exists():
            fail(f"{suite} does not look like nispo-test-suite (missing tests/{f})")
    sys.path.insert(0, str(tests))
    import bluebook_coverage as cov  # noqa: E402  (from the suite checkout)
    import bluebook_spec as spec  # noqa: E402
    return spec, cov


_TIMEOUT = 10.0


def _init(timeout):
    global _TIMEOUT
    _TIMEOUT = timeout


def _name(smiles: str) -> str:
    import nispo
    try:
        return nispo.smiles_to_iupac(smiles, mode="full", timeout_seconds=_TIMEOUT)
    except Exception as exc:  # NISPO normally returns "" rather than raising
        return "\x00ERR:" + type(exc).__name__


def typography(name: str) -> str:
    """Fold differences that are only typography: primes and caret superscript locants."""
    name = name.replace("′", "'").replace("″", "''").replace("‴", "'''")
    return re.sub(r"\^\{([^}]*)\}|\^\(([^)]*)\)", lambda m: "^" + (m.group(1) or m.group(2)), name)


def chapter_label(n: int) -> str:
    return f"P-{n}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group()
    src.add_argument("--suite", help="path to a checkout of nispo-test-suite")
    src.add_argument("--fetch", action="store_true", help=f"clone {SUITE_URL} (needs access)")
    ap.add_argument("--ref", help="branch or tag of the suite to clone with --fetch")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--timeout", type=float, default=10.0,
                    help="per-molecule full-mode timeout in seconds (NISPO's default is 10)")
    ap.add_argument("--label", default="baseline", help="output file stem")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)

    suite, tmp = find_suite(args)
    spec, cov = load_suite(suite)
    suite_commit = git_head(suite)

    sys.path.insert(0, str(REPO_ROOT))
    import nispo
    import rdkit

    cases = spec.all_cases()
    print(f"suite {suite_commit[:7]}: {len(cases)} cases; naming with {args.jobs} job(s)...",
          file=sys.stderr)
    t0 = time.time()
    with Pool(args.jobs, initializer=_init, initargs=(args.timeout,)) as pool:
        got = pool.map(_name, [c.smiles for c in cases], chunksize=4)
    elapsed = time.time() - t0

    exact = [g == c.name for c, g in zip(cases, got)]
    tolerant = [typography(g) == typography(c.name) for c, g in zip(cases, got)]
    errors = sum(g.startswith("\x00ERR:") for g in got)
    empty = sum(g == "" for g in got)

    per_chapter = defaultdict(Counter)
    for c, ok, tol in zip(cases, exact, tolerant):
        ch = chapter_label(spec.chapter_of(c.section))
        per_chapter[ch]["cases"] += 1
        per_chapter[ch]["exact"] += ok
        per_chapter[ch]["typography_tolerant"] += tol

    result_of = {id(c): ok for c, ok in zip(cases, exact)}
    units = cov.compute(cases=cases)
    sections = {}
    section_counts = defaultdict(Counter)
    for u in units:
        ch = chapter_label(spec.chapter_of(u.id))
        if u.status == cov.EXEMPT:
            status, n, m = "exempt", None, None
        elif not u.cases:
            status, n, m = "no cases yet", None, None
        else:
            m = len(u.cases)
            n = sum(result_of[id(c)] for c in u.cases)
            status = "all pass" if n == m else ("none pass" if n == 0 else "some pass")
        section_counts[ch][status] += 1
        sections[u.id] = {"status": status} if n is None else {"status": status, "pass": n, "cases": m}

    total_sections = sum(section_counts.values(), Counter())
    out = {
        "label": args.label,
        "date_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "fork_commit": git_head(REPO_ROOT),
        "fork_namer_uncommitted_changes": not namer_tree_clean(),
        "suite_repo": SUITE_URL,
        "suite_commit": suite_commit,
        "nispo_version": getattr(nispo, "__version__", "unknown"),
        "rdkit_version": rdkit.__version__,
        "python": platform.python_version(),
        "mode": "full",
        "timeout_seconds": args.timeout,
        "fallback_to_fast": True,
        "jobs": args.jobs,
        "seconds": round(elapsed),
        "scoring": "exact string match with the suite's preferred IUPAC name; "
                   "typography_tolerant also folds primes and caret superscript locants",
        "cases": {
            "total": len(cases),
            "exact": sum(exact),
            "typography_tolerant": sum(tolerant),
            "no_name": empty,
            "errors": errors,
        },
        "chapters": {ch: dict(per_chapter[ch]) for ch in sorted(per_chapter, key=lambda s: int(s[2:]))},
        "sections_summary": dict(total_sections),
        "sections_by_chapter": {ch: dict(section_counts[ch])
                                for ch in sorted(section_counts, key=lambda s: int(s[2:]))},
        "sections": sections,
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    jpath = args.out_dir / f"{args.label}.json"
    jpath.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    mpath = args.out_dir / f"{args.label}.md"
    mpath.write_text(render_md(out))
    if tmp is not None:
        tmp.cleanup()

    c = out["cases"]
    print(f"exact {c['exact']}/{c['total']} ({100 * c['exact'] / c['total']:.1f}%), "
          f"typography-tolerant {c['typography_tolerant']}, no name {c['no_name']}; "
          f"sections {dict(total_sections)}; wrote {jpath} and {mpath}", file=sys.stderr)
    return 0


def pct(a, b):
    return f"{100 * a / b:.1f}%" if b else "n/a"


def render_md(out: dict) -> str:
    c = out["cases"]
    s = out["sections_summary"]
    order = ["all pass", "some pass", "none pass", "no cases yet", "exempt"]
    lines = [
        f"# Blue Book suite score: {out['label']}",
        "",
        f"- Fork commit: `{out['fork_commit']}`"
        + (" (with uncommitted changes in nispo/)" if out["fork_namer_uncommitted_changes"] else ""),
        f"- Suite commit: `{out['suite_commit']}` (private: {out['suite_repo']})",
        f"- NISPO {out['nispo_version']}, {out['mode']} mode, {out['timeout_seconds']:g} s timeout "
        f"with fast fallback; RDKit {out['rdkit_version']}, Python {out['python']}; run {out['date_utc']}",
        "",
        f"**Exact preferred-name matches: {c['exact']} of {c['total']} cases "
        f"({pct(c['exact'], c['total'])}).** Ignoring typography (primes, caret locants): "
        f"{c['typography_tolerant']}. No name returned: {c['no_name']}.",
        "",
        "## By chapter (cases)",
        "",
        "| Chapter | Cases | Exact | % | Typography-tolerant |",
        "|---|---:|---:|---:|---:|",
    ]
    for ch, d in out["chapters"].items():
        lines.append(f"| {ch} | {d['cases']} | {d['exact']} | {pct(d['exact'], d['cases'])} "
                     f"| {d['typography_tolerant']} |")
    lines += [
        "",
        "## By Blue Book section",
        "",
        "A section counts once, by the cases that cite it (or a finer reference inside it).",
        "",
        "| Chapter | " + " | ".join(order) + " |",
        "|---|" + "---:|" * len(order),
    ]
    for ch, d in out["sections_by_chapter"].items():
        lines.append(f"| {ch} | " + " | ".join(str(d.get(k, 0)) for k in order) + " |")
    lines.append("| **All** | " + " | ".join(f"**{s.get(k, 0)}**" for k in order) + " |")
    lines += ["", f"Per-section pass counts are in `{out['label']}.json`.", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
