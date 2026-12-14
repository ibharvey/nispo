#!/usr/bin/env python3
"""Check a fork change before it goes to main, and refuse a regression.

Runs, in order:
  1. the fork's tests with OPSIN in full and fast mode, and the release tests;
  2. the private Blue Book suite on the old main (a temporary git worktree) and on this
     checkout, on the same machine, several times so timings can be compared;
  3. three checks, any of which fails the run (exit code 1):
     - no suite case that the old main named exactly is named differently now;
     - no name that OPSIN read back to the right structure on the old main fails to come
       back now, unless the new name is exactly the suite's preferred name (a correct
       Blue Book name that OPSIN 2.9 cannot read counts in the chart's band, not as a loss);
     - full-mode and fast-mode median time per molecule are not clearly slower (more than
       --speed-tolerance in every paired run, and by more than 0.3 ms).

The suite is private. Its cases are read from the path you give and written only to a
temporary directory outside every checkout (or to --keep DIR, which must also be outside);
nothing from it is written into this repository. Only counts and section numbers are
printed unless you pass --show-cases.

Usage:
    python tools/release_check.py --suite /path/to/nispo-test-suite --opsin /path/to/opsin.jar
    python tools/release_check.py --suite ... --base origin/main --runs 3 --jobs 4
    python tools/release_check.py --suite ... --skip-tests          # scoring and checks only

When it passes, record the run with tools/bluebook_baseline.py and
tools/bluebook_progress.py add (it prints the two commands).
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
BASELINE = REPO_ROOT / "tools" / "bluebook_baseline.py"
CORE_TESTS = ["tests/core", "tests/integration"]
RELEASE_TESTS = ["tests/test_mode_api.py", "tests/test_default_timeout.py",
                 "tests/test_parallel_timeout.py", "tests/test_composition_audit_contract.py",
                 "tests/test_fast_public_separation.py"]


def run(cmd, **kw):
    print("+ " + " ".join(str(c) for c in cmd), file=sys.stderr, flush=True)
    return subprocess.run(cmd, **kw)


def tail(text: str, n: int = 3) -> str:
    return "\n".join(line for line in text.strip().splitlines()[-n:])


def run_tests(jar: str, jobs: int, timeout: int) -> list[tuple[str, bool, str]]:
    env = dict(os.environ, NISPO_OPSIN_JAR=jar)
    results = []
    for mode in ("full", "fast"):
        res = run([sys.executable, "-m", "pytest", *CORE_TESTS, f"--nispo-mode={mode}",
                   "--require-opsin", f"--timeout={timeout}", "-n", str(jobs), "-q",
                   "-p", "no:cacheprovider"], cwd=REPO_ROOT, env=env, capture_output=True, text=True)
        results.append((f"fork tests, {mode} mode", res.returncode == 0, tail(res.stdout, 1)))
    res = run([sys.executable, "-m", "pytest", *RELEASE_TESTS, "-q", "-p", "no:cacheprovider"],
              cwd=REPO_ROOT, env=env, capture_output=True, text=True)
    results.append(("release tests", res.returncode == 0, tail(res.stdout, 1)))
    return results


def score(fork: Path, label: str, args, work: Path, cases_out: Path | None) -> dict:
    cmd = [sys.executable, str(BASELINE), "--suite", str(args.suite), "--opsin", args.opsin,
           "--jobs", str(args.jobs), "--label", label, "--out-dir", str(work), "--fork", str(fork)]
    if cases_out is not None:
        cmd += ["--cases-out", str(cases_out)]
    res = run(cmd, cwd=work, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"error: scoring {fork} failed:\n{tail(res.stderr, 10)}")
    return json.loads((work / f"{label}.json").read_text())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--suite", type=Path, default=os.environ.get("NISPO_TEST_SUITE"),
                    help="checkout of the private nispo-test-suite (or set NISPO_TEST_SUITE)")
    ap.add_argument("--opsin", default=os.environ.get("NISPO_OPSIN_JAR"),
                    help="OPSIN 2.9.0 jar (or set NISPO_OPSIN_JAR)")
    ap.add_argument("--base", default="origin/main", help="old main to compare with")
    ap.add_argument("--runs", type=int, default=3, help="timing runs of each side")
    ap.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    ap.add_argument("--speed-tolerance", type=float, default=0.15,
                    help="largest accepted rise in median ms per molecule (0.15 = 15%%)")
    ap.add_argument("--test-timeout", type=int, default=180)
    ap.add_argument("--skip-tests", action="store_true")
    ap.add_argument("--keep", type=Path, help="keep the private per-case results here "
                    "(must be outside every checkout)")
    ap.add_argument("--show-cases", action="store_true",
                    help="print the lost cases' sections, names and SMILES (local terminal only)")
    args = ap.parse_args(argv)
    if not args.suite or not Path(args.suite).exists():
        ap.error("--suite is required (a local checkout of the private nispo-test-suite)")
    if not args.opsin or not Path(args.opsin).exists():
        ap.error("--opsin is required (path to an OPSIN 2.9.0 jar)")
    args.suite = Path(args.suite).expanduser().resolve()
    args.opsin = str(Path(args.opsin).expanduser().resolve())

    if args.keep:
        work = args.keep.expanduser().resolve()
        if work.is_relative_to(REPO_ROOT):
            ap.error("--keep must be outside this checkout: it holds suite cases")
        work.mkdir(parents=True, exist_ok=True)
        tmp = None
    else:
        tmp = tempfile.TemporaryDirectory(prefix="nispo-release-check-")
        work = Path(tmp.name)

    dirty = run(["git", "status", "--porcelain", "--", "nispo"], cwd=REPO_ROOT,
                capture_output=True, text=True).stdout.strip()
    base_commit = run(["git", "rev-parse", "--short", args.base], cwd=REPO_ROOT,
                      capture_output=True, text=True).stdout.strip()
    head_commit = run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO_ROOT,
                      capture_output=True, text=True).stdout.strip()
    if not base_commit:
        sys.exit(f"error: unknown base {args.base}; fetch it first")

    failures: list[str] = []
    lines = [f"# Release check: {head_commit} against {args.base} ({base_commit})", ""]
    if dirty:
        lines += ["Note: nispo/ has uncommitted changes; commit before recording the run.", ""]

    if not args.skip_tests:
        for what, ok, summary in run_tests(args.opsin, args.jobs, args.test_timeout):
            lines.append(f"- {'PASS' if ok else 'FAIL'} {what}: {summary}")
            if not ok:
                failures.append(f"{what} failed")
        lines.append("")

    base_tree = work / "base"
    run(["git", "worktree", "add", "--detach", str(base_tree), base_commit], cwd=REPO_ROOT,
        check=True, capture_output=True)
    try:
        old_runs, new_runs = [], []
        for k in range(args.runs):
            first = k == 0
            old_runs.append(score(base_tree, f"old{k}", args, work,
                                  work / "old_cases.json" if first else None))
            new_runs.append(score(REPO_ROOT, f"new{k}", args, work,
                                  work / "new_cases.json" if first else None))
    finally:
        run(["git", "worktree", "remove", "--force", str(base_tree)], cwd=REPO_ROOT,
            capture_output=True)

    old_cases = json.loads((work / "old_cases.json").read_text())
    new_cases = json.loads((work / "new_cases.json").read_text())
    key = lambda c: (c["section"], c["smiles"], c["expected"])  # noqa: E731
    old_by = {key(c): c for c in old_cases}

    lost, gained, rt_lost, rt_moved = [], 0, [], 0
    for c in new_cases:
        o = old_by.get(key(c))
        if o is None:
            continue
        if o["ok"] and not c["ok"]:
            lost.append(c)
        gained += (not o["ok"]) and c["ok"]
        if o["roundtrip"] is True and c["roundtrip"] is not True:
            if c["ok"]:
                rt_moved += 1        # a correct Blue Book name OPSIN can't read: band, not loss
            else:
                rt_lost.append(c)

    o0, n0 = old_runs[0], new_runs[0]
    oc, nc = o0["cases"], n0["cases"]
    ort, nrt = o0["opsin_roundtrip"], n0["opsin_roundtrip"]
    lines += [
        "| | old main | this change | change |", "|---|---:|---:|---:|",
        f"| Exact preferred names | {oc['exact']} | {nc['exact']} | {nc['exact'] - oc['exact']:+d} |",
        f"| OPSIN round trip | {ort['same_structure']} | {nrt['same_structure']} "
        f"| {nrt['same_structure'] - ort['same_structure']:+d} |",
    ]
    for k, label in (("standard_name_unreadable", "OPSIN can't read the standard name"),
                     ("true_breaks", "True breaks"), ("name_unparsed", "Other unparsed")):
        if k in ort and k in nrt:
            lines.append(f"| {label} | {ort[k]} | {nrt[k]} | {nrt[k] - ort[k]:+d} |")
    speed = {}
    for mode in ("full", "fast"):
        old_m = statistics.median(r["speed"][mode]["median_ms"] for r in old_runs)
        new_m = statistics.median(r["speed"][mode]["median_ms"] for r in new_runs)
        speed[mode] = (old_m, new_m)
        lines.append(f"| {mode.capitalize()} median ms (median of {args.runs} runs) | {old_m:g} "
                     f"| {new_m:g} | {100 * (new_m - old_m) / old_m:+.1f}% |")
    lines += ["", f"Gained {gained}, lost {len(lost)}. Round trip: {len(rt_lost)} names stopped "
              f"coming back; {rt_moved} correct names moved into the OPSIN-unreadable band.", ""]

    if lost:
        failures.append(f"{len(lost)} case(s) that the old main named exactly now differ, in "
                        + ", ".join(f"{s} ({n})" for s, n in Counter(c['section'] for c in lost).most_common()))
    if rt_lost:
        failures.append(f"{len(rt_lost)} name(s) no longer come back from OPSIN and are not the "
                        "preferred name, in " + ", ".join(
                            f"{s} ({n})" for s, n in Counter(c['section'] for c in rt_lost).most_common()))
    for mode, (old_m, new_m) in speed.items():
        # Slower only if every paired run (old and new scored back to back) says so,
        # so that one noisy run on a shared machine does not fail the check.
        ratios = [n["speed"][mode]["median_ms"] / o["speed"][mode]["median_ms"]
                  for o, n in zip(old_runs, new_runs)]
        if min(ratios) > 1 + args.speed_tolerance and new_m - old_m > 0.3:
            failures.append(f"{mode} mode is slower in every run: median {old_m:g} -> {new_m:g} "
                            "ms per molecule")

    if args.show_cases:
        for title, rows in (("Lost cases", lost), ("Round-trip losses", rt_lost)):
            if rows:
                lines += [f"## {title} (private, do not paste into the fork)", ""]
                lines += [f"- {c['section']}: {c['got']!r}, expected {c['expected']!r} ({c['smiles']})"
                          for c in rows]
                lines.append("")

    if failures:
        lines += ["## FAIL", ""] + [f"- {f}" for f in failures]
    else:
        lines += ["## PASS", "", "Record the run, then merge:", "",
                  f"    python tools/bluebook_baseline.py --suite {args.suite} --opsin {args.opsin} "
                  f"--jobs {args.jobs} --label LABEL",
                  "    python tools/bluebook_progress.py add LABEL --note \"...\" --fork-checks PASSED/TOTAL"]
    print("\n".join(lines))
    if tmp is not None:
        tmp.cleanup()
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
