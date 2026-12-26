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
    benchmarks/bluebook/runs/<label>.json   full scores, including per-section pass counts
    benchmarks/bluebook/runs/<label>.md     short summary table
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
DEFAULT_OUT = REPO_ROOT / "benchmarks" / "bluebook" / "runs"


def fail(msg: str, code: int = 2) -> None:
    print(f"error: {msg}", file=sys.stderr)
    sys.exit(code)


def git_head(path: Path) -> str:
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return "unknown"


def namer_tree_clean(root: Path = REPO_ROOT) -> bool:
    """True when nispo/ has no uncommitted changes, so the fork commit describes the namer."""
    try:
        out = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--", "nispo"],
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


def _name_timed(smiles: str, mode: str = "full") -> tuple[str, float]:
    import nispo
    t0 = time.perf_counter()
    try:
        name = nispo.smiles_to_iupac(smiles, mode=mode, timeout_seconds=_TIMEOUT)
    except Exception as exc:  # NISPO normally returns "" rather than raising
        name = "\x00ERR:" + type(exc).__name__
    return name, time.perf_counter() - t0


def _name(smiles: str) -> tuple[str, float]:
    return _name_timed(smiles, "full")


def _name_fast(smiles: str) -> tuple[str, float]:
    return _name_timed(smiles, "fast")


def timing_summary(seconds: list[float]) -> dict:
    """Per-molecule wall time inside the worker, in milliseconds."""
    ms = sorted(1000 * s for s in seconds)
    if not ms:
        return {}
    def q(f):
        return round(ms[min(len(ms) - 1, int(f * len(ms)))], 2)
    return {"molecules": len(ms), "median_ms": q(0.5), "p95_ms": q(0.95), "max_ms": round(ms[-1], 2),
            "mean_ms": round(sum(ms) / len(ms), 2), "total_s": round(sum(ms) / 1000, 2)}


def typography(name: str) -> str:
    """Fold differences that are only typography: primes and caret superscript locants."""
    name = name.replace("′", "'").replace("″", "''").replace("‴", "'''")
    return re.sub(r"\^\{([^}]*)\}|\^\(([^)]*)\)", lambda m: "^" + (m.group(1) or m.group(2)), name)


def _canonical(smiles: str):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return Chem.MolToSmiles(mol) if mol is not None else None


def _opsin_parse(jar_path: Path, names: list[str], options: tuple[str, ...] = ()) -> list[str]:
    with tempfile.TemporaryDirectory(prefix="nispo-opsin-") as tmp:
        src, dst = Path(tmp) / "names.txt", Path(tmp) / "smiles.txt"
        src.write_text("\n".join(n.replace("\n", " ") for n in names) + "\n", encoding="utf-8")
        subprocess.run(["java", "-jar", str(jar_path), *options, "-osmi", str(src), str(dst)],
                       check=True, capture_output=True)
        parsed = dst.read_text(encoding="utf-8").split("\n")[:len(names)]
    return parsed + [""] * (len(names) - len(parsed))


def opsin_roundtrip(jar: str, inputs: list[str], names: list[str],
                    preferred: list[str] | None = None, options: tuple[str, ...] = ()) -> dict:
    """Parse every returned name with OPSIN and count those that give the input structure.

    Structures are compared as RDKit canonical isomeric SMILES (stereo, isotopes and
    charges included). A name OPSIN cannot parse counts as not recovered.

    With ``preferred`` (the suite's preferred IUPAC names), each name that does not come
    back is put in one of three groups, so that a fall caused by OPSIN rather than by
    this fork can be told apart:
      standard_name_unreadable  OPSIN does not get the input structure back from the
                                suite's own preferred name either, so no correctly
                                named case here can round trip with this OPSIN;
      true_breaks               OPSIN reads this fork's name but gets another structure;
      name_unparsed             OPSIN cannot parse this fork's name, though it reads the
                                preferred name.
    """
    jar_path = Path(jar).expanduser().resolve()
    if not jar_path.exists():
        fail(f"OPSIN jar not found: {jar_path}")
    named = [i for i, n in enumerate(names) if n and not n.startswith("\x00ERR:")]
    parsed = _opsin_parse(jar_path, [names[i] for i in named], options)
    canon_in = {i: _canonical(inputs[i]) for i in named}
    back = [bool(smi) and _canonical(smi) is not None and _canonical(smi) == canon_in[i]
            for i, smi in zip(named, parsed)]
    out = {
        "named": len(named),
        "parsed": sum(1 for smi in parsed if smi),
        "same_structure": sum(back),
        "opsin": jar_path.name,
        "comparison": "RDKit canonical isomeric SMILES of OPSIN's parse vs the input",
    }
    per_case = {i: ok for i, ok in zip(named, back)}
    out["_per_case"] = per_case
    if preferred is not None:
        missed = [(i, smi) for i, smi, ok in zip(named, parsed, back) if not ok]
        standard = _opsin_parse(jar_path, [preferred[i] for i, _ in missed], options)
        unreadable = breaks = unparsed = 0
        for (i, smi), std in zip(missed, standard):
            if not (std and _canonical(std) == canon_in[i]):
                unreadable += 1
                per_case[i] = "standard_name_unreadable"
            elif smi:
                breaks += 1
            else:
                unparsed += 1
        out.update(standard_name_unreadable=unreadable, true_breaks=breaks,
                   name_unparsed=unparsed)
    return out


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
    ap.add_argument("--opsin", help="path to an OPSIN jar (or set NISPO_OPSIN_JAR); also scores "
                    "how many of NISPO's names OPSIN parses back to the input structure")
    ap.add_argument("--updated-opsin", help="path to a jar of the updated OPSIN (ibharvey/opsin); "
                    "scores the round trip a second time with it, with radicals allowed (-r)")
    ap.add_argument("--updated-opsin-version", default="", help="its commit, kept with the score")
    ap.add_argument("--fork", type=Path, default=REPO_ROOT,
                    help="checkout of this fork whose nispo/ is scored (default: this one); "
                    "used by tools/release_check.py to score the old main from a worktree")
    ap.add_argument("--cases-out", type=Path,
                    help="PRIVATE per-case results (suite names and SMILES) for "
                    "tools/release_check.py; must be outside every fork checkout")
    args = ap.parse_args(argv)
    fork = args.fork.expanduser().resolve()
    if args.cases_out is not None:
        target = args.cases_out.expanduser().resolve()
        for root in {REPO_ROOT, fork}:
            if target.is_relative_to(root):
                fail(f"--cases-out {target} is inside {root}; suite cases must never be "
                     "written into the fork. Use a temporary directory.")

    suite, tmp = find_suite(args)
    spec, cov = load_suite(suite)
    suite_commit = git_head(suite)

    sys.path.insert(0, str(fork))
    import nispo
    if not Path(nispo.__file__).resolve().is_relative_to(fork):
        fail(f"imported nispo from {nispo.__file__}, not from {fork}")
    import rdkit

    # Chapter P-10's semisystematic names (D-glucose) are not preferred IUPAC names, so
    # they say nothing about how well nispo gives those.
    # A disputed name is one the book prints but contradicts elsewhere.
    every = spec.all_cases()
    cases = [c for c in every if getattr(c, "nomenclature", "preferred") == "preferred"]
    if len(cases) < len(every):
        print(f"leaving out {len(every) - len(cases)} cases with semisystematic or disputed names", file=sys.stderr)
    print(f"suite {suite_commit[:7]}: {len(cases)} cases; naming with {args.jobs} job(s)...",
          file=sys.stderr)
    t0 = time.time()
    with Pool(args.jobs, initializer=_init, initargs=(args.timeout,)) as pool:
        # Warm each worker (imports, caches) so the first molecules are not billed for it.
        pool.map(_name, ["CCO"] * args.jobs * 2, chunksize=1)
        timed = pool.map(_name, [c.smiles for c in cases], chunksize=4)
        timed_fast = pool.map(_name_fast, [c.smiles for c in cases], chunksize=4)
    elapsed = time.time() - t0
    got = [name for name, _ in timed]
    speed = {"full": timing_summary([t for _, t in timed]),
             "fast": timing_summary([t for _, t in timed_fast]),
             "jobs": args.jobs, "cpu_count": os.cpu_count(),
             "note": "per-molecule wall time inside the worker; compare runs only on the same machine "
                     "and job count"}

    exact = [g == c.name for c, g in zip(cases, got)]
    tolerant = [typography(g) == typography(c.name) for c, g in zip(cases, got)]
    errors = sum(g.startswith("\x00ERR:") for g in got)
    empty = sum(g == "" for g in got)

    opsin_jar = args.opsin or os.environ.get("NISPO_OPSIN_JAR") or os.environ.get("OPSIN_JAR")
    roundtrip = opsin_roundtrip(opsin_jar, [c.smiles for c in cases], got,
                                [c.name for c in cases]) if opsin_jar else None
    per_case_rt = roundtrip.pop("_per_case") if roundtrip else {}
    updated = None
    if args.updated_opsin:
        updated = opsin_roundtrip(args.updated_opsin, [c.smiles for c in cases], got,
                                  [c.name for c in cases], ("-r",))
        updated.pop("_per_case")
        updated.update(version=args.updated_opsin_version, options="-r")
    if args.cases_out is not None:
        args.cases_out.parent.mkdir(parents=True, exist_ok=True)
        args.cases_out.write_text(json.dumps([
            {"section": c.section, "smiles": c.smiles, "expected": c.name, "got": g,
             "ok": g == c.name, "roundtrip": per_case_rt.get(i)}
            for i, (c, g) in enumerate(zip(cases, got))], ensure_ascii=False) + "\n")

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
        "fork_commit": git_head(fork),
        "fork_namer_uncommitted_changes": not namer_tree_clean(fork),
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
        "opsin_roundtrip": roundtrip,
        **({"updated_opsin_roundtrip": updated} if updated else {}),
        "speed": speed,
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
    ]
    rt = out.get("opsin_roundtrip")
    if rt:
        lines += [
            f"**OPSIN round trip: {rt['same_structure']} of {rt['named']} returned names "
            f"({pct(rt['same_structure'], rt['named'])}) parse back to the input structure** "
            f"({rt['opsin']}; {rt['parsed']} parsed at all).",
            "",
        ]
        if "standard_name_unreadable" in rt:
            lines += [
                f"Of the {rt['named'] - rt['same_structure']} that do not come back: "
                f"{rt['standard_name_unreadable']} are cases where OPSIN cannot get the structure "
                f"back from the suite's own preferred IUPAC name either; {rt['true_breaks']} are "
                f"true breaks (OPSIN reads this fork's name but gets another structure); "
                f"{rt['name_unparsed']} are names OPSIN cannot parse although it reads the "
                f"preferred name.",
                "",
            ]
    up = out.get("updated_opsin_roundtrip")
    if up:
        lines += [
            f"**Updated OPSIN (radicals allowed): {up['same_structure']} of {up['named']} "
            f"({pct(up['same_structure'], up['named'])}) parse back to the input structure**; "
            f"{up['true_breaks']} true breaks.",
            "",
        ]
    sp = out.get("speed")
    if sp and sp.get("full"):
        f, q = sp["full"], sp.get("fast") or {}
        lines += [
            f"**Speed (per molecule):** full mode median {f['median_ms']:g} ms, mean {f['mean_ms']:g} ms, "
            f"95th percentile {f['p95_ms']:g} ms, total {f['total_s']:g} s"
            + (f"; fast mode median {q['median_ms']:g} ms, mean {q['mean_ms']:g} ms, total {q['total_s']:g} s"
               if q else "")
            + f" ({sp['jobs']} jobs on {sp['cpu_count']} CPUs).",
            "",
        ]
    lines += [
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
