# Run log

One pair of files per measured version, written by `tools/bluebook_baseline.py`. For the
result, see the [summary](../README.md); this folder is the working record behind it.

- `<label>.md` and `<label>.json`: totals, scores per chapter and section of the IUPAC
  recommendations, OPSIN round trip, timings, and the versions used.
- `history.csv`: one row per run, with a note on what changed.
- `updated-opsin.csv`: the round trip of the same names with an unreleased OPSIN
  ([ibharvey/opsin](https://github.com/ibharvey/opsin/tree/claude/confident-bell-33ch8m), commit
  `6bd2e5b4`, radicals allowed with `-r`). It includes OPSIN's own changes since 2.9 and was
  developed against the same test set, so it is a best case.
- `progress.svg`: chart drawn from those two files.

The test set changed twice during the work: it grew from 2,635 to 6,387 structures on
24 December 2026, and expected names were corrected on 25 and 26 December. Scores are therefore
only comparable between runs with the same `suite_commit`. The summary compares both ends on one set.

## Measuring a change

These steps need read access to the private test set and an OPSIN 2.9.0 jar.

```bash
python tools/bluebook_baseline.py --suite PATH --label NAME --opsin OPSIN_JAR
# optional: --updated-opsin UPDATED_JAR --updated-opsin-version COMMIT
python tools/bluebook_progress.py add NAME --note "what changed"
```

Before merging, `python tools/release_check.py --suite PATH --opsin OPSIN_JAR` runs the tests in
both modes and compares the change with `origin/main`. It fails if a name that was right is lost, a
round trip is lost, or naming is clearly slower. After a merge, `python tools/bluebook_progress.py chart`
redraws the chart and `chart --check` verifies it.
