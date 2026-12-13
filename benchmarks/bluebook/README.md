# Blue Book suite scores

Scores of this fork against the private Blue Book test suite
(`ibharvey/nispo-test-suite`), written by `tools/bluebook_baseline.py`.

Only aggregate numbers are kept here: no names, SMILES or Blue Book text.

- `<label>.md`: summary, with exact preferred-name matches per chapter and
  section outcomes (all pass, some pass, none pass, no cases yet, exempt).
- `<label>.json`: the same plus per-section pass counts, the fork commit the
  namer came from, the suite commit, and the NISPO, RDKit and Python versions.

`baseline` is the unchanged upstream code (oxpig/nispo 0.2.2, commit 0b0a881)
against suite commit 541c4b1. Later runs should use a new `--label` and keep
the suite commit the same when comparing.

## Running it

```bash
pip install -e .            # RDKit and PyYAML are needed (the suite's loader uses PyYAML)
python tools/bluebook_baseline.py --suite /path/to/nispo-test-suite --label my-change
python tools/bluebook_baseline.py --fetch --ref main --label my-change
```

The script names every case in full mode (10 s timeout, falling back to fast
mode, as the library does by default). Scoring is an exact string match with
the suite's preferred name; "typography tolerant" also ignores primes and caret
superscript locants. A section counts once, by the cases that cite it or a
finer reference inside it, using the suite's own section index.
