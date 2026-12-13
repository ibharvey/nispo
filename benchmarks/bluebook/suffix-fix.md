# Blue Book suite score: suffix-fix

- Fork commit: `e25e936eaaf2398728e9b466994bd60ab8a4b690`
- Suite commit: `541c4b1c69c930115c21f4225c4b52a85b772fc1` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-13T16:00:51Z

**Exact preferred-name matches: 1740 of 2635 cases (66.0%).** Ignoring typography (primes, caret locants): 1798. No name returned: 123.

The OPSIN round trip and speed lines were measured later on the same code and suite commit (see `backfilled` in the JSON).

**OPSIN round trip: 2289 of 2512 returned names (91.1%) parse back to the input structure** (opsin-cli-2.9.0-jar-with-dependencies.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 5.3 ms, mean 13.51 ms, 95th percentile 45.63 ms, total 35.59 s; fast mode median 2.76 ms, mean 11.63 ms, total 30.64 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 243 | 85.3% | 245 |
| P-2 | 578 | 427 | 73.9% | 427 |
| P-3 | 304 | 198 | 65.1% | 216 |
| P-4 | 234 | 96 | 41.0% | 103 |
| P-5 | 227 | 180 | 79.3% | 192 |
| P-6 | 445 | 337 | 75.7% | 355 |
| P-7 | 428 | 161 | 37.6% | 162 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 58 | 22 | 7 | 120 | 4 |
| P-2 | 18 | 27 | 6 | 263 | 3 |
| P-3 | 25 | 30 | 14 | 0 | 9 |
| P-4 | 24 | 29 | 76 | 6 | 9 |
| P-5 | 80 | 13 | 28 | 4 | 3 |
| P-6 | 19 | 48 | 8 | 429 | 5 |
| P-7 | 18 | 44 | 53 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **280** | **241** | **199** | **1094** | **71** |

Per-section pass counts are in `suffix-fix.json`.
## What changed

Commit `e25e936` adds a principal-class gate: when the namer chooses among candidate names, it keeps only those that express the senior characteristic group (Blue Book P-41 seniority order) as the suffix. The ring and chain writers were adjusted to rank by that class and its suffix locants first.

Case by case against the same suite commit, 4 cases now pass that failed at baseline and no case that passed at baseline fails now.

## Change from baseline (same suite commit)

| | baseline | suffix-fix | change |
|---|---:|---:|---:|
| Exact | 1736 | 1740 | +4 |
| Typography-tolerant | 1794 | 1798 | +4 |
| No name returned | 123 | 123 | +0 |

### By chapter (exact)

| Chapter | baseline | suffix-fix | change |
|---|---:|---:|---:|
| P-1 | 243 | 243 | +0 |
| P-2 | 427 | 427 | +0 |
| P-3 | 197 | 198 | +1 |
| P-4 | 95 | 96 | +1 |
| P-5 | 180 | 180 | +0 |
| P-6 | 335 | 337 | +2 |
| P-7 | 161 | 161 | +0 |
| P-8 | 40 | 40 | +0 |
| P-9 | 58 | 58 | +0 |

### By Blue Book section

| Status | baseline | suffix-fix | change |
|---|---:|---:|---:|
| all pass | 280 | 280 | +0 |
| some pass | 241 | 241 | +0 |
| none pass | 199 | 199 | +0 |
| no cases yet | 1094 | 1094 | +0 |
| exempt | 71 | 71 | +0 |

Sections whose pass count changed:

| Section | baseline | suffix-fix |
|---|---|---|
| P-35.2.2 | 3/15 (some pass) | 4/15 (some pass) |
| P-41 | 23/27 (some pass) | 24/27 (some pass) |
| P-61.4 | 4/7 (some pass) | 6/7 (some pass) |

## Known issues (not fixed in this change)

A check on about 6,000 made-up molecules with two characteristic groups (not part of the suite) found that the fix changes 691 names. Most of the new names look like correct preferred names, but:

- about 9 number the chain from the wrong end, giving the suffix a higher locant than it should have;
- about 15 use odd replacement-style prefixes (for example a "-selenaethyl" style prefix) instead of the usual substituent prefix.

Those names were not checked with OPSIN.

## Fork tests

Correction (Dec 13, 2026): this commit was first tested without OPSIN, and its notes said the fork's tests pass. With OPSIN 2.9.0, 3 of 1,961 full-mode checks (and 1 of 1,630 fast-mode checks) fail at this commit: 3 names no longer parse back to the input structure. All 3 pass at baseline. They are fixed in `fae5ca6`; see `roundtrip-fix.md`.
