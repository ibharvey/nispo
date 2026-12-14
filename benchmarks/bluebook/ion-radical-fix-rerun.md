# Blue Book suite score: ion-radical-fix-rerun

- Fork commit: `2984df55c078351f617b91b73dfda0af907ada86`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T13:13:14Z

**Exact preferred-name matches: 2086 of 2635 cases (79.2%).** Ignoring typography (primes, caret locants): 2086. No name returned: 95.

**OPSIN round trip: 2338 of 2540 returned names (92.0%) parse back to the input structure** (opsin.jar; 2358 parsed at all).

**Speed (per molecule):** full mode median 7.34 ms, mean 18.46 ms, 95th percentile 54.34 ms, total 48.65 s; fast mode median 3.7 ms, mean 16.24 ms, total 42.8 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 253 | 88.8% | 253 |
| P-2 | 578 | 570 | 98.6% | 570 |
| P-3 | 304 | 225 | 74.0% | 225 |
| P-4 | 234 | 139 | 59.4% | 139 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 380 | 85.4% | 380 |
| P-7 | 428 | 224 | 52.3% | 224 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 64 | 19 | 4 | 120 | 4 |
| P-2 | 41 | 10 | 0 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 55 | 26 | 48 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 33 | 41 | 1 | 429 | 5 |
| P-7 | 31 | 40 | 44 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **381** | **203** | **136** | **1094** | **71** |

Per-section pass counts are in `ion-radical-fix-rerun.json`.
