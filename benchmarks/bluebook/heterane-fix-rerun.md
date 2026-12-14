# Blue Book suite score: heterane-fix-rerun

- Fork commit: `cdd85dd61a9eff50aa8d6fbca18e6d887f548fb7`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T07:35:11Z

**Exact preferred-name matches: 1922 of 2635 cases (72.9%).** Ignoring typography (primes, caret locants): 1922. No name returned: 120.

**OPSIN round trip: 2319 of 2515 returned names (92.2%) parse back to the input structure** (opsin.jar; 2343 parsed at all).

**Speed (per molecule):** full mode median 6.16 ms, mean 16.35 ms, 95th percentile 53.52 ms, total 43.08 s; fast mode median 3.07 ms, mean 12.45 ms, total 32.82 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 252 | 88.4% | 252 |
| P-2 | 578 | 499 | 86.3% | 499 |
| P-3 | 304 | 223 | 73.4% | 223 |
| P-4 | 234 | 109 | 46.6% | 109 |
| P-5 | 227 | 194 | 85.5% | 194 |
| P-6 | 445 | 376 | 84.5% | 376 |
| P-7 | 428 | 171 | 40.0% | 171 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 63 | 20 | 4 | 120 | 4 |
| P-2 | 24 | 26 | 1 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 28 | 29 | 72 | 6 | 9 |
| P-5 | 88 | 12 | 21 | 4 | 3 |
| P-6 | 30 | 43 | 2 | 429 | 5 |
| P-7 | 24 | 41 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **324** | **227** | **169** | **1094** | **71** |

Per-section pass counts are in `heterane-fix-rerun.json`.
