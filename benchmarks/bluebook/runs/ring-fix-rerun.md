# Blue Book suite score: ring-fix-rerun

- Fork commit: `ad0f5cb4fede0c628891e96c7a6e66926aa41029`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T11:41:53Z

**Exact preferred-name matches: 1958 of 2635 cases (74.3%).** Ignoring typography (primes, caret locants): 1958. No name returned: 115.

**OPSIN round trip: 2327 of 2520 returned names (92.3%) parse back to the input structure** (opsin.jar; 2348 parsed at all).

**Speed (per molecule):** full mode median 7.21 ms, mean 18.34 ms, 95th percentile 58 ms, total 48.33 s; fast mode median 3.6 ms, mean 14.27 ms, total 37.6 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 252 | 88.4% | 252 |
| P-2 | 578 | 535 | 92.6% | 535 |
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
| P-1 | 64 | 19 | 4 | 120 | 4 |
| P-2 | 38 | 13 | 0 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 28 | 29 | 72 | 6 | 9 |
| P-5 | 88 | 12 | 21 | 4 | 3 |
| P-6 | 30 | 43 | 2 | 429 | 5 |
| P-7 | 24 | 41 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **339** | **213** | **168** | **1094** | **71** |

Per-section pass counts are in `ring-fix-rerun.json`.
