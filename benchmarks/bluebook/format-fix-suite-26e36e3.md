# Blue Book suite score: format-fix-suite-26e36e3

- Fork commit: `fb28b54ca93b1d7b8d80a68d016c4bac6dd528e6`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-13T19:15:31Z

**Exact preferred-name matches: 1844 of 2635 cases (70.0%).** Ignoring typography (primes, caret locants): 1856. No name returned: 123.

**OPSIN round trip: 2290 of 2512 returned names (91.2%) parse back to the input structure** (opsin.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 6.62 ms, mean 17.61 ms, 95th percentile 59.9 ms, total 46.4 s; fast mode median 3.44 ms, mean 14.42 ms, total 38 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 249 | 87.4% | 252 |
| P-2 | 578 | 436 | 75.4% | 436 |
| P-3 | 304 | 223 | 73.4% | 223 |
| P-4 | 234 | 106 | 45.3% | 106 |
| P-5 | 227 | 194 | 85.5% | 194 |
| P-6 | 445 | 367 | 82.5% | 376 |
| P-7 | 428 | 171 | 40.0% | 171 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 58 | 23 | 6 | 120 | 4 |
| P-2 | 20 | 26 | 5 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 27 | 30 | 72 | 6 | 9 |
| P-5 | 88 | 12 | 21 | 4 | 3 |
| P-6 | 28 | 44 | 3 | 429 | 5 |
| P-7 | 24 | 41 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **312** | **232** | **176** | **1094** | **71** |

Per-section pass counts are in `format-fix-suite-26e36e3.json`.
