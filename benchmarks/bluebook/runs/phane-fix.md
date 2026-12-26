# Blue Book suite score: phane-fix

- Fork commit: `2f03412e937294cff22096b628e67aba0faf9dd5`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T12:25:36Z

**Exact preferred-name matches: 2031 of 2635 cases (77.1%).** Ignoring typography (primes, caret locants): 2031. No name returned: 112.

**OPSIN round trip: 2308 of 2523 returned names (91.5%) parse back to the input structure** (opsin.jar; 2329 parsed at all).

**Speed (per molecule):** full mode median 7.43 ms, mean 18.57 ms, 95th percentile 54.53 ms, total 48.92 s; fast mode median 3.21 ms, mean 13.77 ms, total 36.28 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 253 | 88.8% | 253 |
| P-2 | 578 | 570 | 98.6% | 570 |
| P-3 | 304 | 223 | 73.4% | 223 |
| P-4 | 234 | 139 | 59.4% | 139 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 380 | 85.4% | 380 |
| P-7 | 428 | 171 | 40.0% | 171 |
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
| P-7 | 24 | 41 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **374** | **204** | **142** | **1094** | **71** |

Per-section pass counts are in `phane-fix.json`.
