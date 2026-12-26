# Blue Book suite score: prefix-fix

- Fork commit: `3f45e23760429a2e86ebf4de6ad62fb0f11aa5bd`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T13:13:43Z

**Exact preferred-name matches: 2117 of 2635 cases (80.3%).** Ignoring typography (primes, caret locants): 2117. No name returned: 87.

**OPSIN round trip: 2350 of 2548 returned names (92.2%) parse back to the input structure** (opsin.jar; 2366 parsed at all).

**Speed (per molecule):** full mode median 7 ms, mean 17.25 ms, 95th percentile 50.17 ms, total 45.47 s; fast mode median 4.15 ms, mean 17.47 ms, total 46.05 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 254 | 89.1% | 254 |
| P-2 | 578 | 570 | 98.6% | 570 |
| P-3 | 304 | 247 | 81.2% | 247 |
| P-4 | 234 | 139 | 59.4% | 139 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 388 | 87.2% | 388 |
| P-7 | 428 | 224 | 52.3% | 224 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 65 | 18 | 4 | 120 | 4 |
| P-2 | 41 | 10 | 0 | 263 | 3 |
| P-3 | 33 | 25 | 11 | 0 | 9 |
| P-4 | 55 | 26 | 48 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 35 | 39 | 1 | 429 | 5 |
| P-7 | 31 | 40 | 44 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **388** | **197** | **135** | **1094** | **71** |

Per-section pass counts are in `prefix-fix.json`.
