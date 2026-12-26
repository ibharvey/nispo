# Blue Book suite score: p82-isotopes

- Fork commit: `76eb102e7abed20efb921b57b3feb5ec8a408fec`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-15T00:47:07Z

**Exact preferred-name matches: 2195 of 2635 cases (83.3%).** Ignoring typography (primes, caret locants): 2195. No name returned: 70.

**OPSIN round trip: 2354 of 2565 returned names (91.8%) parse back to the input structure** (opsin.jar; 2371 parsed at all).

Of the 211 that do not come back: 199 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 10 are true breaks (OPSIN reads this fork's name but gets another structure); 2 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.3 ms, mean 15.07 ms, 95th percentile 44.05 ms, total 39.71 s; fast mode median 3.1 ms, mean 12.2 ms, total 32.15 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 254 | 89.1% | 254 |
| P-2 | 578 | 572 | 99.0% | 572 |
| P-3 | 304 | 248 | 81.6% | 248 |
| P-4 | 234 | 145 | 62.0% | 145 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 390 | 87.6% | 390 |
| P-7 | 428 | 279 | 65.2% | 279 |
| P-8 | 60 | 52 | 86.7% | 52 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 65 | 18 | 4 | 120 | 4 |
| P-2 | 42 | 9 | 0 | 263 | 3 |
| P-3 | 35 | 24 | 10 | 0 | 9 |
| P-4 | 58 | 24 | 47 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 36 | 38 | 1 | 429 | 5 |
| P-7 | 42 | 42 | 31 | 0 | 7 |
| P-8 | 22 | 7 | 0 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **412** | **192** | **116** | **1094** | **71** |

Per-section pass counts are in `p82-isotopes.json`.
