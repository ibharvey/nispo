# Blue Book suite score: p16-multiplicative

- Fork commit: `07cd22b85fe17715ec7c6d46b165ab9366f5b42b`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-15T01:17:55Z

**Exact preferred-name matches: 2220 of 2635 cases (84.3%).** Ignoring typography (primes, caret locants): 2220. No name returned: 70.

**OPSIN round trip: 2354 of 2565 returned names (91.8%) parse back to the input structure** (opsin.jar; 2371 parsed at all).

Of the 211 that do not come back: 199 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 10 are true breaks (OPSIN reads this fork's name but gets another structure); 2 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.46 ms, mean 15.92 ms, 95th percentile 47.93 ms, total 41.96 s; fast mode median 3.06 ms, mean 12.18 ms, total 32.1 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 271 | 95.1% | 271 |
| P-2 | 578 | 572 | 99.0% | 572 |
| P-3 | 304 | 250 | 82.2% | 250 |
| P-4 | 234 | 146 | 62.4% | 146 |
| P-5 | 227 | 200 | 88.1% | 200 |
| P-6 | 445 | 392 | 88.1% | 392 |
| P-7 | 428 | 279 | 65.2% | 279 |
| P-8 | 60 | 52 | 86.7% | 52 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 70 | 16 | 1 | 120 | 4 |
| P-2 | 43 | 8 | 0 | 263 | 3 |
| P-3 | 35 | 24 | 10 | 0 | 9 |
| P-4 | 59 | 23 | 47 | 6 | 9 |
| P-5 | 94 | 8 | 19 | 4 | 3 |
| P-6 | 37 | 37 | 1 | 429 | 5 |
| P-7 | 42 | 42 | 31 | 0 | 7 |
| P-8 | 22 | 7 | 0 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **424** | **184** | **112** | **1094** | **71** |

Per-section pass counts are in `p16-multiplicative.json`.
