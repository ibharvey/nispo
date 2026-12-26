# Blue Book suite score: p73-cations

- Fork commit: `650aebf89f18f49f3e468d1bd94aa346b7b0ca02`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-15T00:25:42Z

**Exact preferred-name matches: 2181 of 2635 cases (82.8%).** Ignoring typography (primes, caret locants): 2181. No name returned: 70.

**OPSIN round trip: 2355 of 2565 returned names (91.8%) parse back to the input structure** (opsin.jar; 2372 parsed at all).

Of the 210 that do not come back: 196 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 10 are true breaks (OPSIN reads this fork's name but gets another structure); 4 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.43 ms, mean 15.26 ms, 95th percentile 45.72 ms, total 40.21 s; fast mode median 3.18 ms, mean 12.69 ms, total 33.43 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 254 | 89.1% | 254 |
| P-2 | 578 | 572 | 99.0% | 572 |
| P-3 | 304 | 248 | 81.6% | 248 |
| P-4 | 234 | 143 | 61.1% | 143 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 390 | 87.6% | 390 |
| P-7 | 428 | 279 | 65.2% | 279 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 65 | 18 | 4 | 120 | 4 |
| P-2 | 42 | 9 | 0 | 263 | 3 |
| P-3 | 35 | 24 | 10 | 0 | 9 |
| P-4 | 57 | 24 | 48 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 36 | 38 | 1 | 429 | 5 |
| P-7 | 42 | 42 | 31 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **405** | **194** | **121** | **1094** | **71** |

Per-section pass counts are in `p73-cations.json`.
