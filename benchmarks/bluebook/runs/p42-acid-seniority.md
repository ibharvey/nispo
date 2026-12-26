# Blue Book suite score: p42-acid-seniority

- Fork commit: `93be11eae26ea378ef1e788bb62a1463043e1a72`
- Suite commit: `0f716880c377b1beedb10316af24f453bd19b25e` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-24T01:07:05Z

**Exact preferred-name matches: 2491 of 2636 cases (94.5%).** Ignoring typography (primes, caret locants): 2491. No name returned: 6.

**OPSIN round trip: 2390 of 2630 returned names (90.9%) parse back to the input structure** (opsin.jar; 2397 parsed at all).

Of the 240 that do not come back: 240 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 0 are true breaks (OPSIN reads this fork's name but gets another structure); 0 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 5.03 ms, mean 13.48 ms, 95th percentile 37.27 ms, total 35.53 s; fast mode median 2.61 ms, mean 10.3 ms, total 27.16 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 275 | 96.5% | 275 |
| P-2 | 578 | 577 | 99.8% | 577 |
| P-3 | 304 | 279 | 91.8% | 279 |
| P-4 | 234 | 199 | 85.0% | 199 |
| P-5 | 228 | 209 | 91.7% | 209 |
| P-6 | 445 | 417 | 93.7% | 417 |
| P-7 | 428 | 403 | 94.2% | 403 |
| P-8 | 60 | 60 | 100.0% | 60 |
| P-9 | 74 | 72 | 97.3% | 72 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 76 | 10 | 1 | 120 | 4 |
| P-2 | 47 | 4 | 0 | 263 | 3 |
| P-3 | 49 | 15 | 5 | 0 | 9 |
| P-4 | 91 | 18 | 20 | 6 | 9 |
| P-5 | 103 | 3 | 15 | 4 | 3 |
| P-6 | 49 | 25 | 1 | 429 | 5 |
| P-7 | 98 | 13 | 4 | 0 | 7 |
| P-8 | 29 | 0 | 0 | 0 | 18 |
| P-9 | 40 | 4 | 0 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **582** | **92** | **46** | **1094** | **71** |

Per-section pass counts are in `p42-acid-seniority.json`.
