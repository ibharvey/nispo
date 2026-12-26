# Blue Book suite score: classes-ions-bridged-rings

- Fork commit: `223c25e7460c292a859522e11ac845f12c525087`
- Suite commit: `86077fbda12ea8250ac6c1159c52cb40588dd7d7` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-25T04:29:39Z

**Exact preferred-name matches: 6160 of 6387 cases (96.4%).** Ignoring typography (primes, caret locants): 6160. No name returned: 19.

**OPSIN round trip: 5809 of 6368 returned names (91.2%) parse back to the input structure** (opsin.jar; 5828 parsed at all).

Of the 559 that do not come back: 553 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 2 are true breaks (OPSIN reads this fork's name but gets another structure); 4 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.98 ms, mean 22.91 ms, 95th percentile 54.04 ms, total 146.35 s; fast mode median 4.71 ms, mean 16.83 ms, total 107.48 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 528 | 95.7% | 528 |
| P-2 | 1094 | 1079 | 98.6% | 1079 |
| P-3 | 498 | 486 | 97.6% | 486 |
| P-4 | 571 | 528 | 92.5% | 528 |
| P-5 | 392 | 368 | 93.9% | 368 |
| P-6 | 2248 | 2175 | 96.8% | 2175 |
| P-7 | 662 | 645 | 97.4% | 645 |
| P-8 | 120 | 118 | 98.3% | 118 |
| P-9 | 242 | 225 | 93.0% | 225 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 170 | 16 | 4 | 2 | 19 |
| P-2 | 230 | 10 | 7 | 0 | 70 |
| P-3 | 58 | 11 | 0 | 0 | 9 |
| P-4 | 100 | 26 | 9 | 0 | 9 |
| P-5 | 100 | 18 | 3 | 0 | 7 |
| P-6 | 405 | 52 | 12 | 3 | 37 |
| P-7 | 103 | 12 | 0 | 0 | 7 |
| P-8 | 27 | 2 | 0 | 0 | 18 |
| P-9 | 66 | 20 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1267** | **167** | **35** | **156** | **260** |

Per-section pass counts are in `classes-ions-bridged-rings.json`.
