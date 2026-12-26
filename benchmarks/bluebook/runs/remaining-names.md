# Blue Book suite score: remaining-names

- Fork commit: `05813c566435df010827c858d3dde4fbeebed7f1`
- Suite commit: `f9aac996888e89d6c070da7985389908355f0f1f` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-25T20:32:07Z

**Exact preferred-name matches: 6280 of 6386 cases (98.3%).** Ignoring typography (primes, caret locants): 6280. No name returned: 10.

**OPSIN round trip: 5818 of 6376 returned names (91.2%) parse back to the input structure** (opsin.jar; 5834 parsed at all).

Of the 558 that do not come back: 556 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 0 are true breaks (OPSIN reads this fork's name but gets another structure); 2 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 5.37 ms, mean 16.28 ms, 95th percentile 42.18 ms, total 103.98 s; fast mode median 3.31 ms, mean 12.54 ms, total 80.06 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 545 | 98.7% | 545 |
| P-2 | 1094 | 1083 | 99.0% | 1083 |
| P-3 | 498 | 490 | 98.4% | 490 |
| P-4 | 571 | 557 | 97.5% | 557 |
| P-5 | 392 | 382 | 97.4% | 382 |
| P-6 | 2247 | 2210 | 98.4% | 2210 |
| P-7 | 662 | 649 | 98.0% | 649 |
| P-8 | 120 | 120 | 100.0% | 120 |
| P-9 | 242 | 236 | 97.5% | 236 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 184 | 6 | 0 | 2 | 19 |
| P-2 | 234 | 6 | 7 | 0 | 70 |
| P-3 | 61 | 8 | 0 | 0 | 9 |
| P-4 | 123 | 8 | 4 | 0 | 9 |
| P-5 | 112 | 9 | 0 | 0 | 7 |
| P-6 | 436 | 27 | 6 | 3 | 37 |
| P-7 | 106 | 9 | 0 | 0 | 7 |
| P-8 | 29 | 0 | 0 | 0 | 18 |
| P-9 | 81 | 5 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1374** | **78** | **17** | **156** | **260** |

Per-section pass counts are in `remaining-names.json`.
