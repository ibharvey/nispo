# Blue Book suite score: suite-corrected-names

- Fork commit: `67d504620ab1eebd21a11c4c2e7a091044beced7`
- Suite commit: `f9aac996888e89d6c070da7985389908355f0f1f` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-25T05:46:17Z

**Exact preferred-name matches: 6196 of 6386 cases (97.0%).** Ignoring typography (primes, caret locants): 6196. No name returned: 19.

**OPSIN round trip: 5808 of 6367 returned names (91.2%) parse back to the input structure** (opsin.jar; 5827 parsed at all).

Of the 559 that do not come back: 553 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 2 are true breaks (OPSIN reads this fork's name but gets another structure); 4 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.16 ms, mean 20.05 ms, 95th percentile 46.92 ms, total 128.06 s; fast mode median 3.69 ms, mean 13.94 ms, total 89 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 530 | 96.0% | 530 |
| P-2 | 1094 | 1081 | 98.8% | 1081 |
| P-3 | 498 | 486 | 97.6% | 486 |
| P-4 | 571 | 538 | 94.2% | 538 |
| P-5 | 392 | 374 | 95.4% | 374 |
| P-6 | 2247 | 2185 | 97.2% | 2185 |
| P-7 | 662 | 647 | 97.7% | 647 |
| P-8 | 120 | 118 | 98.3% | 118 |
| P-9 | 242 | 229 | 94.6% | 229 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 170 | 16 | 4 | 2 | 19 |
| P-2 | 232 | 8 | 7 | 0 | 70 |
| P-3 | 58 | 11 | 0 | 0 | 9 |
| P-4 | 110 | 16 | 9 | 0 | 9 |
| P-5 | 104 | 17 | 0 | 0 | 7 |
| P-6 | 413 | 46 | 10 | 3 | 37 |
| P-7 | 105 | 10 | 0 | 0 | 7 |
| P-8 | 27 | 2 | 0 | 0 | 18 |
| P-9 | 72 | 14 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1299** | **140** | **30** | **156** | **260** |

Per-section pass counts are in `suite-corrected-names.json`.
