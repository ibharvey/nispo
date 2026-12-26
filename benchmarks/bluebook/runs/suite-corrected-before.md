# Blue Book suite score: suite-corrected-before

- Fork commit: `42bf5b5f68be3f713f6ae38cb8a35337f371a6a5`
- Suite commit: `86077fbda12ea8250ac6c1159c52cb40588dd7d7` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-25T04:28:26Z

**Exact preferred-name matches: 6042 of 6387 cases (94.6%).** Ignoring typography (primes, caret locants): 6042. No name returned: 36.

**OPSIN round trip: 5810 of 6351 returned names (91.5%) parse back to the input structure** (opsin.jar; 5827 parsed at all).

Of the 541 that do not come back: 533 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 2 are true breaks (OPSIN reads this fork's name but gets another structure); 6 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.86 ms, mean 23.28 ms, 95th percentile 57.22 ms, total 148.69 s; fast mode median 4.49 ms, mean 16.14 ms, total 103.09 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 526 | 95.3% | 526 |
| P-2 | 1094 | 1057 | 96.6% | 1057 |
| P-3 | 498 | 485 | 97.4% | 485 |
| P-4 | 571 | 520 | 91.1% | 520 |
| P-5 | 392 | 366 | 93.4% | 366 |
| P-6 | 2248 | 2107 | 93.7% | 2107 |
| P-7 | 662 | 636 | 96.1% | 636 |
| P-8 | 120 | 116 | 96.7% | 116 |
| P-9 | 242 | 221 | 91.3% | 221 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 167 | 19 | 4 | 2 | 19 |
| P-2 | 210 | 18 | 19 | 0 | 70 |
| P-3 | 57 | 12 | 0 | 0 | 9 |
| P-4 | 96 | 30 | 9 | 0 | 9 |
| P-5 | 98 | 19 | 4 | 0 | 7 |
| P-6 | 358 | 90 | 21 | 3 | 37 |
| P-7 | 97 | 18 | 0 | 0 | 7 |
| P-8 | 26 | 3 | 0 | 0 | 18 |
| P-9 | 63 | 23 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1180** | **232** | **57** | **156** | **260** |

Per-section pass counts are in `suite-corrected-before.json`.
