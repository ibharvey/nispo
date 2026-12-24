# Blue Book suite score: functional-heteroatom-rings

- Fork commit: `38ed3f6b5db62734e5a1f6ef59466416a65f9edc`
- Suite commit: `e0ab696138cb27225f4427f146a9b4d1d3b79ed9` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-24T17:48:13Z

**Exact preferred-name matches: 6023 of 6387 cases (94.3%).** Ignoring typography (primes, caret locants): 6023. No name returned: 40.

**OPSIN round trip: 5810 of 6347 returned names (91.5%) parse back to the input structure** (opsin.jar; 5823 parsed at all).

Of the 537 that do not come back: 529 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 2 are true breaks (OPSIN reads this fork's name but gets another structure); 6 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.92 ms, mean 23.07 ms, 95th percentile 54.28 ms, total 147.37 s; fast mode median 4.88 ms, mean 16.75 ms, total 106.97 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 525 | 95.1% | 525 |
| P-2 | 1094 | 1055 | 96.4% | 1055 |
| P-3 | 498 | 484 | 97.2% | 484 |
| P-4 | 571 | 518 | 90.7% | 518 |
| P-5 | 392 | 364 | 92.9% | 364 |
| P-6 | 2248 | 2103 | 93.5% | 2103 |
| P-7 | 662 | 630 | 95.2% | 630 |
| P-8 | 120 | 116 | 96.7% | 116 |
| P-9 | 242 | 220 | 90.9% | 220 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 165 | 21 | 4 | 2 | 19 |
| P-2 | 209 | 17 | 21 | 0 | 70 |
| P-3 | 57 | 12 | 0 | 0 | 9 |
| P-4 | 95 | 31 | 9 | 0 | 9 |
| P-5 | 97 | 20 | 4 | 0 | 7 |
| P-6 | 357 | 91 | 21 | 3 | 37 |
| P-7 | 93 | 21 | 1 | 0 | 7 |
| P-8 | 26 | 3 | 0 | 0 | 18 |
| P-9 | 63 | 23 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1170** | **239** | **60** | **156** | **260** |

Per-section pass counts are in `functional-heteroatom-rings.json`.
