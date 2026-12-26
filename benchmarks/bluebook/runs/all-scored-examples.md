# Blue Book suite score: all-scored-examples

- Fork commit: `72ffe663a7df0e9661733440bfc3c8e348363817`
- Suite commit: `a55da6d29d25ef710d75ef2b5cae4fad195c2aa6` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-26T14:32:09Z

**Exact preferred-name matches: 6386 of 6386 cases (100.0%).** Ignoring typography (primes, caret locants): 6386. No name returned: 0.

**OPSIN round trip: 5802 of 6386 returned names (90.9%) parse back to the input structure** (opsin.jar; 5823 parsed at all).

Of the 584 that do not come back: 584 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 0 are true breaks (OPSIN reads this fork's name but gets another structure); 0 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 10.35 ms, mean 27.51 ms, 95th percentile 77.83 ms, total 175.7 s; fast mode median 7.23 ms, mean 22.94 ms, total 146.49 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 553 | 553 | 100.0% | 553 |
| P-2 | 1094 | 1094 | 100.0% | 1094 |
| P-3 | 498 | 498 | 100.0% | 498 |
| P-4 | 572 | 572 | 100.0% | 572 |
| P-5 | 392 | 392 | 100.0% | 392 |
| P-6 | 2246 | 2246 | 100.0% | 2246 |
| P-7 | 661 | 661 | 100.0% | 661 |
| P-8 | 120 | 120 | 100.0% | 120 |
| P-9 | 242 | 242 | 100.0% | 242 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 190 | 0 | 0 | 2 | 19 |
| P-2 | 247 | 0 | 0 | 0 | 70 |
| P-3 | 69 | 0 | 0 | 0 | 9 |
| P-4 | 135 | 0 | 0 | 0 | 9 |
| P-5 | 121 | 0 | 0 | 0 | 7 |
| P-6 | 469 | 0 | 0 | 3 | 37 |
| P-7 | 115 | 0 | 0 | 0 | 7 |
| P-8 | 29 | 0 | 0 | 0 | 18 |
| P-9 | 86 | 0 | 0 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **1469** | **0** | **0** | **156** | **260** |

Per-section pass counts are in `all-scored-examples.json`.
