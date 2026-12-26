# Blue Book suite score: original-rescored

- Fork commit: `0b0a881ff46e52e6cfd639d4268a3b453292e5b5`
- Suite commit: `a55da6d29d25ef710d75ef2b5cae4fad195c2aa6` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-26T14:30:37Z

**Exact preferred-name matches: 3677 of 6386 cases (57.6%).** Ignoring typography (primes, caret locants): 3978. No name returned: 290.

**OPSIN round trip: 5744 of 6096 returned names (94.2%) parse back to the input structure** (opsin.jar; 5827 parsed at all).

Of the 352 that do not come back: 228 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 69 are true breaks (OPSIN reads this fork's name but gets another structure); 55 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 15.39 ms, mean 45.26 ms, 95th percentile 121.05 ms, total 289.05 s; fast mode median 6.77 ms, mean 23.2 ms, total 148.16 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 553 | 381 | 68.9% | 437 |
| P-2 | 1094 | 638 | 58.3% | 704 |
| P-3 | 498 | 306 | 61.4% | 341 |
| P-4 | 572 | 244 | 42.7% | 265 |
| P-5 | 392 | 277 | 70.7% | 304 |
| P-6 | 2246 | 1377 | 61.3% | 1469 |
| P-7 | 661 | 232 | 35.1% | 235 |
| P-8 | 120 | 86 | 71.7% | 86 |
| P-9 | 242 | 128 | 52.9% | 129 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 87 | 65 | 38 | 2 | 19 |
| P-2 | 54 | 62 | 131 | 0 | 70 |
| P-3 | 20 | 37 | 12 | 0 | 9 |
| P-4 | 13 | 64 | 58 | 0 | 9 |
| P-5 | 62 | 40 | 19 | 0 | 7 |
| P-6 | 132 | 215 | 122 | 3 | 37 |
| P-7 | 17 | 46 | 52 | 0 | 7 |
| P-8 | 15 | 13 | 1 | 0 | 18 |
| P-9 | 21 | 32 | 33 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **429** | **574** | **466** | **156** | **260** |

Per-section pass counts are in `original-rescored.json`.
