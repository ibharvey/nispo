# Blue Book suite score: zwitterion-fix

- Fork commit: `1ac552287ddc402686277dd9e815d254306b67cc`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T23:01:32Z

**Exact preferred-name matches: 2151 of 2635 cases (81.6%).** Ignoring typography (primes, caret locants): 2151. No name returned: 70.

**OPSIN round trip: 2362 of 2565 returned names (92.1%) parse back to the input structure** (opsin.jar; 2378 parsed at all).

Of the 203 that do not come back: 189 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 10 are true breaks (OPSIN reads this fork's name but gets another structure); 4 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 5.74 ms, mean 14.02 ms, 95th percentile 42.09 ms, total 36.94 s; fast mode median 3.01 ms, mean 11.54 ms, total 30.42 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 254 | 89.1% | 254 |
| P-2 | 578 | 570 | 98.6% | 570 |
| P-3 | 304 | 247 | 81.2% | 247 |
| P-4 | 234 | 139 | 59.4% | 139 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 389 | 87.4% | 389 |
| P-7 | 428 | 257 | 60.0% | 257 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 65 | 18 | 4 | 120 | 4 |
| P-2 | 41 | 10 | 0 | 263 | 3 |
| P-3 | 33 | 25 | 11 | 0 | 9 |
| P-4 | 55 | 26 | 48 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 35 | 39 | 1 | 429 | 5 |
| P-7 | 38 | 42 | 35 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **395** | **199** | **126** | **1094** | **71** |

Per-section pass counts are in `zwitterion-fix.json`.
