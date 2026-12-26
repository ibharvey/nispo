# Blue Book suite score: suite-6387-before

- Fork commit: `2b390d6820741067d66742ba86f1bf74bb8ce404`
- Suite commit: `e0ab696138cb27225f4427f146a9b4d1d3b79ed9` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-24T17:47:02Z

**Exact preferred-name matches: 5176 of 6387 cases (81.0%).** Ignoring typography (primes, caret locants): 5176. No name returned: 93.

**OPSIN round trip: 5882 of 6294 returned names (93.5%) parse back to the input structure** (opsin.jar; 5911 parsed at all).

Of the 412 that do not come back: 381 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 14 are true breaks (OPSIN reads this fork's name but gets another structure); 17 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 8.12 ms, mean 30.9 ms, 95th percentile 71.42 ms, total 197.35 s; fast mode median 4.62 ms, mean 16.91 ms, total 108.03 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 552 | 491 | 88.9% | 491 |
| P-2 | 1094 | 939 | 85.8% | 939 |
| P-3 | 498 | 443 | 89.0% | 443 |
| P-4 | 571 | 437 | 76.5% | 437 |
| P-5 | 392 | 334 | 85.2% | 334 |
| P-6 | 2248 | 1669 | 74.2% | 1669 |
| P-7 | 662 | 585 | 88.4% | 585 |
| P-8 | 120 | 116 | 96.7% | 116 |
| P-9 | 242 | 154 | 63.6% | 154 |
| P-10 | 8 | 8 | 100.0% | 8 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 125 | 53 | 12 | 2 | 19 |
| P-2 | 129 | 45 | 73 | 0 | 70 |
| P-3 | 39 | 25 | 5 | 0 | 9 |
| P-4 | 62 | 59 | 14 | 0 | 9 |
| P-5 | 85 | 25 | 11 | 0 | 7 |
| P-6 | 207 | 179 | 83 | 3 | 37 |
| P-7 | 83 | 29 | 3 | 0 | 7 |
| P-8 | 26 | 3 | 0 | 0 | 18 |
| P-9 | 33 | 24 | 29 | 0 | 35 |
| P-10 | 8 | 0 | 0 | 151 | 49 |
| **All** | **797** | **442** | **230** | **156** | **260** |

Per-section pass counts are in `suite-6387-before.json`.
