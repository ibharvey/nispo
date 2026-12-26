# Blue Book suite score: roundtrip-fix-suite-c7770e0

- Fork commit: `5dbbbc85c139222307edd0c9094859331ed3a8dc`
- Suite commit: `c7770e006c29533a3b09679f98456ef85b72807c` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.1, Python 3.13.18; run 2026-12-13T17:44:53Z

**Exact preferred-name matches: 1710 of 2635 cases (64.9%).** Ignoring typography (primes, caret locants): 1799. No name returned: 123.

**OPSIN round trip: 2289 of 2512 returned names (91.1%) parse back to the input structure** (opsin-cli-2.9.0-jar-with-dependencies.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 6.64 ms, mean 16.53 ms, 95th percentile 57.73 ms, total 43.56 s; fast mode median 3.25 ms, mean 13.26 ms, total 34.94 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 212 | 74.4% | 245 |
| P-2 | 578 | 427 | 73.9% | 427 |
| P-3 | 304 | 198 | 65.1% | 216 |
| P-4 | 234 | 97 | 41.5% | 104 |
| P-5 | 227 | 180 | 79.3% | 192 |
| P-6 | 445 | 337 | 75.7% | 355 |
| P-7 | 428 | 161 | 37.6% | 162 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 50 | 21 | 16 | 120 | 4 |
| P-2 | 18 | 25 | 8 | 263 | 3 |
| P-3 | 25 | 30 | 14 | 0 | 9 |
| P-4 | 25 | 28 | 76 | 6 | 9 |
| P-5 | 80 | 13 | 28 | 4 | 3 |
| P-6 | 19 | 48 | 8 | 429 | 5 |
| P-7 | 18 | 44 | 53 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **273** | **237** | **210** | **1094** | **71** |

Per-section pass counts are in `roundtrip-fix-suite-c7770e0.json`.
