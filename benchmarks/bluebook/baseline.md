# Blue Book suite score: baseline

- Fork commit: `0b0a881ff46e52e6cfd639d4268a3b453292e5b5`
- Suite commit: `541c4b1c69c930115c21f4225c4b52a85b772fc1` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-13T15:51:50Z

**Exact preferred-name matches: 1736 of 2635 cases (65.9%).** Ignoring typography (primes, caret locants): 1794. No name returned: 123.

The OPSIN round trip and speed lines were measured later on the same code and suite commit (see `backfilled` in the JSON).

**OPSIN round trip: 2289 of 2512 returned names (91.1%) parse back to the input structure** (opsin-cli-2.9.0-jar-with-dependencies.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 5.42 ms, mean 13.48 ms, 95th percentile 45.08 ms, total 35.52 s; fast mode median 2.78 ms, mean 10.85 ms, total 28.6 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 243 | 85.3% | 245 |
| P-2 | 578 | 427 | 73.9% | 427 |
| P-3 | 304 | 197 | 64.8% | 215 |
| P-4 | 234 | 95 | 40.6% | 102 |
| P-5 | 227 | 180 | 79.3% | 192 |
| P-6 | 445 | 335 | 75.3% | 353 |
| P-7 | 428 | 161 | 37.6% | 162 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 58 | 22 | 7 | 120 | 4 |
| P-2 | 18 | 27 | 6 | 263 | 3 |
| P-3 | 25 | 30 | 14 | 0 | 9 |
| P-4 | 24 | 29 | 76 | 6 | 9 |
| P-5 | 80 | 13 | 28 | 4 | 3 |
| P-6 | 19 | 48 | 8 | 429 | 5 |
| P-7 | 18 | 44 | 53 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **280** | **241** | **199** | **1094** | **71** |

Per-section pass counts are in `baseline.json`.
