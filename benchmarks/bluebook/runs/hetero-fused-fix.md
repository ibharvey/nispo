# Blue Book suite score: hetero-fused-fix

- Fork commit: `87a2b42e3dc9fa5d5c0d050ece08503f70823c16`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T12:05:10Z

**Exact preferred-name matches: 2011 of 2635 cases (76.3%).** Ignoring typography (primes, caret locants): 2011. No name returned: 115.

**OPSIN round trip: 2327 of 2520 returned names (92.3%) parse back to the input structure** (opsin.jar; 2348 parsed at all).

**Speed (per molecule):** full mode median 7.18 ms, mean 18.52 ms, 95th percentile 61.36 ms, total 48.79 s; fast mode median 3.67 ms, mean 16.02 ms, total 42.22 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 253 | 88.8% | 253 |
| P-2 | 578 | 570 | 98.6% | 570 |
| P-3 | 304 | 223 | 73.4% | 223 |
| P-4 | 234 | 123 | 52.6% | 123 |
| P-5 | 227 | 195 | 85.9% | 195 |
| P-6 | 445 | 378 | 84.9% | 378 |
| P-7 | 428 | 171 | 40.0% | 171 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 64 | 19 | 4 | 120 | 4 |
| P-2 | 41 | 10 | 0 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 40 | 26 | 63 | 6 | 9 |
| P-5 | 89 | 12 | 20 | 4 | 3 |
| P-6 | 32 | 41 | 2 | 429 | 5 |
| P-7 | 24 | 41 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **357** | **205** | **158** | **1094** | **71** |

Per-section pass counts are in `hetero-fused-fix.json`.
