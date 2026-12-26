# Blue Book suite score: opsin-unreadable-through

- Fork commit: `18d763f0cade646d173969956ff7a087541ac156`
- Suite commit: `26e36e3361c26cd971183418dd51323458d92887` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-14T23:53:02Z

**Exact preferred-name matches: 2160 of 2635 cases (82.0%).** Ignoring typography (primes, caret locants): 2160. No name returned: 70.

**OPSIN round trip: 2356 of 2565 returned names (91.9%) parse back to the input structure** (opsin.jar; 2373 parsed at all).

Of the 209 that do not come back: 195 are cases where OPSIN cannot get the structure back from the suite's own preferred IUPAC name either; 10 are true breaks (OPSIN reads this fork's name but gets another structure); 4 are names OPSIN cannot parse although it reads the preferred name.

**Speed (per molecule):** full mode median 6.5 ms, mean 15.54 ms, 95th percentile 48.67 ms, total 40.94 s; fast mode median 3.14 ms, mean 12.16 ms, total 32.04 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 254 | 89.1% | 254 |
| P-2 | 578 | 572 | 99.0% | 572 |
| P-3 | 304 | 247 | 81.2% | 247 |
| P-4 | 234 | 143 | 61.1% | 143 |
| P-5 | 227 | 197 | 86.8% | 197 |
| P-6 | 445 | 389 | 87.4% | 389 |
| P-7 | 428 | 260 | 60.7% | 260 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 65 | 18 | 4 | 120 | 4 |
| P-2 | 42 | 9 | 0 | 263 | 3 |
| P-3 | 33 | 25 | 11 | 0 | 9 |
| P-4 | 56 | 25 | 48 | 6 | 9 |
| P-5 | 90 | 11 | 20 | 4 | 3 |
| P-6 | 35 | 39 | 1 | 429 | 5 |
| P-7 | 40 | 42 | 33 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **399** | **197** | **124** | **1094** | **71** |

Per-section pass counts are in `opsin-unreadable-through.json`.
