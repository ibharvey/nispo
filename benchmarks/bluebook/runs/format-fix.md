# Blue Book suite score: format-fix

- Fork commit: `b1e6ad3a9c1791ef2cb5d159343b8e22d29f82d5`
- Suite commit: `c7770e006c29533a3b09679f98456ef85b72807c` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.1, Python 3.13.18; run 2026-12-13T17:48:05Z

**Exact preferred-name matches: 1842 of 2635 cases (69.9%).** Ignoring typography (primes, caret locants): 1845. No name returned: 123.

**OPSIN round trip: 2290 of 2512 returned names (91.2%) parse back to the input structure** (opsin-cli-2.9.0-jar-with-dependencies.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 6.23 ms, mean 15.17 ms, 95th percentile 51.15 ms, total 39.98 s; fast mode median 3.32 ms, mean 12.8 ms, total 33.73 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 250 | 87.7% | 252 |
| P-2 | 578 | 436 | 75.4% | 436 |
| P-3 | 304 | 223 | 73.4% | 223 |
| P-4 | 234 | 105 | 44.9% | 106 |
| P-5 | 227 | 194 | 85.5% | 194 |
| P-6 | 445 | 367 | 82.5% | 367 |
| P-7 | 428 | 169 | 39.5% | 169 |
| P-8 | 60 | 40 | 66.7% | 40 |
| P-9 | 74 | 58 | 78.4% | 58 |

## By Blue Book section

A section counts once, by the cases that cite it (or a finer reference inside it).

| Chapter | all pass | some pass | none pass | no cases yet | exempt |
|---|---:|---:|---:|---:|---:|
| P-1 | 60 | 22 | 5 | 120 | 4 |
| P-2 | 20 | 26 | 5 | 263 | 3 |
| P-3 | 29 | 28 | 12 | 0 | 9 |
| P-4 | 27 | 28 | 74 | 6 | 9 |
| P-5 | 88 | 12 | 21 | 4 | 3 |
| P-6 | 28 | 44 | 3 | 429 | 5 |
| P-7 | 23 | 42 | 50 | 0 | 7 |
| P-8 | 16 | 9 | 4 | 0 | 18 |
| P-9 | 22 | 19 | 3 | 64 | 13 |
| P-10 | 0 | 0 | 0 | 208 | 0 |
| **All** | **313** | **230** | **177** | **1094** | **71** |

Per-section pass counts are in `format-fix.json`.

## Note on the suite commit

This run uses suite commit c7770e0, which changed only how 48 expected names write primes (an ASCII apostrophe became ′, as the Blue Book prints them). Earlier rows in the history used 541c4b1, so for a like-for-like comparison the previous fork code (5dbbbc8, same namer as roundtrip-fix) was rescored on c7770e0 on the same machine: `roundtrip-fix-suite-c7770e0`. On the old suite that code had 1740 exact; on the new suite it has 1710, because the 30 names it wrote with apostrophes no longer match.

## Timing

These timings come from a different machine than the earlier rows, so only runs on this machine compare (4 jobs each):

| Run | Full median ms | Fast median ms |
|---|---:|---:|
| before (5dbbbc8), run 1 | 6.64 | 3.25 |
| before (5dbbbc8), run 2 | 7.06 | 3.51 |
| after, run 1 | 7.01 | 3.88 |
| after, run 2 | 6.65 | 3.43 |
| after, run 3 (this file) | 6.23 | 3.32 |

The run-to-run spread is as large as any difference, and the new output step costs about 2 microseconds per name, so the change does not slow naming.

## Change from roundtrip-fix-suite-c7770e0

| | roundtrip-fix-suite-c7770e0 | format-fix | change |
|---|---:|---:|---:|
| Exact | 1710 | 1842 | +132 |
| Typography-tolerant | 1799 | 1845 | +46 |
| No name returned | 123 | 123 | +0 |
| OPSIN round trip (same structure) | 2289 of 2512 | 2290 of 2512 | +1 |
| Full mode median ms per molecule | 6.64 | 6.23 | -6.2% |
| Full mode mean ms per molecule | 16.53 | 15.17 | -8.2% |
| Fast mode median ms per molecule | 3.25 | 3.32 | +2.2% |
| Fast mode mean ms per molecule | 13.26 | 12.8 | -3.5% |

### By chapter (exact)

| Chapter | roundtrip-fix-suite-c7770e0 | format-fix | change |
|---|---:|---:|---:|
| P-1 | 212 | 250 | +38 |
| P-2 | 427 | 436 | +9 |
| P-3 | 198 | 223 | +25 |
| P-4 | 97 | 105 | +8 |
| P-5 | 180 | 194 | +14 |
| P-6 | 337 | 367 | +30 |
| P-7 | 161 | 169 | +8 |
| P-8 | 40 | 40 | +0 |
| P-9 | 58 | 58 | +0 |

### By Blue Book section

| Status | roundtrip-fix-suite-c7770e0 | format-fix | change |
|---|---:|---:|---:|
| all pass | 273 | 313 | +40 |
| some pass | 237 | 230 | -7 |
| none pass | 210 | 177 | -33 |
| no cases yet | 1094 | 1094 | +0 |
| exempt | 71 | 71 | +0 |

Sections whose pass count changed:

| Section | roundtrip-fix-suite-c7770e0 | format-fix |
|---|---|---|
| P-12.1 | 6/7 (some pass) | 7/7 (all pass) |
| P-13.5.1 | 0/1 (none pass) | 1/1 (all pass) |
| P-13.6.1 | 0/2 (none pass) | 2/2 (all pass) |
| P-14.1.1 | 0/2 (none pass) | 1/2 (some pass) |
| P-14.1.3 | 3/10 (some pass) | 9/10 (some pass) |
| P-14.3.3 | 0/1 (none pass) | 1/1 (all pass) |
| P-14.3.4.5 | 1/2 (some pass) | 2/2 (all pass) |
| P-15.3.1.1 | 0/5 (none pass) | 3/5 (some pass) |
| P-15.3.2.1 | 0/5 (none pass) | 4/5 (some pass) |
| P-15.3.2.4.1 | 1/4 (some pass) | 3/4 (some pass) |
| P-15.3.3.1 | 0/2 (none pass) | 1/2 (some pass) |
| P-15.3.3.2.1 | 0/1 (none pass) | 1/1 (all pass) |
| P-16.2.3 | 1/2 (some pass) | 2/2 (all pass) |
| P-16.2.5 | 8/10 (some pass) | 9/10 (some pass) |
| P-16.3.3 | 12/16 (some pass) | 15/16 (some pass) |
| P-16.3.4 | 3/10 (some pass) | 4/10 (some pass) |
| P-16.3.5 | 5/6 (some pass) | 6/6 (all pass) |
| P-16.3.6 | 3/10 (some pass) | 5/10 (some pass) |
| P-16.5.2.4 | 0/1 (none pass) | 1/1 (all pass) |
| P-16.9.4 | 0/4 (none pass) | 3/4 (some pass) |
| P-16.9.5 | 0/1 (none pass) | 1/1 (all pass) |
| P-22.2.1 | 50/53 (some pass) | 53/53 (all pass) |
| P-22.2.2.1.4 | 23/35 (some pass) | 25/35 (some pass) |
| P-22.2.3.1 | 16/20 (some pass) | 17/20 (some pass) |
| P-22.2.7.1 | 0/18 (none pass) | 9/18 (some pass) |
| P-23.2.2 | 1/3 (some pass) | 2/3 (some pass) |
| P-28.2.1 | 0/4 (none pass) | 4/4 (all pass) |
| P-29.3.1 | 0/2 (none pass) | 1/2 (some pass) |
| P-31.2.3.3.5.1 | 1/4 (some pass) | 3/4 (some pass) |
| P-32.1.2 | 2/3 (some pass) | 3/3 (all pass) |
| P-34.1.1.1 | 9/10 (some pass) | 10/10 (all pass) |
| P-34.2.1.3 | 4/10 (some pass) | 5/10 (some pass) |
| P-34.2.4 | 0/3 (none pass) | 3/3 (all pass) |
| P-35.2.1 | 15/22 (some pass) | 17/22 (some pass) |
| P-35.2.2 | 4/15 (some pass) | 9/15 (some pass) |
| P-35.2.3 | 0/7 (none pass) | 6/7 (some pass) |
| P-35.3.1 | 1/4 (some pass) | 4/4 (all pass) |
| P-35.3.2 | 2/8 (some pass) | 3/8 (some pass) |
| P-44.1.1 | 5/8 (some pass) | 6/8 (some pass) |
| P-44.1.2.1 | 1/12 (some pass) | 2/12 (some pass) |
| P-44.2.1 | 21/26 (some pass) | 22/26 (some pass) |
| P-44.2.1.3 | 2/3 (some pass) | 3/3 (all pass) |
| P-44.2.2.2 | 2/8 (some pass) | 3/8 (some pass) |
| P-45.1.1 | 0/2 (none pass) | 1/2 (some pass) |
| P-45.1.2 | 0/1 (none pass) | 1/1 (all pass) |
| P-51.1.5 | 0/2 (none pass) | 1/2 (some pass) |
| P-51.3.1 | 0/6 (none pass) | 5/6 (some pass) |
| P-51.3.2.1 | 0/1 (none pass) | 1/1 (all pass) |
| P-51.5 | 1/2 (some pass) | 2/2 (all pass) |
| P-52.1.4 | 0/1 (none pass) | 1/1 (all pass) |
| P-52.2.7.1 | 0/3 (none pass) | 3/3 (all pass) |
| P-52.2.8 | 5/7 (some pass) | 6/7 (some pass) |
| P-56.4 | 2/3 (some pass) | 3/3 (all pass) |
| P-57.1.1.2 | 0/1 (none pass) | 1/1 (all pass) |
| P-57.1.3 | 1/2 (some pass) | 2/2 (all pass) |
| P-59.1.3 | 0/1 (none pass) | 1/1 (all pass) |
| P-61.2.3 | 15/18 (some pass) | 17/18 (some pass) |
| P-61.3.3 | 0/3 (none pass) | 2/3 (some pass) |
| P-61.5.2 | 2/3 (some pass) | 3/3 (all pass) |
| P-61.6 | 1/6 (some pass) | 2/6 (some pass) |
| P-62.2.4.1.1 | 0/1 (none pass) | 1/1 (all pass) |
| P-62.2.5.1 | 0/2 (none pass) | 2/2 (all pass) |
| P-62.3.1.2 | 4/6 (some pass) | 6/6 (all pass) |
| P-63.1.2 | 16/21 (some pass) | 20/21 (some pass) |
| P-63.1.4 | 5/6 (some pass) | 6/6 (all pass) |
| P-63.2.1 | 1/3 (some pass) | 2/3 (some pass) |
| P-63.2.2.1.1 | 5/9 (some pass) | 6/9 (some pass) |
| P-63.2.2.1.3 | 0/3 (none pass) | 3/3 (all pass) |
| P-63.2.3 | 6/7 (some pass) | 7/7 (all pass) |
| P-63.2.4.2 | 5/7 (some pass) | 7/7 (all pass) |
| P-63.2.5 | 7/14 (some pass) | 8/14 (some pass) |
| P-63.3.1 | 3/10 (some pass) | 6/10 (some pass) |
| P-63.4.2.1 | 9/10 (some pass) | 10/10 (all pass) |
| P-63.4.2.2 | 1/3 (some pass) | 2/3 (some pass) |
| P-63.7 | 16/22 (some pass) | 18/22 (some pass) |
| P-68.5.1 | 0/3 (none pass) | 2/3 (some pass) |
| P-71.2.1.2 | 10/14 (some pass) | 11/14 (some pass) |
| P-72.2.2.2.3 | 7/8 (some pass) | 8/8 (all pass) |
| P-73.1.2.2 | 1/2 (some pass) | 2/2 (all pass) |
| P-74.2.1.4 | 0/3 (none pass) | 1/3 (some pass) |
| P-74.2.1.5 | 0/2 (none pass) | 2/2 (all pass) |
| P-74.2.2.1.8 | 1/2 (some pass) | 2/2 (all pass) |
| P-74.2.2.3.2 | 0/1 (none pass) | 1/1 (all pass) |

