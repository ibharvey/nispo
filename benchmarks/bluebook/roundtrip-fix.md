# Blue Book suite score: roundtrip-fix

- Fork commit: `fae5ca68011288ce7e7660b84136330e09b9b92b`
- Suite commit: `541c4b1c69c930115c21f4225c4b52a85b772fc1` (private: https://github.com/ibharvey/nispo-test-suite)
- NISPO 0.2.2, full mode, 10 s timeout with fast fallback; RDKit 2026.09.3, Python 3.13.18; run 2026-12-13T16:42:55Z

**Exact preferred-name matches: 1740 of 2635 cases (66.0%).** Ignoring typography (primes, caret locants): 1798. No name returned: 123.

**OPSIN round trip: 2289 of 2512 returned names (91.1%) parse back to the input structure** (opsin-cli-2.9.0-jar-with-dependencies.jar; 2336 parsed at all).

**Speed (per molecule):** full mode median 5.38 ms, mean 13.65 ms, 95th percentile 45.58 ms, total 35.98 s; fast mode median 2.73 ms, mean 10.87 ms, total 28.65 s (4 jobs on 4 CPUs).

## By chapter (cases)

| Chapter | Cases | Exact | % | Typography-tolerant |
|---|---:|---:|---:|---:|
| P-1 | 285 | 243 | 85.3% | 245 |
| P-2 | 578 | 427 | 73.9% | 427 |
| P-3 | 304 | 198 | 65.1% | 216 |
| P-4 | 234 | 96 | 41.0% | 103 |
| P-5 | 227 | 180 | 79.3% | 192 |
| P-6 | 445 | 337 | 75.7% | 355 |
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

Per-section pass counts are in `roundtrip-fix.json`.

## What changed

Commit `fae5ca6` follows the suffix fix (`e25e936`). OPSIN checks on `e25e936` found 3 names in the fork's own tests that no longer parsed back to the input structure; all 3 passed at baseline. This commit fixes them:

- the suffix gate stands aside for isotope-labelled molecules and for molecules with a ring pseudoketone or heterone (P-64.1.2), which its class patterns do not model;
- the ring writer no longer builds suffix names on a cationic parent written without its charge locant.

The suite score is unchanged from `e25e936`. Case by case against the baseline, 4 cases gained and none lost.

## Fork tests (with OPSIN 2.9.0)

| Set | e25e936 | fae5ca6 |
|---|---:|---:|
| tests/core + tests/integration, full mode | 1958 of 1961 | 1961 of 1961 |
| tests/core + tests/integration, fast mode | 1629 of 1630 | 1630 of 1630 |
| Release priority set | 107 of 107 | 107 of 107 |

## Change from baseline

| | baseline | roundtrip-fix | change |
|---|---:|---:|---:|
| Exact | 1736 | 1740 | +4 |
| Typography-tolerant | 1794 | 1798 | +4 |
| No name returned | 123 | 123 | +0 |
| OPSIN round trip (same structure) | 2289 of 2512 | 2289 of 2512 | +0 |
| Full mode median ms per molecule | 5.42 | 5.38 | -0.7% |
| Full mode mean ms per molecule | 13.48 | 13.65 | +1.3% |
| Fast mode median ms per molecule | 2.78 | 2.73 | -1.8% |
| Fast mode mean ms per molecule | 10.85 | 10.87 | +0.2% |

### By chapter (exact)

| Chapter | baseline | roundtrip-fix | change |
|---|---:|---:|---:|
| P-1 | 243 | 243 | +0 |
| P-2 | 427 | 427 | +0 |
| P-3 | 197 | 198 | +1 |
| P-4 | 95 | 96 | +1 |
| P-5 | 180 | 180 | +0 |
| P-6 | 335 | 337 | +2 |
| P-7 | 161 | 161 | +0 |
| P-8 | 40 | 40 | +0 |
| P-9 | 58 | 58 | +0 |

### By Blue Book section

| Status | baseline | roundtrip-fix | change |
|---|---:|---:|---:|
| all pass | 280 | 280 | +0 |
| some pass | 241 | 241 | +0 |
| none pass | 199 | 199 | +0 |
| no cases yet | 1094 | 1094 | +0 |
| exempt | 71 | 71 | +0 |

Sections whose pass count changed:

| Section | baseline | roundtrip-fix |
|---|---|---|
| P-35.2.2 | 3/15 (some pass) | 4/15 (some pass) |
| P-41 | 23/27 (some pass) | 24/27 (some pass) |
| P-61.4 | 4/7 (some pass) | 6/7 (some pass) |


## Change from suffix-fix

| | suffix-fix | roundtrip-fix | change |
|---|---:|---:|---:|
| Exact | 1740 | 1740 | +0 |
| Typography-tolerant | 1798 | 1798 | +0 |
| No name returned | 123 | 123 | +0 |
| OPSIN round trip (same structure) | 2289 of 2512 | 2289 of 2512 | +0 |
| Full mode median ms per molecule | 5.3 | 5.38 | +1.5% |
| Full mode mean ms per molecule | 13.51 | 13.65 | +1.0% |
| Fast mode median ms per molecule | 2.76 | 2.73 | -1.1% |
| Fast mode mean ms per molecule | 11.63 | 10.87 | -6.5% |

### By chapter (exact)

| Chapter | suffix-fix | roundtrip-fix | change |
|---|---:|---:|---:|
| P-1 | 243 | 243 | +0 |
| P-2 | 427 | 427 | +0 |
| P-3 | 198 | 198 | +0 |
| P-4 | 96 | 96 | +0 |
| P-5 | 180 | 180 | +0 |
| P-6 | 337 | 337 | +0 |
| P-7 | 161 | 161 | +0 |
| P-8 | 40 | 40 | +0 |
| P-9 | 58 | 58 | +0 |

### By Blue Book section

| Status | suffix-fix | roundtrip-fix | change |
|---|---:|---:|---:|
| all pass | 280 | 280 | +0 |
| some pass | 241 | 241 | +0 |
| none pass | 199 | 199 | +0 |
| no cases yet | 1094 | 1094 | +0 |
| exempt | 71 | 71 | +0 |

Sections whose pass count changed:

None.

