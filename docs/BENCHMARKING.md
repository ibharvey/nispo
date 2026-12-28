# How full-mode names are benchmarked

**The 2013 IUPAC recommendations (the Blue Book) are the only authority for a
name. No database and no other program is a gold standard.** A name that differs
from ChEBI, PubChem, ChEMBL, a vendor page or another naming tool is not a fault
by that alone, and a name that agrees with them is not correct by that alone.

| Source | What it is used for | What it does not prove |
|---|---|---|
| Blue Book rules and its printed preferred names (PINs) | Deciding whether a name is right | – |
| Database names (ChEBI; a few from PubChem early on) | Supplying real structures, and a hint where to look | That either name is right |
| OPSIN | Reading a name back, to check that it describes the structure | That the name is the preferred one. OPSIN reads many non-preferred names, and cannot read some valid ones |

The compounds compared so far came from ChEBI. ChEMBL has not been used; the
same rule would apply to it.

The figures show why. Of 3,918 ChEBI compounds named in one run, nispo's name
equalled ChEBI's for 1,013 (26%). In the last random sample, checked by rule,
about 94% of nispo's names were acceptable, so agreement with the database
measures house style, not correctness. OPSIN read 36 of the same 3,918 ChEBI
names as another compound and 84 with other stereochemistry, and could not read
517. Databases often use older rules, general nomenclature or other software.

This is separate from `tools/nispo_benchmark.py`, which measures only whether
names survive an OPSIN round trip (see `tools/nispo_benchmark_README.md`).

## Procedure

1. **Fix the version.** Name every compound with one commit, and do not change
   the code until the sample is scored.
2. **Draw fresh compounds.** Take random ChEBI ids that have a structure and an
   IUPAC name. Leave out every id and every canonical SMILES used before: a
   compound that led to a fix can no longer measure anything.
3. **Stratify.** High risk is any of: more than 30 heavy atoms, phosphorus, a
   bridged ring, a ring system of four or more rings, or a charge other than in a
   nitro group. Recent samples hold 500 high-risk and 150 low-risk compounds,
   weighted back by the share of each group in the random draw.
4. **Check the structure.** Read nispo's name back with OPSIN and compare
   canonical SMILES. A different structure is the worst kind of fault.
5. **Sort.** Names equal to the database's, ignoring typography, are set aside.
   All others are judged, together with about 36 of the equal ones as unmarked
   controls, because both sources can be wrong together.
6. **Judge by rule.** For each name: is a Blue Book rule for preferred names
   broken? Work out the right name, read the rule, and record the verdict (right,
   minor fault, major fault, wrong structure, unsure), the cause, the correct
   name and the rule number. The database name is shown as a hint only.
7. **Judge every claimed fault again**, by a second reader who is told that the
   claim may be wrong in either direction. The second verdict stands.
8. **Merge faults into causes** and count causes as well as compounds. Compounds
   with no name count as failures.
9. **Fix rules, not compounds.** Check the claim against the book once more, then
   change the general rule; no name strings or ids in the code. Try own
   structures where the rule must act and where it must not.
10. **Check for harm** before pushing: core and integration tests, the Blue Book
    test suite, `tools/release_check.py`, and a comparison of names before and
    after on all compounds sampled so far. Read each changed name.

When the book is silent, or its rules and examples disagree, say so, leave the
name alone or record the ruling below, and do not let a database decide.

Failures are very unevenly spread, so scans of only high-risk compounds find new
causes faster. Their failure rates are not estimates for ChEBI as a whole.

## Results of the random samples

Faults and missing names, metal complexes included. Each sample was scored before
its faults were fixed. Judging rules were refined along the way, so small
differences between rows mean little.

| Sample | Compounds | Failures | Causes | Weighted failure rate |
|---:|---:|---:|---:|---:|
| 1 | 500 | 34 | 18 | 6.8% (not stratified) |
| 2 | 500 | 43 | 27 | 8.6% (not stratified) |
| 3 | 650 | 66 | 23 | 7.9% |
| 4 | 650 | 40 | 27 | 4.4% |
| 5 | 650 | 27 | 17 | 2.6% |
| 6 | 650 | 28 | 21 | 3.7% |

Sample 6 was scored before the phospholipid ruling below. With that ruling, 28
more of its names were not preferred, and the rate is about 6%.

After sample 6, 1,870 further high-risk compounds were scanned. With sample 6
they showed 48 distinct causes, 29 of them seen once. So more causes remain;
the number still to be found is only an estimate, and back-testing showed that
the model used (a gamma-Poisson fit to how often each cause was seen) guesses low.

## Rulings on points that keep coming up

Read the rule before reopening one of these.

- **Esters with acidic hydrogen left on phosphorus or sulfur are esters**
  (P-67.1.3.2), so a carboxylic ester is the parent of a neutral phospholipid
  (P-41, P-42; examples in P-107.3.5 and P-107.3.6). The table of classes does not
  state the order among esters; the order of their acids is applied. An anionic
  phosphate, or a free carboxylic acid, is still senior.
- N-oxides rank with zwitterions, above acids.
- Systematic names are accepted for steroids, sugars, nucleosides and other
  natural products. Peptides with a free α-acid end keep amino-acid style names
  (P-103).
- Chains of enough rings take linear phane names (P-52.2.5.1), except chains of
  only saturated carbon monocycles without a principal group.
- Two rings need at least five members each for a fusion name (P-52.2.4.1).
- Benzopyrans are fusion components (Table 2.8).
- A chalcone name is kept only with ring substituents ranked below ketones
  (P-64.2.1.1).
- `di(hexanoate)`, with parentheses (P-16.3.4).
- Unsettled: von Baeyer or phane names for porphyrin-type macrocycles. Not counted
  as faults.
