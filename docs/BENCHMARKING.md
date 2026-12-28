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

The figures show why: see [ChEBI's names against the same rules](#chebis-names-against-the-same-rules).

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

### The round of fixes after the scan

The sample and the scan gave 108 compounds to check. Checked once more against the book:

| Area | Compounds | Fixed | Claim rejected | Open |
|---|---:|---:|---:|---:|
| Spelling, marks and order of prefixes | 15 | 15 | 0 | 0 |
| Parents and suffixes | 24 | 24 | 0 | 0 |
| Ring names | 25 | 12 | 8 | 5 |
| Ions and missing names | 28 | 25 | 0 | 3 |
| Multiplied names and esters | 16 | 15 | 1 | 0 |

Nine of the claimed faults did not survive a last reading of the rule: check a claim
before coding it.
Of 13,590 compounds from all samples, 511 names changed, 349 of them through the
phospholipid ruling. No changed name that OPSIN reads describes another structure;
OPSIN cannot read the esters of two different, numbered acids.
No new random sample has been scored since, so the failure rate after this round is
not known.

## Watching the choice of parent

Wrong parents are the kind of fault that came back most often. `nispo/parent_decision.py` decides the
parent from the structure alone (P-41 to P-44.4.1.2, P-51.4, P-52.2). `tools/parent_watch.py` compares it with the parent that OPSIN 2.10 finds in a finished name:

    python tools/parent_watch.py --self-check
    python tools/parent_watch.py names.tsv --classpath '<folder with the OPSIN 2.10 jars>/*' --out rows.json

It has nothing to say about names that OPSIN cannot read (many phanes), most ions, several components,
metals, anhydrides, acid halides and some acids of phosphorus, sulfur and nitrogen. It gives several
answers where peptide names, 'a' chains or phanes are not settled. Everything else about a name (numbering,
stereo, spelling, order of prefixes) is outside its scope. A difference is a question for the book, not a fault.

| Names | Judged | Parent agrees | Differs | Faults of the name after reading the rule |
|---|---:|---:|---:|---:|
| The book's own names, from the test suite | 5,012 | 4,952 | 60 | – (limits of the watcher) |
| nispo, the 13,590 compounds sampled before | 11,573 | 11,530 | 43 | 26 |
| nispo, 3,250 new ChEBI compounds without undefined groups | 2,495 | 2,462 | 33 | 28 |

About half of the 60 differences on the book's names are sugars, lipids, nucleotides and peptides, whose
names in P-10 do not follow the general order. The faults were read once, by one reader, not twice as the
procedure above asks. The older compounds had led to fixes, so only the last row estimates a rate: about 1.1%
of the judged names have a wrong parent. It is 6 of 1,341 where ChEBI gives an IUPAC name and 22 of 1,154
where it gives none. All samples before were drawn from the first kind, so their failure rates are
probably too low for ChEBI as a whole.

Where the 28 come from:

- 13 have no recorded route in `smiles_to_iupac_result`: an old last-resort writer that cites the senior
  group as a prefix. Only 4 of 300 names with an agreeing parent have no route.
- 9 come from `general:` and similar routes that miss the senior group, the senior ring or the longer chain.
- 6 have a carboxamide on a ring nitrogen atom next to another amide.

### Naming on the decided parent

The table above is from before this step. `nispo/decided_parent_names.py` runs last, on the finished name of
full mode. When that name visibly cites a junior class, fewer groups, or an acid or amide on another parent
than the decided one, it writes the name again on the decided parent: every arm is named by itself, a marker
holds its place while the rest is named, and the arms go back in. If a step fails, or a configuration would
be lost, the old name stays. The route of such a name is `general:decided-parent`.

| Names | Differs before | Differs after | Names changed |
|---|---:|---:|---:|
| The 13,590 compounds sampled before | 43 | 24 | 20 |
| The 3,250 new compounds, used to build the step | 33 | 8 | 25 |
| 1,441 other new compounds, not looked at before | 13 | 6 | 7 |

Only the last row is a test on unseen names, and it is small. OPSIN reads each changed name as the input
structure with its configuration, but for one adamantane whose input has labels at centres that allow one form
only. 44 of the 54 faults above are gone. The step takes about 4 ms per compound, 3% of the time of full mode.
Fast mode does not use it.

Open: esters of one ring with two different alcohols that need locants (P-65.6.3.3.2.1), suffixes shared between a
ring carbon and a ring nitrogen atom, deuterated compounds, ring nitrogen atoms with a configuration,
per-acetylated disaccharides, and a few others.
Two equal functional parents get a substitutive name where P-51.3.1 asks for a multiplicative one.

An input with an undefined part (`*`) gets no name in either mode, with the route `undefined-atoms`. Before, 162
of 241 such inputs got a name, and every one that OPSIN could read left the undefined part out.

## ChEBI's names against the same rules

Figures from the last two draws from ChEBI: 5,085 compounds, one fixed nispo
version per draw, before any of the faults found in them were fixed. ChEBI's name
is the first one listed as an IUPAC name that OPSIN reads best.

**Agreement.** nispo's name equalled ChEBI's for 1,360 (27%). In random sample 6,
about 94% of nispo's names were acceptable by rule. Agreement therefore measures
house style, not correctness.

**Forms the Blue Book replaces.** Simple text patterns, so a lower limit. They cover
only the few points listed:

| Form in the name | Preferred form | Rule | ChEBI | nispo |
|---|---|---|---:|---:|
| chromene, chromane, isochromene … | 1-benzopyran, 2-benzopyran | Table 2.8 | 379 | 0 |
| prop-2-enyl, hepta-1,3-dienyl … | prop-2-en-1-yl, hepta-1,3-dien-1-yl | P-32.1.1 | 251 | 0 |
| (octadecanoylamino) … | octadecanamido | P-66.1.1.4.3 | 42 | 0 |
| isopropyl, allyl … | propan-2-yl, prop-2-en-1-yl | P-29.6, P-32.3 | 7 | 0 |
| acetoxy | acetyloxy | P-65.6.3.2.3 | 4 | 0 |
| 3-furyl, hexanyl … | furan-3-yl, hexan-2-yl … | P-29, P-32 | 4 | 0 |
| **Any of these** | | | **646 (13%)** | **0** |

**Structure.** Names read back with OPSIN and compared with the entry's structure:

| Reading | ChEBI | nispo |
|---|---:|---:|
| Atoms joined differently | 16 | 5 |
| Charge or number of hydrogen atoms differs | 20 | 1 |
| Same formula and skeleton, other tautomer or bond placement | 15 | 0 |
| Same compound, stereochemistry missing, added or different | 111 | 4 |
| Not readable by OPSIN | 670 | 520 |

Only the first row points to a wrong structure, and some of those are OPSIN
misreadings or open-chain and ring forms of a sugar. Clear errors in ChEBI, read by
hand, include CHEBI:86086 (an ester where the entry has an amide), CHEBI:81485 (the
prenyl group is missing), CHEBI:4359 (an extra ketone), and CHEBI:43157, 84058, 85891
and 90444 (groups placed on the other nitrogen atom of glutamine). nispo had real
errors too, for example pantethine (CHEBI:31959, since fixed).

**Where ChEBI was better.** Of 114 nispo names judged faulty in sample 6 and the
scans after it, the right name given by the reviewers was ChEBI's own in at least 15.
The database is a useful hint; it is not proof.

**Limits of this comparison.**
- Reviewers judged only nispo's names. ChEBI's have had no such review, so there is
  no overall fault rate for ChEBI, and none should be quoted.
- ChEBI does not promise preferred names. Many of the forms above are allowed in
  general nomenclature, and its semisystematic names of natural products are
  legitimate. They are "not preferred", not "wrong".
- nispo was developed against OPSIN, so OPSIN figures favour nispo.
- The patterns were chosen from differences already seen, on points nispo follows.
  They show that ChEBI is not a standard, not how good nispo is.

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
- Peptide amides keep peptide-style names, like peptides with a free acid end.
- A ring system has one name, with the lowest fusion locants, whatever its
  substituents. The rules of orientation (P-25.3.2.3) come before the locants of
  P-25.3.3.1.2.
- An anion, a cation or a free acid stays senior to every ester.
- Unsettled: von Baeyer or phane names for porphyrin-type macrocycles. Not counted
  as faults.
