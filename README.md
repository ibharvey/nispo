# NISPO

## About this fork

This is a fork of [oxpig/nispo](https://github.com/oxpig/nispo) by the Oxford Protein
Informatics Group. Its goal is to make NISPO give the IUPAC **preferred** name (PIN) as
defined in the 2013 IUPAC Recommendations (the "Blue Book"), while keeping what upstream
already does well:

- **Preferred names:** more cases named exactly as the Blue Book prefers.
- **Round trip:** names that OPSIN parses back to the same structure; true breaks (OPSIN reads
  the name but gets another structure) must not grow. OPSIN is not the gold standard: a name
  the Blue Book prefers goes through even when OPSIN 2.9 cannot read it, and those forms are
  listed below.
- **Speed:** time per molecule in full and fast mode; this must not grow noticeably.

Progress is measured against a private test suite in which every case is tagged with the
Blue Book rule it tests. Only aggregate scores are published here: counts overall, per
chapter and per Blue Book section number, plus the round-trip share and timings on the same
cases. Each measured change adds a point to the chart.

<p align="center">
  <img src="benchmarks/bluebook/progress.svg" alt="Over time, for each measured version of this fork: share of Blue Book test suite cases named exactly (overall and by chapter), share of names OPSIN 2.9 parses back to the same structure with a band for cases whose standard name it cannot read, the same share with the updated OPSIN, and naming time per molecule" width="800">
</p>

- The round-trip panel has two lines for the same names. **OPSIN 2.9** is the released version.
  **Updated OPSIN** is the unreleased [ibharvey/opsin](https://github.com/ibharvey/opsin/tree/claude/confident-bell-33ch8m)
  (commit `6bd2e5b4`), run with radicals allowed (`-r`): 6,362 of 6,376 names (99.8%) come back on
  the latest run, against 5,818 (91.2%) with OPSIN 2.9. Allowing radicals gives 5,945 (93.2%) with
  2.9, and 6,219 (97.5%) come back with the updated OPSIN without it. The gain includes
  OPSIN's own unreleased changes since 2.9, and the updated OPSIN was developed against this
  suite, so it is a best case. Every run was renamed at its own commit for this line except
  `ion-radical-fix`, whose commit is no longer in the repository; it has no point.
- The shaded band on the round-trip panel counts cases where OPSIN 2.9 cannot get the
  structure back from the suite's own preferred IUPAC name, so no correctly named case there can
  complete the round trip with this OPSIN (examples: phane names, P-26; radicals such as
  aminylidene and acyl radicals, P-71; 2013 forms such as phenazarsinine; full list below). Names that OPSIN reads
  but turns into another structure are counted separately as true breaks: 41 in oxpig's code
  on the first suite; on the enlarged suite, 14 before this fork's class and ring work and 2 now. Every run in the history was renamed at its own commit to fill in these counts.
- The round-trip dip at the `phane-fix` run (2,327 to 2,308) is not a structure break: the band
  grows from 156 to 178 cases at that run, because OPSIN cannot read phane names at all.
- The suite grew from 2,636 to 6,387 cases after the `p42-acid-seniority` run. The drop at
  `suite-6387-before` is the same code scored on the larger suite (5,176 exact, 81.0%), not a
  regression; `functional-heteroatom-rings` is the next change (6,023 exact, 94.3%). Compare
  runs only within the same suite.
- `suite-corrected-before` is again the same code, scored after 28 faulty suite cases were
  corrected (6,042 exact, 94.6%). `classes-ions-bridged-rings` is the naming change that
  follows (6,160 exact, 96.4%). `suite-corrected-names` is that same code after 41 more
  suite names were corrected (6,196 of 6,386 exact, 97.0%), so its rise is not a naming gain.
  `four-naming-bugs` is the next naming change (6,203 exact, 97.1%).
  `remaining-names` follows it (6,280 exact, 98.3%).
- Scores for each run: [`benchmarks/bluebook/`](benchmarks/bluebook/) (`baseline.md` is oxpig's
  code unchanged; later files are this fork's changes, each with its change from the run before).
- History behind the chart: [`benchmarks/bluebook/history.csv`](benchmarks/bluebook/history.csv), and
  [`updated-opsin.csv`](benchmarks/bluebook/updated-opsin.csv) for the updated OPSIN.
- Before merging a change: `python tools/release_check.py --suite PATH --opsin OPSIN_JAR`
  (needs read access to the private suite and an OPSIN 2.9.0 jar). It runs the fork's tests
  in full and fast mode, scores `origin/main` and the working tree side by side on the same
  machine, and fails if a previously passing case is lost, the round trip drops (outside the
  band), or naming is slower in every paired timing run. It prints only counts.
- To add a run: `python tools/bluebook_baseline.py --suite PATH --label NAME --opsin OPSIN_JAR
  --updated-opsin UPDATED_JAR --updated-opsin-version COMMIT` (the last two are optional),
  then `python tools/bluebook_progress.py add NAME --note "..." --fork-checks PASSED/TOTAL`,
  which appends to the history and redraws the chart. Timings are only comparable between
  runs on the same machine with the same `--jobs`.
- The chart is drawn only from the history. The history merges line by line, so after a
  merge run `python tools/bluebook_progress.py chart` and commit what it writes;
  `chart --check` fails if the committed chart is out of date.

### Name forms OPSIN 2.9 cannot read

These are Blue Book preferred-name forms that OPSIN 2.9.0 cannot turn back into the right
structure, even from the suite's own preferred name. This fork writes them anyway, so a correct
name here lowers the round-trip count and lands in the chart's shaded band. They are problems
for OPSIN, not for the names. Counts are from the earlier 2,636-case suite; "named" is how many
of those this fork named exactly. On the 6,386-case suite 553 names fall in this group.

| Name form | Blue Book sections | Cases | Named |
|---|---|---|---|
| Radicals and bare substituent groups (methyl, acyl, aminyl, amidyl, oxyl, ylidene, ylo- prefixes) | P-33, P-70, P-71 | 112 | 109 |
| Ions and zwitterions: -iumyl, -ylium, -idyl, -uidyl, iminiumyl, nitrilium prefixes | P-72 to P-75, P-77 | 45 | 39 |
| Phane names (benzenacyclophanes and heterophanes) | P-26, P-31, P-44.2, P-51, P-52, P-62.2, P-63.2 | 33 | 29 |
| Stereodescriptors r/s, seqCis/seqTrans, Ξ | P-46, P-91, P-92 | 22 | 21 |
| Chalcogen peroxols (OS-thioperoxol and similar) and their anions | P-33, P-56, P-63, P-72 | 18 | 15 |
| Isotope descriptors on suffixes and nuclide names | P-81, P-82, P-84 | 14 | 14 |
| Ring assemblies and spiro names with superscript locants or bracketed components | P-16.2, P-31.1, P-51, P-52 | 10 | 1 |
| Bridged fused names with composite bridges | P-44.2 | 2 | 0 |
| phenazarsinine, phenazaphosphinine (2013 forms) | P-25.2.2 | 2 | 2 |
| hydroxyphosphonoyl prefix | P-42 | 1 | 1 |
| Single cases (dithioic acid parentheses, carboperoxothioic OO-acid, silane and phosphorus ring stems, λ2 amines) | P-13, P-43, P-52, P-61 | 6 | 1 |
| **Total** | | **265** | **232** |

Also written although no suite case uses them yet: ring names with aluma and indiga (P-22.2;
OPSIN reads these terms only in Hantzsch-Widman names), and fused names with an azano bridge
(P-25.4). Also written since: site letters in thioic and peroxoic acids (O,O-acid, SO-thioperoxolate,
bis(thioic S-acid)), P-65, P-67 and P-72. The chart's band counts only the cases whose name from this fork also fails the round
trip, so it is smaller than this total.

All credit for NISPO itself goes to its authors at oxpig. The original BSD 3-Clause license
and notices are kept unchanged in [`LICENSE`](LICENSE) and
[`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). This fork is not published on PyPI;
`pip install nispo` installs the upstream package. The rest of this README is upstream's.

---

NISPO is an open-source, RDKit-based Python package for generating IUPAC names
of molecules. Generated names are designed to pass an OPSIN round-trip test, in
which [OPSIN](https://doi.org/10.1021/ci100384d) parses the name back to the same
molecular structure. The entire NISPO codebase was generated by OpenAI Codex,
using GPT-5.5 through version 0.1.7 and GPT-6, 6.1, and 6.2 for versions 0.2.0 onwards.

<p align="center">
  <img src="docs/assets/nispo-opsin-roundtrip.png" alt="NISPO converts a molecular structure into a name, and OPSIN converts the name back into the same structure" width="900">
</p>

## Installation

```bash
pip install nispo
```

NISPO requires Python 3.10 or newer and RDKit 2024.09.6 or newer.

## Quick start

Use `mol_to_iupac` to name an RDKit molecule, `smiles_to_iupac` to convert a
single SMILES string, or `smiles_to_iupac_batch` to convert multiple SMILES
strings at once:

```python
from rdkit import Chem
from nispo import mol_to_iupac, smiles_to_iupac, smiles_to_iupac_batch

mol = Chem.MolFromSmiles("CCO")
mol_to_iupac(mol)
# 'ethanol'

smiles_to_iupac("CCO")
# 'ethanol'

smiles_to_iupac_batch(["CCO", "not-a-smiles"])
# ['ethanol', '']
```

Unsuccessful conversions return an empty string (`""`). Batch conversion
preserves the number and order of the inputs.

Since 0.2.0, NISPO has two modes: **fast** prioritises speed and OPSIN
round-trip accuracy, while **full** (the default) aims to follow Blue Book naming
conventions more closely.

```python
smiles_to_iupac("CCO", mode="fast")
smiles_to_iupac_batch(["CCO", "CC(=O)O"], mode="fast")
```

For optional parallel naming, see the [execution guide](docs/EXECUTION.md).

## Performance

NISPO achieved 98.1% OPSIN round-trip accuracy on a held-out benchmark of 103
million PubChem compounds. It is optimized for OPSIN round-trip validity rather
than preferred IUPAC nomenclature, so generated names may differ from names
listed in databases.

## Blue Book preferred-name score (this fork)

This fork is measured against a Blue Book test suite of preferred IUPAC names
(P-1 to P-10, cases tagged by section number). The suite is kept in a separate
private repository and is never copied here; only aggregate scores are
committed. The baseline for the unchanged upstream code is in
[`benchmarks/bluebook/baseline.md`](benchmarks/bluebook/baseline.md):
1,736 of 2,635 cases (65.9%) give the exact preferred name in full mode.

With read access to the suite, rerun the score with:

```bash
python tools/bluebook_baseline.py --fetch                # clones the private suite
python tools/bluebook_baseline.py --suite PATH --label NAME   # or use a local checkout
```

Without access the script stops with an error. See
[`benchmarks/bluebook/README.md`](benchmarks/bluebook/README.md).

## Citation

If you use NISPO in your work, please cite:

```bibtex
@article{runcie2026nispo,
  title   = {{NISPO}: Open-source {IUPAC} name generation tool},
  author  = {Runcie, Nicholas T. and Imrie, Fergus and Deane, Charlotte M.},
  journal = {arXiv preprint arXiv:2607.26113},
  year    = {2026},
  doi     = {10.48550/arXiv.2607.26113}
}
```

OPSIN is described in Lowe, D. M.; Corbett, P. T.; Murray-Rust, P.; Glen, R. C.
*Chemical Name to Structure: OPSIN, an Open Source Solution.* **Journal of
Chemical Information and Modeling** 2011, 51 (3), 739–753.
[https://doi.org/10.1021/ci100384d](https://doi.org/10.1021/ci100384d).

## License

NISPO is released under the BSD 3-Clause License. See [LICENSE](LICENSE).

## AI disclosure

This repository was developed using OpenAI Codex. The codebase is AI-generated
and was created through an autonomous self-iteration process: Codex repeatedly
ran the benchmark, inspected failures, updated the implementation, and reran
the benchmark until high OPSIN round-trip accuracy was achieved.
