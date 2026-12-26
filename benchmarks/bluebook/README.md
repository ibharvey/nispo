# Preferred-name benchmark

How often does NISPO give the IUPAC **preferred** name of a structure, and does the
name still describe the right molecule? This page compares the original NISPO 0.2.2 with the
version in this repository. Both were run on the same molecules with the same settings.

## Preferred names

The test set is 6,386 structures with their preferred names. They come from the rules and worked
examples of the IUPAC recommendations (*Nomenclature of Organic Chemistry: IUPAC
Recommendations and Preferred Names 2013*, the "Blue Book"), plus further structures drawn for
rules that have few examples. A name counts only if every character matches.

| | Original 0.2.2 | This version |
|---|---:|---:|
| Exactly the preferred name | 3,677 (57.6%) | 6,386 (100%) |
| The same, ignoring prime and superscript style | 3,978 (62.3%) | 6,386 (100%) |
| No name returned | 290 | 0 |
| Name that [OPSIN](https://github.com/dan2097/opsin) reads as a different molecule | 69 | 0 |

By chapter of the recommendations:

| Chapter | Subject | Structures | Original 0.2.2 | This version |
|---|---|---:|---:|---:|
| P-1 | General principles | 553 | 68.9% | 100% |
| P-2 | Parent hydrides (chains, rings, fused, bridged, spiro and phane systems) | 1,094 | 58.3% | 100% |
| P-3 | Characteristic groups and substituents | 498 | 61.4% | 100% |
| P-4 | Choosing the senior parent | 572 | 42.7% | 100% |
| P-5 | Choosing the preferred name | 392 | 70.7% | 100% |
| P-6 | Classes of compounds (acids, esters, amides, amines, ...) | 2,246 | 61.3% | 100% |
| P-7 | Radicals and ions | 661 | 35.1% | 100% |
| P-8 | Isotopically modified compounds | 120 | 71.7% | 100% |
| P-9 | Stereochemistry | 242 | 52.9% | 100% |
| P-10 | Natural products (simple cases only) | 8 | 100% | 100% |

## Names on other molecules

To check that nothing else suffered, both versions also named 17,907 varied molecules,
99% of them not in the test set (mostly drug-like, about 1,800 ions, some labelled compounds and radicals). OPSIN 2.9.0 then read every name back.

| | Original, full | This version, full | Original, fast | This version, fast |
|---|---:|---:|---:|---:|
| Molecules given a name | 17,837 | 17,859 | 17,837 | 17,859 |
| Read back as the same molecule | 17,699 | 17,543 | 17,699 | 17,739 |
| Not readable by OPSIN | 101 | 307 | 81 | 113 |
| Read back as something else | 37 | 9 | 57 | 7 |

The last row for this version holds only differences in how a structure is drawn or its stereo is perceived, such as
CuCl2 as ions or with covalent bonds, or which nitrogen of an imidazolium ion carries the charge.
Full mode now gives more names that OPSIN 2.9.0 cannot read, because it prefers the recommended
form (see the end of this page).

## Speed

Median time per molecule on every fourth test structure, three alternating runs on one machine:

| | Original 0.2.2 | This version |
|---|---:|---:|
| Full mode | 12.0 ms | 10.0 ms |
| Fast mode | 6.1 ms | 7.2 ms |

## Reading these numbers

- **The test set was used during development.** Misses were looked at and fixed as rules, not
  as single molecules, but the score is still not a forecast for molecules the rules' examples do
  not resemble. Expect lower accuracy there.
- **The expected names were corrected along the way.** Where a printed name breaks the book's own
  rules or does not fit its drawing, the expected name was changed to follow the rules. Both columns
  use the corrected names.
- **Two printed examples are left out.** For one, the printed name describes a different molecule
  than the drawing beside it. For the other, the book prints a choice of parent that its own ranking
  rules do not give. The book does not settle either, so neither is scored. NISPO's names differ
  from the printed ones in both.
- **Known gaps:** symmetrical bis-carbamates are not yet named as such (`bis(carbamate)`), a few
  phosphorus acids with a heteroatom on phosphorus and N-fluoroimines get no name, and
  semisystematic natural-product names are out of scope.
- The set itself is kept private because it contains text from the book. Only totals are published.

## Name forms OPSIN 2.9.0 cannot read

Some preferred names from the 2013 recommendations are not understood by OPSIN 2.9.0. NISPO's
full mode writes them anyway, so an unreadable name is not necessarily a wrong one:

- radicals and bare substituent groups (`-yl`, `-ylidene`, `aminyl`, `oxyl`, acyl radicals)
- some ions and zwitterions (`-iumyl`, `-ylium`, `-idyl`, `-uidyl`)
- phane names (rings of rings)
- the stereodescriptors `r`/`s`, `seqCis`/`seqTrans` and `Ξ`
- peroxy and thioperoxy acids, esters and hydroperoxides with `OO`, `OS` or `SO` locants
- isotope descriptors on suffixes
- some ring assemblies and spiro names with superscript locants or bracketed components
- bridged fused names with composite bridges
- the 2013 ring names phenazarsinine and phenazaphosphinine, and rings with `aluma` or `indiga`

An unreleased version of OPSIN ([ibharvey/opsin](https://github.com/ibharvey/opsin)) reads most of
these: with it, 99.8% of the names NISPO gave on 25 December 2026 for the test structures came back
to the same molecule, against 91.2% with OPSIN 2.9.0. That version was developed against the same
test set, so this is a best case.

The log of every measured version is in [`runs/`](runs/).
