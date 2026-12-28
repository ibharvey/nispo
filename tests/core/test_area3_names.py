"""Round trips of names whose class, descriptors or letters depend on a distant part.

The structures were drawn for these tests. Each family repeats one kind of
group, so that a writer has to compare or multiply two units: anhydrides of
configured acids, acid-derived oxy prefixes, equal functional parents on one
arm, and diesters whose central group is a stereocentre by its unlike ends.
"""

import re

import pytest

ACYLS = (("C[C@H](O)C(=O)", "C(=O)[C@@H](O)C"), ("CC(=O)O[C@H](C)C(=O)", "C(=O)[C@@H](C)OC(C)=O"),
         ("C[C@H]7CCC[C@@H]7C(=O)", "C(=O)[C@H]8CCC[C@@H]8C"), ("CC(F)[C@H](C)C(=O)", "C(=O)[C@@H](C)C(F)C"),
         ("C[C@]7(CCCO7)C(=O)", "C(=O)[C@@]8(C)CCCO8"), ("CC[C@@H](C)S(=O)(=O)", "S(=O)(=O)[C@H](C)CC"))
ACID_OXY = ("O[Se](=O)(=O)O{}", "O[Se](=O)O{}", "OS(=O)O{}", "OS(=O)(=O)O{}", "OP(=O)(O)O{}", "OO{}", "OS(=O)(=O)N{}")
CENTRES = ("[C@H](O)", "[C@@H](O)", "[C@H](F)", "[C@@H](OC(C)=O)", "[C@@](C)(CO)", "[C@H](N)")
DIESTERS = (("OP(=O)(O)O", "OP(=O)(O)O"), ("OS(=O)(=O)O", "OS(=O)(=O)O"), ("OC(=O)O", "OC(=O)O"))
FAMILIES = {
    "arms-of-the-pseudoasymmetric-cyclohexane": (
        "CO[C@@H]1CC[C@@H](OCCOC(C)=O)CC1", "CCO[C@@H]1CC[C@@H](OC[C@H](O)COC(C)=O)CC1", "CO[C@@H]1C[C@@H](OCCOC(C)=O)C1",
        "N[C@@H]1CC[C@H](OCCOC(=O)c2ccccc2)CC1", "N#C[C@@H]1C[C@H](OCCOC(=O)OC)C1", "COC[C@@H]1C[C@H](OCCOS(=O)(=O)C)C1",
        "CO[C@@H]1CC[C@@H](OCCCCOC(C)=O)CC1", "CO[C@@H]1CC[C@@H](OCc2ccccc2)CC1"),
    "one-group-on-carbamoyl": (
        "CN(C)C(=O)OCC1CCCC(C(=O)O)O1", "CCN(CC)C(=O)OCC1CCCC(OC(C)=O)O1", "CCN(C)C(=O)OCC1CC(F)CC(C(=O)O)O1"),
    "prefixes-with-a-nitrogen-locant": (
        "OC(=O)c1cc(N(C)S(=O)(=O)CC(C)C)cc(CC)c1", "OC(=O)c1cc(N(C)C(=O)C(C)C)ccc1OCC", "OC(=O)c1cc(N(C)N(C)CC)cc(CC)c1",
        "OC(=O)c1cc(C(=NC)NCC)cc(I)c1", "CC[C@@H](C)C(=O)N(C)C[C@@H](O)CN(C)C(=O)[C@@H](C)C(=O)OC",
        "CC(C)N(C(=O)C(=O)O)c1ccccc1", "[O-]C(=O)c1c(C[n+]2ccccc2)cccc1OC", "[O-]C(=O)C1C(C[n+]2ccccc2)CCCC1CCC"),
    "esters-of-polycarbonic-acids": (
        "CCOC(=O)OC(=O)OCC", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C", "COC(=O)OC(=O)OC(=O)OC", "CCOC(=O)OC(=O)O"),
}
LIKE_CLASSES = {
    "carbamate": ("COC(=O)NCCc1ccc(NC(=O)OC)cc1", "COC(=O)NC1CCN(CCNC(=O)OC)CC1", "CCOC(=O)NC[C@@H](C)CCNC(=O)OCC",
                  "COC(=O)NC1CC(F)C(OC2OC(C)C(NC(=O)OC)CC2)OC1C", "CNC(=O)OCCc1ccc(OC(=O)NC)cc1",
                  "CNC(=O)OCc1cccc(OC(=O)NC)n1", "CN(C)C(=O)OCC1CC(F)CC(OC(=O)N(C)C)O1"),
    "urea": ("CNC(=O)NCCc1ccc(NC(=O)NC)cc1", "CNC(=O)Nc1cccc(CNC(=O)NCC)c1", "NC(=O)NCCc1ccc(NC(N)=O)cc1",
             "CN(C)C(=O)N(C)c1ccc(CNC(=O)NCC)cc1", "CC(C)NC(=S)NCCCc1ccc(NC(=S)NC)cc1",
             "O=C(NCc1ccccc1)Nc1ccc(NC(=O)Nc2ccccn2)cc1",
             "CC[C@H](C)NC(=O)N[C@@H]1CCC[C@@H](NC(=O)N[C@@H](C)CC)C1", "CNC(=O)Nc1ccc(Oc2ccc(NC(=O)NC)c(Cl)c2)cc1"),
    "amide": ("O=S(=O)(NCCc1ccc(NS(=O)(=O)c2ccccc2)cc1)c1ccccc1", "CC(=O)NCCSc1ncc(NC(C)=O)cc1Cl",
              "O=C(NCCCOc1ccc(NC(=O)c2ccccc2)cc1)c1ccccc1", "CC(=O)N(C)CCc1ccc(N(C)C(C)=O)cc1"),
    "phosphonate": ("COP(=O)(OC)Cc1ccc(P(=O)(OCC)OCC)cc1", "COP(=O)(OC)COc1ccc(CP(=O)(OC)OC)cc1"),
    "carbonate": ("COC(=O)OCCc1ccc(OC(=O)OC)cc1", "CCOC(=O)OCC1CCC(OC(=O)OC)CC1"),
    "sulfonate": ("CS(=O)(=O)OCCc1ccc(OS(C)(=O)=O)cc1", "Cc1ccc(cc1)S(=O)(=O)OCCOc1ccc(OS(=O)(=O)c2ccc(C)cc2)nc1"),
    "phosphate": ("COP(=O)(OC)OCCc1ccc(OP(=O)(OC)OC)cc1", "COP(=O)(O)OCCc1ccc(OP(=O)(O)OC)cc1"),
}


@pytest.mark.full_only
@pytest.mark.parametrize("acyl, mirrored", ACYLS)
def test_anhydride_of_a_configured_acid_has_its_class_word(naming, assert_graphs, acyl, mirrored):
    """P-65.7.1: the symmetrical and the mixed anhydride and thioanhydride."""
    structures = tuple(f"{acyl}{bridge}{end}" for bridge in "OS" for end in (mirrored, "C(=O)CC", "C(=O)c9ccccc9"))
    names = naming.names(structures)
    assert all(name.endswith("anhydride") for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("prefix", ACID_OXY)
def test_prefix_of_an_acid_beside_a_suffix_round_trips(naming, assert_graphs, prefix):
    structures = tuple(prefix.format(rest) for rest in ("CCC(=O)O", "c1ccc(C(=O)O)cc1", "C[C@H](C)CC(=O)O", "C1CCCC(C(=O)O)C1"))
    names = naming.names(structures)
    assert not any(re.search(r"\((?:selenon|selenin|sulf|sulfin|phosphon)o\)oxy", name) for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("centre", CENTRES)
def test_central_group_keeps_the_centre_made_by_its_unlike_ends(naming, assert_graphs, centre):
    """P-91.3, P-93.1.1: the two arms of the centre differ only behind the acid groups."""
    structures = [f"CC{left}C{centre}C{right}{end}" for left, right in DIESTERS for end in ("C", "CC(C)C", "c1ccccc1")]
    structures += [f"CCCCOC[C@H](COP(=O)(O)OC{centre}COP(=O)(O)OC[C@@H](COCCC)OCCC)OCCCC"]
    names = naming.names(structures)
    if "OC(C)=O" in centre:                 # P-41: the ester of the carboxylic acid is the parent
        assert all(re.search(r"yl (?:.*-)?(?:acetate|carbonate|bis\(.* carbonate\))", name) for name in names), names
    else:
        assert all("diyl bis(" in name or "phosph" not in name and "sulf" not in name for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_family_round_trips(naming, assert_graphs, family):
    names = naming.names(FAMILIES[family])
    assert not any("oxabut" in name or re.search(r"(methyl|ethyl)\(\1\)", name) for name in names), names
    assert_graphs(FAMILIES[family], names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("word", LIKE_CLASSES)
def test_one_of_two_like_groups_is_the_parent(naming, assert_graphs, word):
    """P-41 and P-45: neither the hydrocarbon nor the heterocycle between them."""
    names = naming.names(LIKE_CLASSES[word])
    assert all(re.search(word + r"[)\]}]*$", name) for name in names), names
    assert_graphs(LIKE_CLASSES[word], names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("word", ("carbamate", "urea", "amide", "sulfonate"))
def test_like_parent_does_not_depend_on_the_atom_order(naming, word):
    from rdkit import Chem

    for structure in LIKE_CLASSES[word]:
        mol = Chem.MolFromSmiles(structure)
        turned = Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(range(mol.GetNumAtoms()))[::-1]), canonical=False)
        first, second = naming.names((structure, turned))
        assert first == second


@pytest.mark.parametrize("earlier, later", (
    ("{(2S,3S)-N,3-dimethyl-2-hydroxypentanamido}", "ethyl"), ("N,N-dimethylcarbamoyl", "ethoxy"),
    ("3H,5H-furo[3,4-f]indol-1-yl", "hydroxy"), ("8-oxo", "(pyridin-1-ium-1-yl)methyl"),
    ("1-benzofuran-2-yl", "benzo[b]thiophen-2-yl"), ("naphtho[1,2-f]quinolin-2-yl", "naphtho[1,2-g]quinolin-1-yl")))
def test_letters_of_locants_do_not_count(earlier, later):
    """P-14.5: letters used as locants or in a fusion descriptor are no Roman letters of the name."""
    from nispo.formatting import prefix_alphabetization_key

    assert prefix_alphabetization_key(earlier) < prefix_alphabetization_key(later)


@pytest.mark.parametrize("prefixes", (("bromo", "ethyl"), ("(2-oxopropyl)", "propyl"), ("(N,2-dimethylpropanamido)", "ethyl")))
def test_prefix_cited_first_takes_the_lower_locant(prefixes):
    """P-14.4 (g), also where the locants of three groups are the same in both directions; a linked place is fixed."""
    from nispo.cited_locants import lowest_cited_locants

    first, second = prefixes
    for high, low in (("5", "3"), ("6", "2")):
        for parent in ("benzoic acid", "phenyl", "cyclohexane-1-carboxamide"):
            assert lowest_cited_locants(f"{high}-{first}-{low}-{second}{parent}") == f"{low}-{first}-{high}-{second}{parent}"
    for fixed in (f"2,2′-methylenebis(5-{first}-3-{second}phenol)", f"5-{first}-2-{second}phenol",
                  f"(1R,3S,5R)-5-{first}-3-{second}cyclohexyl", f"5-{first}-3-{second}pyridin-2-yl"):
        assert lowest_cited_locants(fixed) == fixed
