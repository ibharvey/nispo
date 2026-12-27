"""Round trips of names whose parent is chosen among several of one kind, or whose suffix a writer could lose.

The structures were drawn for these tests: two like rings with the same suffix
and different prefixes, multiple bonds or locants, esters with two acids or two
alcoholic components of one class, formyl groups on ring nitrogen, and chains
with phosphorus atoms that bear several carboxylic acid groups.
"""

import re

import pytest

pytestmark = pytest.mark.full_only

THIOL = "CC(C)(CO{})C(O)C(=O)NCCC(=O)NCCS{}"
PHOSPHATES = ("P(=O)(O)O", "P(=O)(O)OP(=O)(O)OCC8CCCO8")
ACYLS = ("C(=O)C(CC(=O)O)CC(=O)O", "C(=O)CC(C)(C(=O)O)C(=O)O", "C(=O)C(C(=O)O)C(C)C(=O)O", "CC(C(=O)O)C(O)C(=O)O",
         "C(=O)CC(CCC(=O)O)CCC(=O)O", "C(=O)C(F)C(C(=O)O)C(C(=O)O)C(=O)O", "C(=O)c7ccc(C(=O)O)nc7",
         "C(=O)C7CC(C(=O)O)CC7C(=O)O")
FAMILIES = {
    "like-rings": (
        "CC1CCCC(NC2CCCC(Cl)C2C)C1", "OC1CCC(NC2CC=CCC2)CC1", "OC1CCC([NH2+]C2C=CCCC2)CC1C", "NC(=O)c1ccc(Oc2ccc(C(N)=O)c(F)c2)cc1",
        "N#Cc1ccc(Sc2cc(C#N)ccc2Br)cc1", "O=Cc1ccc(COc2ccc(C=O)cc2C)cc1", "Oc1ccc(Oc2ccc(O)c(Cl)c2C)cc1",
        "OC(=O)c1ccc(Cc2ccc(C(=O)O)cc2C)cc1", "[O-]C(=O)c1ccc(Cc2ccc(C(=O)[O-])cc2C)cc1",
        "[O-]S(=O)(=O)c1ccc(Oc2ccc(S(=O)(=O)[O-])cc2Cl)cc1", "O=C1CCC(OC2CCC(=O)CC2C)CC1", "SC1CCC(CC2CCC(S)C(C)C2)CC1",
        "OCC1OC(OC2C(O)COC(O)C2O)C(O)C(O)C1F", "OC(=O)C1CC(O)CC(OC2CC(O)CC(O2)C(=O)O)O1"),
    "unsaturated-links": (
        "CC1=C(/C=C/C=C/C2=C(C)CCCC2)CCCC1", "CC1(C)CCCC=C1/C=C/C1=CCCCC1(C)C", "Oc1ccc(/C=C/C=C\\c2ccc(O)cc2)cc1",
        "OC(=O)c1ccc(/C=C/C(C)=C/c2ccc(C(=O)O)cc2)cc1", "C[C@H]1CCC=C[C@@H]1OC[C@H](C)O[C@H]1C=CCC[C@@H]1C"),
    "two-acids-in-an-ester": (
        "O=C(OC1CCCC1)c1cccc(OC(=O)c2ccccc2)c1", "CC(=O)Oc1ccccc1CC(=O)OC1CC1", "COC(=O)C1CC=CCC1OC(=O)C1CCCCC1C",
        "CCOC(=O)CCCCOC(=O)CCCC", "CCOC(=O)CC(O)COC(=O)CCC", "COC(=O)CCc1ccccc1OC(=O)CC",
        "Cc1ccc(cc1)C(=O)OCc1ccc(OC(=O)c2ccc(C)c(C)c2)cc1", "COC(=O)c1ccc(OC(=O)c2ccc(OC)c(OC)c2)cc1",
        "COC(=O)c1ccsc1OC(=O)c1cccs1", "CCC(=O)OCc1ccc(COC(=O)CCl)cc1"),
    "two-alcohols-in-an-ester": (
        "CCC(=O)Oc1ccc(Oc2ccc(OC(=O)CC)c(Br)c2)cc1", "CC(=O)OC1CCC(CC2=CCC(OC(C)=O)CC2)CC1", "CC(=O)OCC(C)COCCCOC(C)=O",
        "O=C(OC1CCC(OC2CCC(OC(=O)c3ccccc3)C(C)C2)CC1)c1ccccc1", "CC(=O)Oc1ccc(-c2ccc(OC(C)=O)nc2)cc1"),
    "formyl-on-ring-nitrogen": (
        "O=CN1CCCC(=O)C1", "O=CN1C(=O)CCC1C", "CC(=O)C1CCCN1C=O", "O=CN1CCC(CCC(C)=O)C1", "O=CN1CCCC(C=O)C1",
        "O=CN1CCC2(CC1)OCCCO2", "O=CN1c2ccccc2CC(=O)c2ccccc21", "O=CN1C2CCCC1CC(=O)C2", "O=CN1CCc2c(Cl)cccc21",
        "O=CN1CC(=O)Nc2ccccc21", "O=CN1CCC(=NO)C1", "O=CN1CCCC1C(=O)c1ccncc1", "O=Cn1cc(C(C)=O)c2ccccc21"),
    "several-acids-on-a-phospha-chain": tuple(THIOL.format(p, acyl) for p in PHOSPHATES for acyl in ACYLS) + (
        "OC(=O)CCOP(=O)(O)OCCOCCC(=O)O", "O=P(O)(O)OCCOCCOCC(C(=O)O)C(C)C(=O)O"),
}


@pytest.mark.parametrize("family", FAMILIES)
def test_names_denote_their_structures(naming, assert_graphs, family):
    structures = FAMILIES[family]
    names = naming.names(structures)
    assert all(names), names
    assert_graphs(structures, names)


@pytest.mark.parametrize("structure", (
    "CC1CC(NC2CC=CCC2)CCC1Cl", "OC1CCC([NH2+]C2C=CCCC2)CC1C", "CC1CCCCC1NC1CCC=CC1"))
def test_ring_with_more_multiple_bonds_is_the_parent(naming, structure):
    """P-44.4.1.1 comes before the number of the prefixes (P-45.2.1)."""
    name, = naming.names((structure,))
    assert re.search(r"cyclohex-\d-en-1-amin(?:e|ium)$", name), name


def test_choice_does_not_depend_on_the_order_of_the_atoms(naming):
    """P-45: one name for each writing of a molecule with two like parents."""
    pairs = (("NC(=O)c1ccc(Oc2ccc(C(N)=O)c(F)c2)cc1", "Fc1c(C(N)=O)ccc(c1)Oc1ccc(cc1)C(=O)N"),
             ("CC(=O)Oc1ccc(Oc2ccc(OC(C)=O)c(Cl)c2)cc1", "Clc1c(OC(=O)C)ccc(c1)Oc1ccc(cc1)OC(=O)C"),
             ("COC(=O)CC1CCCCC1OC(C)=O", "O=C(C)OC1C(CC(=O)OC)CCCC1"))
    for pair in pairs:
        assert len(set(naming.names(pair))) == 1


def test_formyl_group_on_ring_nitrogen_is_a_suffix(naming):
    """P-66.6.1.1.3 with P-41: aldehydes are senior to ketones and pseudoketones, and junior to acids and amides."""
    for name in naming.names(FAMILIES["formyl-on-ring-nitrogen"]):
        assert name.endswith("carbaldehyde"), name
    for name in naming.names(("O=CN1CCC(C(=O)O)C1", "O=CN1CCCC(C(N)=O)C1", "O=CN1CCC(C#N)C1")):
        assert "formyl" in name


def test_every_acid_group_that_the_parent_can_bear_is_a_suffix(naming):
    """P-51.4.1.3, P-44.1.1: no parent hydride with all the acid groups as prefixes, neutral or as an anion."""
    neutral = FAMILIES["several-acids-on-a-phospha-chain"]
    anions = tuple(THIOL.format("P(=O)([O-])[O-]", acyl.replace("C(=O)O", "C(=O)[O-]")) for acyl in ACYLS[:3])
    for name in naming.names(neutral):
        assert name.endswith("acid"), name
    for name in naming.names(anions):
        assert name.endswith("ate") and "carboxylato" not in name, name
