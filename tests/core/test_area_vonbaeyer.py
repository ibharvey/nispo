"""Ring systems that need a fusion or bridged fusion name instead of a von Baeyer name.

The structures were drawn for these tests. P-52.2.4.1 and P-52.2.4.4.3 give a ring
system with two rings of five or more members its fusion name wherever it stands:
alone, below a suffix, in an ester, in a spiro name or with charged ring atoms.
"""

import re

import pytest

pytestmark = pytest.mark.full_only

FUSED = {
    "rings-of-eight-to-ten-members-in-a-chain-of-rings": (
        "C1Cc2ccccc2-c2cc3OCOc3cc2CS1", "CC1Cc2ccccc2-c2ccc3ccccc3c2CO1", "O=C1c2ccccc2COCc2ccc3OCCOc3c12",
        "C1CCc2cc3ccccc3nc2-c2ccccc2C1", "CN1Cc2ccccc2Cc2c(CC1)c1ccccc1o2", "Fc1cc2c(cc1F)-c1ccccc1CCC(O)CC2",
        "CN1CCc2cc3c(cc2C(=O)Cc2ccc(OC)c(OC)c2C1)OCO3", "O=C1CCc2cc3OCOc3cc2CCN1", "c1ccc2c(c1)CCCCc1c2[nH]c2ccccc12"),
    "epoxides-and-cyclopropanes-on-wide-rings": (
        "C1CC2OC2c2ccccc2CCO1", "CC1C2OC2CC2CCC(=O)OC2CC1", "O=C1OC2CC3CC3CCCCC2C1=C", "C1CC2OC2CCC2=C(C1)COC2=O",
        "C1CCC2OC2CCc2ccccc2OCC1", "C1CCC2C(C1)CCC1CCCCC1CCC1OC21", "CC1CCC2C(CC3(C)OC3CCC2=C)OC1=O"),
    "seven-membered-rings-between-small-rings": (
        "C1CC2CCC3CC3C2CC2CCCC12", "C1CC2C(CC3OC3C2)CC2CCOC12", "C1CC2CC2C2CCC(C)CC2C1", "C1Cc2ccccc2-c2cc3OCOc3cc2C1"),
}
BRIDGED = {
    "raised-bonding-numbers-in-bridged-systems": (
        "O=S1OCC2C(CO1)C1C=CC2O1", "O=P1(O)OC2C3CCC(C3)C2O1", "O=S1(=O)C=CC2C3CCC(C3)C12", "CP1(=O)CC2C3C=CC(C3)C2C1",
        "O=S1(=O)NCC2C3CCC(O3)C2C1C", "O=S1CCC2C1C1CCC2C1", "CC1CC2C(CS1(=O)=O)C1CC2c2ccccc12", "OP1(=O)OCC2C(CO1)C1C=CC2C1",
        "CC1OS(=O)(=O)C2C1C1CCC2CC1"),
    "bridged-fused-components-of-spiro-systems": (
        "C1CC2CC1C1C2OC2(CCCCC2)O1", "CC1(C)C2CCC1(C)C1OC3(CCCC3)OC21", "O=C1OC2CC3CC1C2C31CCCC1", "C1CCC2(CC1)CC1C3CCC(CC3)C1O2",
        "CC1OC23CCC(O2)C2(CCCC2)CC3C1=O", "C1CC2CCC1C1OC3(OC21)C1CCC3CC1", "O=S1(=O)CC2C3CCC(C3)C2C12CCCC2",
        "O=C1N(C)C(=O)C12C1CCC2c2ccccc21", "C1CCC2(C1)CC1C3C=CC(CC3)C1C2"),
}
ARMS = {
    "ethers-around-a-heterocycle": (
        "COc1cc2c(c(OC)c1OC)-c1c(cc3c(c1OC)OCO3)CC(C)C(C)C2", "COc1cc2c(c(OC)c1OC)-c1ccccc1CC(OC)CO2"),
    "one-hydroxy-group-on-the-ring-and-on-each-arm": (
        "C=C1CC2OC(C(C)(C)O)CC23OC3C1O", "CC(CO)=CC=C1CC2OC(C(C)(C)O)CC23OC3C1O", "OCCC1CC2OCOC2C(O)C1CCO"),
    "acid-derivatives-beside-a-charged-ring": (
        "Cc1cc(C)n2c1C=C1C=CC(CCC(=O)O)=[N+]1[B-]2(F)F", "Cc1cc(C)n2c1C=C1C(C)=C(CCC(N)=O)C(C)=[N+]1[B-]2(F)F",
        "CC(=O)OCC1=CC=C2C=C3C=CC=[N+]3[B-](F)(F)N12", "Cc1cc(C)n2c1C(c1ccc(C#N)cc1)=C1C=CC=[N+]1[B-]2(F)F"),
}
FAMILIES = {**FUSED, **BRIDGED, **ARMS}


@pytest.mark.parametrize("structures", [pytest.param(rows, id=name) for name, rows in FAMILIES.items()])
def test_fusion_names_round_trip(naming, assert_graphs, structures):
    names = naming.names(structures)
    assert not [name for name in names if not name or re.search(r"[a-z]cyclo\[(?!2\.2\.1\])", name)]
    assert_graphs(structures, names, raw_only=True)


# Rings that no reader accepts as components are compared with their configured or substituted forms.
@pytest.mark.parametrize("structures", (
    ("C1CC2OC1C1C2OC2(CCNCC2)O1", "C1CCC2(CC1)NC1C3CC4CC1C2C(C4)C3", "CC1CC2CCC1C1CC3(CC21)OCCS3",
     "O=C1NC2(CC3C4CCC(O4)C3C2)c2ccccc12"),
    ("CC1=CCCC2(C)OC2C2OC(=O)C(=C)C2CC1", "c1ccc2c(c1)CCc1ccccc1CCc1ccccc12"),
    ("O=C1OC(C)CC=CC(=O)C(O)C(O)CC2OC2c2cc(O)cc(O)c12",
     "O=C1c2cc(C)ccc2C(=O)c2ccc3OC(=O)CC(C)(O)CC4=C(C(=O)c5ccccc5C4=O)c3c12"),
))
def test_systems_beyond_the_reader_have_fusion_names(naming, structures):
    assert not [name for name in naming.names(structures) if not name or "cyclo[" in name]


@pytest.mark.parametrize("structure", (
    "C1CCC2CC3CCC4CCCC(C1)C4C32", "[H]C12CCCN3CN4CCCCC4C4(CN5CCCCC5C(C1)C4)C32", "C1CC2CC3CCC4CCCC(C1)C4C3C2"))
def test_von_baeyer_main_ring_is_the_largest(naming, structure):
    """P-23.2.1: the main ring holds as many skeletal atoms as possible."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(structure)
    near = {atom.GetIdx(): [n.GetIdx() for n in atom.GetNeighbors()] for atom in mol.GetAtoms()}

    def longest(path):
        here = len(path) if len(path) > 2 and path[0] in near[path[-1]] else 0
        return max([here, *(longest((*path, i)) for i in near[path[-1]] if i > path[0] and i not in path)])

    name, = naming.names((structure,))
    cited = re.search(r"cyclo\[(\d+)\.(\d+)\.", name)
    assert name and (cited is None or int(cited[1]) + int(cited[2]) + 2 == max(longest((i,)) for i in near))


def test_component_words_end_no_name(naming):
    """P-25.3.2.1.1: a ring with fewer than six members is an attached component only."""
    assert not [name for name in naming.names(("C1CC2CCCC3CCC4CC1C234", "C1CC2C3CCCC3C2C1"))
                if not name or re.search(r"cyclo(?:prop|but|pent)a$", name)]


def test_two_amine_groups_keep_the_chain(naming):
    """P-44.1.1: an amine nitrogen between a ring and a chain counts for both."""
    names = naming.names(("NCCNc1cccc2ccccc12", "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "NCCc1cc(CCN)c(N)c2ccccc12"))
    assert [name.endswith("diamine") for name in names] == [True, True, False]


def test_four_equal_systems_around_an_octagon_are_a_parent_component(naming):
    """P-25.1.2.4, P-25.1.2.5: these systems are no fused cyclooctane."""
    four = "c1ccc2cc3c(cc2c1)c1cc2ccccc2cc1c1cc2ccccc2cc1c1cc2ccccc2cc31"
    for name in naming.names((four, "Cc1ccc2c(c1)c1ccccc1c1ccccc1c1ccccc21", "C1CCC2C(C1)C1CCCCC1C1CCCCC1C1CCCCC21")):
        assert name and "cyclo" not in name
