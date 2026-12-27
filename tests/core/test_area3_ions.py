"""Ions, zwitterions, nitronic acids and labelled ions keep every charge, centre and nuclide (P-61, P-72 to P-74, P-82)."""
import re

import pytest


FAMILIES = {
    "spiro-ring-cations": (
        "C[N+]1(C)CCC2(CC1)OCc1ccccc12", "C1CC[NH2+]C2(C1)CCc1ccccc1O2", "CC1(C)CC2(CC(C)(C)[NH2+]1)OCCO2",
        "OC1CCC2(CC1)[NH2+]CCc1c2[nH]c2ccccc12", "C1CCC2(CC1)C[N+]1(CCCC1)C2",
        "C[C@@H]1CC[C@@]2([NH2+]C1)O[C@H]1C[C@H]3[C@@H]4CCC5CC(O)CCC5(C)[C@H]4CC[C@]3(C)[C@H]1[C@@H]2C"),
    "ring-systems-with-ium-and-ide": (
        "C[n+]1ccc2c([n-]c3ccccc32)c1", "C1C[n+]2ccc3c([n-]c4ccccc43)c2CC1C(=O)OC", "C1C[n+]2ccc3c([n-]c4ccccc43)c2CC1CO",
        "[n-]1c2ccccc2c2cc[nH+]cc12", "c1ccc2[n-][n+]3ccccc3c2c1",
        "C[n+]1ccc(-c2nnn[n-]2)cc1", "C[n+]1c[n-]cc1C(=O)O"),
    "olates-of-ring-cations": (
        "C[n+]1cc([O-])c2ccccc2c1", "[O-]c1ccc2cc[n+]3ccccc3c2c1", "[O-]C1CC[N+]2(CC1)CCOCC2",
        "c1ccc(-[n+]2cc([O-])on2)cc1", "[S-]c1n(C)nc[n+]1C", "C[n+]1cccc([O-])c1"),
    "aci-nitro-compounds": (
        "CC=[N+]([O-])O", "O=C(O)CC=[N+]([O-])O", "O=C(O)C1CCC(=[N+]([O-])O)CC1", "OC(=O)c1ccccc1C=[N+]([O-])O",
        "CP(=O)(O)CC=[N+]([O-])O", "COC(=O)CC=[N+]([O-])O", "OCC=[N+]([O-])O", "CC(C)=[N+]([O-])[O-]",
        "O=C([O-])CC=[N+]([O-])O", "CC=[N+]([O-])OC"),
    "pyrylium-ions": (
        "O=C([O-])c1cc(C)[o+]c(C)c1", "O=C([O-])CCc1cc[o+]cc1", "O=C([O-])CCc1cc(C)[s+]c(C)c1",
        "O=C([O-])c1ccc2[o+]c(-c3ccccc3)ccc2c1", "[O-]c1ccc2cc(O)c(-c3ccc(O)c(O)c3)[o+]c2c1"),
    "diazo-anions": (
        "[N-]=[N+]=CC(=O)[O-]", "[N-]=[N+]=C(CC(=O)[O-])C(=O)OC", "COC1=CC=C(C(=O)[O-])C(=O)C1=[N+]=[N-]"),
    "iminium-ions-with-anions": (
        "[NH2+]=C1N(C)C=CN1CC(=O)[O-]", "[NH2+]=C1C=CC=CN1CC(=O)[O-]", "[O-]c1ccccc1C=[NH+]c1ccccc1",
        "NC(N)=[NH+]CCCC([NH3+])C(=O)[O-]"),
}
LABELLED = ("CC(=O)[N-][13C@@H]([13CH2][13C](=O)O)[13C](=O)O", "CC(=O)[N-]C([2H])([2H])C([2H])([2H])[2H]",
            "N[13C@@H](Cc1ccc([O-])c[13cH]1)C(=O)O", "[13CH3]OCC(O[13CH3])CO[13CH3]")
# Constructions for which no charged name is written; none at all is the correct answer.
UNNAMED = ("O=C([N-]C)[N-]C", "N/C(=[NH+]/O)c1ccccc1", "CC1(C)CCCC(C)(C)[NH+]1[O]")
ION = re.compile(r"ium|ide\b|ate\b|olate|ato|oxid|azanid|ylidene")


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_charged_structures_round_trip(assert_roundtrips, family):
    assert_roundtrips(FAMILIES[family])


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_names_of_ions_state_a_charge(naming, family):
    from rdkit import Chem

    from nispo.charge_words import drops_charge
    for structure, name in zip(FAMILIES[family], naming.names(FAMILIES[family])):
        assert name and not drops_charge(Chem.MolFromSmiles(structure), name), (structure, name)


def test_charge_guard_reads_the_words_of_the_name():
    """P-72, P-73: a name without any ionic word is refused for an ion, not for a neutral compound."""
    from rdkit import Chem

    from nispo.charge_words import drops_charge
    cation, neutral = map(Chem.MolFromSmiles, ("C1CC[NH2+]CC1", "C1CCNCC1"))
    assert drops_charge(cation, "piperidine") and not drops_charge(cation, "piperidin-1-ium")
    assert not drops_charge(neutral, "piperidine")


def test_nuclide_guard_counts_labelled_atoms():
    """P-82.2: a multiplied group states its label once for each copy."""
    from rdkit import Chem

    from nispo.charge_words import drops_isotope
    two = Chem.MolFromSmiles("[13CH3]c1ccc([13CH3])cc1")
    assert drops_isotope(two, "1-(13C)methyl-4-methylbenzene") and not drops_isotope(two, "1,4-di[(13C)methyl]benzene")
    assert not drops_isotope(Chem.MolFromSmiles("Cc1ccccc1"), "toluene")


@pytest.mark.full_only
def test_labelled_ions_keep_every_nuclide(naming):
    from rdkit import Chem

    from nispo.charge_words import drops_isotope
    for structure, name in zip(LABELLED, naming.names(LABELLED)):
        assert not name or not drops_isotope(Chem.MolFromSmiles(structure), name), (structure, name)


@pytest.mark.full_only
def test_labelled_methylidene_group_keeps_its_double_bond(assert_graphs, naming):
    """P-32.1.1 and P-82.2.1: =C(2H)2 is a methylidene prefix."""
    structures = ("[2H]C([2H])=C1CCCC(O)C1", "[2H]C([2H])=C(C=C)CCC=C(C)C", "[3H]C([3H])=C1CCOCC1")
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
def test_ions_without_a_construction_get_no_neutral_name(naming):
    for structure, name in zip(UNNAMED, naming.names(UNNAMED)):
        assert not name or ION.search(name), (structure, name)


@pytest.mark.full_only
def test_nitronic_acids_rank_below_carboxylic_acids(naming):
    """P-61.5.3 and P-41: the acid suffix stays, the nitronic group is a prefix."""
    names = naming.names(("O=C(O)CC=[N+]([O-])O", "O=C(O)C1CCC(=[N+]([O-])O)CC1", "OC(=O)c1ccccc1C=[N+]([O-])O"))
    assert all(name.endswith("acid") and "azanylidene" in name for name in names), names


@pytest.mark.full_only
def test_ylidene_cations_on_a_ring_keep_its_added_hydrogen(naming):
    """P-31.1.4.3.4, P-73.6: the ring of the cationic prefix cites the hydrogen that =N(+) needs."""
    for name in naming.names(("C[NH+]=C1C=CC=CN1CC(=O)[O-]", "[NH2+]=C1SC=CN1CCC(=O)[O-]",
                              "[NH2+]=C1C=CC=CN1Cc1ccc(C(=O)[O-])cc1", "C[N+](C)=C1C=CN(CC(=O)[O-])C=C1")):
        assert re.search(r"\(\d+H\)-yl", name) and re.search(r"iumylidene", name) and name.endswith("ate"), name


def test_ions_with_a_name_of_their_own_keep_it(naming):
    """P-65.2.2: cyanate and its analogues state the charge, though 'cyanato' and 'isocyanate' are neutral words."""
    names = naming.names(("N#C[O-]", "N#C[S-]", "N#C[Se-]"))
    assert all(name.endswith("cyanate") for name in names), names
