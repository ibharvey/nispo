"""Chains of four or more rings are phanes (P-52.2.5.1 (2), P-52.2.5.3), whatever else the molecule carries.

The structures were drawn for these tests. The name oracle does not read composite locants of linear phanes, so
that isomers are compared with each other; the only thing read from a name is whether it is a phane name at all.
"""

import re

import pytest

SATURATED = (
    "C1CCOC(OC2CCOC(OC3CCOC(OC4CCOCC4)C3)C2)C1",
    "C1CCNC(CC2CCCN(CC3CCCC(CN4CCCC4)C3)C2)C1",
    "OC1CCCCC1OC1CCC(OC2CCC(SC3CCCCC3)CC2)CC1",
    "OCC1OC(OC2CCOC(CO)C2OC2CC(O)C(OC3CCCOC3)CO2)CC(O)C1",
    "N#CC1CCC(NC2CCC(NC3CCC(NC4CCCCC4)CC3)CC2)CC1",
)
CONFIGURED = (
    "O[C@@H]1CCO[C@@H](O[C@H]2CCO[C@@H](O[C@H]3CCO[C@H](O[C@@H]4CCOC4)C3)C2)C1",
    "C[C@H]1O[C@@H](O[C@H]2CC[C@@H](O[C@H]3CC[C@H](Oc4ccccc4)CC3)OC2)C[C@@H](O)[C@@H]1O",
    "OC(=O)[C@H]1CC[C@@H](O[C@@H]2CCO[C@H](OC3CCCCC3)C2)O[C@@H]1OC1CCOC1",
)
WITH_SUFFIXES = (
    "OC(=O)c1cccc(Oc2cccc(OC3CCCC(OC4CCCOC4)C3)c2)c1",
    "OC(=O)C1CC(OC2CCCC(OC3CCCCC3)C2)CC(OC2CCCC(C(O)=O)C2)C1",
    "NC(=O)c1ccc(CCc2ccc(CCc3ccc(CCc4ccccc4)cc3)cc2)cc1",
    "O=C(c1ccccc1)N1CCCC(CCc2cccc(CC3CCCCN3)c2)C1",
    "OS(=O)(=O)C1CCCC(OC2CCCC(OC3CCCC(OC4CCCCC4)C3)C2)C1",
)
CHAIN = "c1cccc(Oc2cccc(Oc3cccc(Oc4ccccc4)c3)c2)c1"
ACID_ARMS = ("OC(=O)C", "OC(=O)COC(=O)", "OC(=O)CNC(=O)", "OC(=O)CS(=O)(=O)", "OC(=O)CNS(=O)(=O)", "OC(=O)CO",
             "OP(O)(=O)C", "CC(=O)N", "CC(=O)O", "OCCC", "CNCC", "CCOC(=O)C", "COC(=O)", "CC(C)OS(=O)(=O)")
SULFONES = (
    "O=S(=O)(c1ccccc1)c1cccc(S(=O)(=O)c2cccc(S(=O)(=O)c3ccccc3)c2)c1",
    "O=S(=O)(C1CCOC1)C1CCC(S(=O)(=O)C2CCCC(S(=O)(=O)C3CCSC3)C2)CC1",
    "O=S(c1ccccc1)c1cccc(S(=O)c2cccc(S(=O)c3ccccc3)c2)c1",
)
POLYCYCLIC_UNITS = (
    "C1CC2(CCC1OC1CCC3(CC1)CC(OC1CCC4(CC1)CC(Oc1ccccc1)C4)C3)CCC2",
    "C1CC2CCC1C(OC1CC3CCC1CC3)C2OC1CC2CCC1C(OC1CC3CCC1CC3)C2",
    "c1ccc(OC2CC3CCC2(COC2CC4CCC2(OC5CCOC5)O4)O3)cc1",
)
NOT_PHANES = (
    "c1ccc(Oc2cccc(Oc3ccccc3)c2)cc1",                                        # three rings
    "c1ccc(-c2cccc(-c3cccc(-c4ccccc4)c3)c2)cc1",                             # four nodes
    "N[C@@H](Cc1ccccc1)C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](Cc1ccccc1)C(O)=O",  # P-103
)

pytestmark = pytest.mark.full_only


def is_phane(name):
    return bool(name) and re.search(r"phane?(?:-|$|\W)|phan-", name) is not None


@pytest.mark.parametrize("family", [SATURATED, CONFIGURED, WITH_SUFFIXES, SULFONES, POLYCYCLIC_UNITS],
                         ids=["saturated", "configured", "suffixes", "sulfones", "polycyclic"])
def test_ring_chains_are_phanes(naming, family):
    names = {smiles: naming.name(smiles) for smiles in family}
    assert all(map(is_phane, names.values())), names


@pytest.mark.parametrize("arm", ACID_ARMS)
def test_a_phane_carries_or_becomes_every_arm(naming, arm):
    name = naming.name(arm + CHAIN)
    assert is_phane(name), name


@pytest.mark.parametrize("arm", ["OC", "CNC", "O=CC", "ON=C", "SC", "OC(=O)C", "CC(=O)C"])
def test_a_long_prefix_does_not_cost_the_principal_group_its_suffix(naming, arm):
    decalins = "C1C[C@H]2CCC[C@@H](CC3CCC4CCCCC4C3)[C@@H]2[C@H](CC2CCCC(CC3CCCC4CCCCC34)C2)[C@H]1Cl"
    name = naming.name(arm + decalins)
    assert is_phane(name) and re.search(r"[)\]}](?:-N-[a-z]+)?[a-z]+(?:-\d-[a-z]+| acid)?$", name), name


def test_other_molecules_are_not_phanes(naming):
    names = {smiles: naming.name(smiles) for smiles in NOT_PHANES}
    assert all(name and not is_phane(name) for name in names.values()), names


@pytest.mark.parametrize("smiles", [*SATURATED, *CONFIGURED, *WITH_SUFFIXES[:3], *POLYCYCLIC_UNITS])
def test_the_name_does_not_depend_on_the_atom_order(smiles):
    from rdkit import Chem

    from nispo import smiles_to_iupac

    mol = Chem.MolFromSmiles(smiles)
    orders = [list(range(mol.GetNumAtoms()))[::step] for step in (1, -1)]
    texts = [Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False) for order in orders]
    names = {smiles_to_iupac(text, mode="full") for text in (smiles, *texts)}
    assert len(names) == 1 and None not in names, names


def test_every_unit_of_a_long_chain_is_named_in_time(naming):
    unit = "O[C@H]{0}CO[C@@H]({1})[C@H](O)[C@H]{0}O"
    smiles = "C1CCCCC1"
    for ring in range(2, 14):
        smiles = unit.format(f"%{ring + 10}", smiles)
    name = naming.name(smiles)
    assert is_phane(name), name


@pytest.mark.parametrize("linker", ["O", "S", "NC", "CO"])
def test_isomers_of_a_ring_chain_have_different_names(naming, linker):
    """Neither a place of attachment nor a configuration may be lost."""
    outer = ("C1CCCOC1{}", "C1CCOCC1{}", "O1CC[C@H](C)C[C@H]1{}", "O1CC[C@H](C)C[C@@H]1{}")
    inner = ("C7CCCC({})C7", "C7CCC({})CC7", "[C@H]7CCC[C@@H]({})C7", "[C@@H]7CCC[C@@H]({})C7", "c7cccc({})c7")
    end = "C8COC(OC9CCCC(O)C9)C8"
    isomers = [first.format(linker + ring.format(linker + end)) for first in outer for ring in inner]
    names = [naming.name(smiles) for smiles in isomers]
    assert all(map(is_phane, names)), names
    assert len(set(names)) == len(isomers), sorted(names)
