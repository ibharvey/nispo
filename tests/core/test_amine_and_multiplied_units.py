"""Round trips of hydroxylamines, sole ring substituents and configured multiplied units and alkylidene branches.

All structures were drawn for these tests.
"""

import pytest
from rdkit import Chem


def _with_reordering(structures):
    inputs = []
    for smiles in structures:
        mol = Chem.MolFromSmiles(smiles)
        reordered = Chem.RenumberAtoms(mol, tuple(reversed(range(mol.GetNumAtoms()))))
        inputs += [smiles, Chem.MolToSmiles(reordered, canonical=False)]
    return inputs


@pytest.mark.current_only
@pytest.mark.parametrize("structures", [
    pytest.param((
        "ONC1CCOCC1", "ONC1CC2CCC1C2", "ONc1cccnc1", "ON(C1CC1)C1CCCCC1", "ONC1CCC(NO)CC1", "ONC1CCC(O)CC1",
        "ONC1CCC(CC1)C(=O)O", "CONC1CCCCC1", "C1CCCCCCC1ONC", "ONN1CCCCC1", "ONCC1CCCCC1",
    ), id="hydroxylamines"),
    pytest.param((
        "C1OC1c1ccc2cccnc2c1", "C1NC1c1ccc(F)cc1", "C1OC1CN=[N+]=[N-]", "C1SC1c1ccc(Cl)cc1", "CC1OC1c1ccccc1",
        "C1COC1c1ccccc1", "C1OC1CCC1CO1",
    ), id="sole-ring-substituents"),
    pytest.param((
        "C(/C=C/c1ccc(F)cc1)c1ccc(F)cc1", "OC(=O)[C@@H](C)c1ccc(cc1)Oc1ccc(cc1)[C@H](C)C(=O)O",
        "OC(=O)[C@@H](C)c1ccc(cc1)Oc1ccc(cc1)[C@@H](C)C(=O)O", "Oc1ccc(cc1)/C(C)=C(/C)c1ccc(O)cc1",
        "O(C1=CCCC[C@@H]1C)C1=CCCC[C@@H]1C",
    ), id="configured-units"),
    pytest.param((
        "c1ccccc1C(F)(c1ccccc1)c1ccc(Br)cc1", "c1ccccc1C(Cl)(c1ccccc1)OC", "Oc1ccc(cc1)C(c1ccc(O)cc1)c1ccccc1O",
        "Fc1ccc(cc1)Cc1cc(Cc2ccc(F)cc2)cc(Cc2ccccc2)c1", "c1ccccc1/C(Cl)=C(/c1ccccc1)c1ccc(Br)cc1",
        "OC(=O)CC(CC(=O)O)CC(=O)O", "OC(C)C(C(C)O)C(C)O",
    ), id="further-rings-on-the-linker"),
    pytest.param((
        "CCCCC(=C/C)/CCC(=O)O", "CCCCC(=C/Cl)/CCCO", "CCCCC(=C/C)/CCCN", "CCCCC(=C/C)/CCCCC", "CCCCC(=NC)CC(=C/C)/CCCC",
        "CCCCC(=C/[C@H](C)Cl)/CCC(=O)O", "CCCCC(=C/c1ccccc1)/COC(=O)CC", "OC(=O)/C(=C/c1ccco1)CCC",
        "CCCCC(=C/Br)/C(=C/Br)/CCCC", "CCC/C(=C\\C)[C@@H](C)CC(=O)O",
    ), id="configured-alkylidene-branches"),
    pytest.param((
        "CCCCC(=C/C)/CCC(=O)Cl", "C/C=C/CCCB(O)O", "OB(O)[C@H]1CCCN1C(C)=O", "C[Si](C)(C)/C=C/B(O)O",
        "CP(=O)(O[C@@H](C)C(C)(C)C)F",
    ), id="configured-acid-derivatives"),
    pytest.param((
        "CCCCC(=C/C)/CCOO", "CCCCC(=C/C)/CCSS", "CCCCC(=C\\C)/CC(=O)OO", "OOC(=O)c1ccc(CC=C)cc1",
        "OOC(=O)c1ccc(/C=C/C)cc1", "CCCC(CC=C)CC(=O)OO", "OOC(=O)C1CC=CCC1C",
    ), id="peroxols-and-peroxy-acids"),
    pytest.param((
        "CC/C(C)=N/NC(C)=O", "C/C=N/NC(C)=O", "CC(C)C=NNC(C)=O", "C/C=C/C(C)=N/NC(C)=O", "C[C@H](Cl)/C(C)=N/NC(C)=O",
        "C1CCC(=NNC(C)=O)CC1", "CC(=NNC(C)=O)C(C)=O",
    ), id="alkylidene-hydrazides"),
])
def test_names_keep_the_structure(naming, assert_graphs, structures):
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
