"""Round trips and order independence of names built from identical units.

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
        "Fc1cccc(CC(C)c2cccc(F)c2)c1", "N#Cc1ccc(CC(C)Cc2ccc(C#N)cc2)cc1", "O=C1CCC(CC2CCC(=O)CC2)CC1",
        "c1cncc(CC(CC)c2cccnc2)c1", "CC(C)c1ccc(CC(C)c2ccc(C(C)C)cc2)cc1", "Oc1ccc(C(F)c2ccc(O)cc2)cc1",
    ), id="one-carbon-group-as-linker"),
    pytest.param((
        "Oc1cc(Cl)ccc1OCCCOc1ccc(Cl)cc1O", "NC(=O)c1ccc(OCCSCCOc2ccc(C(N)=O)cc2)cc1",
        "O=Cc1ccc(OCc2ccccc2COc2ccc(C=O)cc2)cc1", "OC(=O)c1ccc(CN(CC)Cc2ccc(C(=O)O)cc2)cc1",
        "NCCCSCCCN", "c1ccc(SCc2ccc(CSc3ccccc3)cc2)cc1", "OC(=O)c1ccc(CC(F)OC(F)Cc2ccc(C(=O)O)cc2)cc1",
    ), id="central-group-with-equal-arms"),
    pytest.param((
        "Clc1ccc(COc2cc(OCc3ccc(Cl)cc3)cc(OCc3ccc(Cl)cc3)c2)cc1", "OC(=O)CSc1cc(SCC(=O)O)cc(SCC(=O)O)c1",
    ), id="three-units"),
    pytest.param((
        # The ends differ, which leaves no room for multiplication here.
        "Oc1ccc(Oc2ccc(O)c(F)c2)cc1", "OC(=O)CCCOCC(=O)O",
    ), id="unequal-units"),
])
def test_identical_units_survive_naming(naming, assert_graphs, structures):
    if naming.mode != "full":
        pytest.skip("P-51.3 multiplicative names are a comprehensive-mode contract")
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
