"""Graph recovery for fused, bridged-fused, didehydro and phane ring parents.

The controls are independent ring graphs with varied hydrogenation, hetero
atoms, substituents and attachment positions. They check that a name leads
back to its graph, not which parent or spelling was chosen.
"""

import pytest
from rdkit import Chem


@pytest.mark.full_only
@pytest.mark.parametrize(
    "inputs",
    (
        pytest.param(
            ("Clc1ccc2c(c1)C1CCC2C1", "OC1CC2CC1c1ccccc21", "O=C(NC1CC2CC1c1ccccc21)c1ccccc1",
             "CC1(C)C2CCC1(C)c1ccccc21", "O=C1OC(=O)C2C1C1CCC2O1"),
            id="one-bridge-on-a-fused-system",
        ),
        pytest.param(
            ("C1CC2CCC1c1[nH]ncc21", "C1Oc2ccccc2C2CC1CN2", "C1C2CNCC1c1cc3nccnc3cc12",
             "C1CC2c3cccnc3C1c1ccccc21"),
            id="bridged-heterocycles",
        ),
        pytest.param(
            ("CN(C)CCC12CCC(c3ccccc31)c1ccccc12", "O=C1c2ccccc2C2C=CC1CC2",
             "FC1=C(F)C2(F)C3CC=CC3C1(F)C2(F)F"),
            id="bridgehead-and-bridge-substituents",
        ),
        pytest.param(
            ("O=C1NC2(CCOCC2)c2ccccc21", "CC(=O)N1CCC2(CC1)OCc1cc(F)ccc12",
             "CCn1cc2c(n1)C1(CCC1)CNC2=O"),
            id="spiro-with-a-mancude-component",
        ),
        pytest.param(
            ("C1CCNC(C1)c1ccccn1", "C1CC(c2cccc3c2CCCC3)c2ccccc2C1", "Cc1ccnc(C2CCCCN2)c1"),
            id="partly-hydrogenated-assemblies",
        ),
        pytest.param(
            ("O=c1[nH][se]c2ccc(F)cc12", "Cc1nc2ccccc2[te]1", "C1Cc2ccccc2C[Se]1"),
            id="heavier-chalcogen-benzo-heterocycles",
        ),
        pytest.param(
            ("CCOc1cccc2C#CC=Cc12", "Clc1ccc2c(c1)C#Cc1ccccc1CC2",
             "CN1Cc2ccccc2C#Cc2ccccc21", "C1#CC=CC=N1", "C1#CC=Cc2[nH]ccc21"),
            id="didehydro-ring-parents",
        ),
    ),
)
def test_ring_parent_names_recover_the_original_graph(naming, assert_graphs, inputs):
    names = naming.names(inputs)
    assert all(names)
    assert_graphs(inputs, names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize(
    "isomers",
    (
        pytest.param(
            ("C1CCc2ccc(cc2)C=CCc2ccc(cc2)C1", "C1=CCc2ccc(cc2)CCCc2ccc(cc2)C1",
             "C1CCc2ccc(cc2)CC=Cc2cccc(c2)C1"),
            id="chain-double-bond-positions",
        ),
        pytest.param(
            ("C1CC2=CC=C(C=C2)CCC2=CC=C1C=1C=CCCC21", "C1CC2=CC=C(C=C2)CCC2=CC=C1C=1CC=CCC21"),
            id="ring-hydrogenation-positions",
        ),
    ),
)
def test_unsaturated_phane_names_separate_isomers_and_ignore_atom_order(naming, isomers):
    names = naming.names(isomers)
    assert all(names)
    assert len(set(names)) == len(isomers)
    reordered = []
    for text in isomers:
        mol = Chem.MolFromSmiles(text)
        order = list(range(mol.GetNumAtoms()))[::-1]
        reordered.append(Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False))
    assert list(naming.names(tuple(reordered))) == list(names)
