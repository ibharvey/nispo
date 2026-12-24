"""Round trips and order independence of modified carbon acids and esters.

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
        "CCC(C)C(=N)O", "ClCCC(=N)OC", "CC(CC(=O)OO)c1ccccc1", "O=C(OO)C1CCCC1C",
        "CCCC(=N)NC", "NN=C(N)CC1CCCCC1", "CSC(=S)c1ccc(Cl)cc1",
    ), id="modified-acids"),
    pytest.param((
        "O=C(O)c1cccc(CC(=O)OO)c1", "O=C(O)CCC(=O)c1ccc(C(=O)O)s1", "O=C(O)CCN(CC)c1ccc(C(=O)O)cc1",
        "O=C(O)CC(=O)NCCCCC(=O)O", "O=C(O)CC(F)Cc1cccc(C(=O)O)c1", "CC(=S)Nc1ccc(C(=O)O)cc1",
    ), id="modified-acid-prefixes"),
    pytest.param((
        "CNC(=O)OC(=O)OC(=O)NC", "NC(=O)OC(=O)NCCC", "CCNC(=S)NC(=O)NCC", "O=C(I)OC(=O)Br",
        "NNC(=O)OC(=O)OC(=O)NN",
    ), id="polycarbonic-acids"),
    pytest.param((
        "CCOC(=O)CC(=O)OCCCOC(=O)CC(=O)OCC", "CC(=O)OCCCOC(=O)CCCC(=O)OC",
        "CCC(=O)OCCc1cccc(OC(=O)CC)c1", "CC(=O)OCC1CCC(COC(=O)CCC)CC1",
        "CC(=O)OCCOCCOC(=O)CC",
    ), id="polyesters"),
])
def test_modified_acids_survive_naming(naming, assert_graphs, structures):
    if naming.mode != "full":
        pytest.skip("P-65/P-66 related-acid names are a comprehensive-mode contract")
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    # Both atom orders of one structure must lead to one name.
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)


@pytest.mark.current_only
def test_mixed_polyol_esters_do_not_depend_on_atom_order(naming):
    """P-65.6.3.3.3.2 cites located anions, which the oracle cannot read."""
    if naming.mode != "full":
        pytest.skip("P-65.6.3.3 is a comprehensive-mode contract")
    names = naming.names(_with_reordering((
        "CC(=O)OCC(COC(=O)CCC)OC(C)=O", "CC(=O)OCC(CC)OC(=O)c1ccccc1", "O=C(OCC(C)OC(=O)C(F)F)CC",
    )))
    assert all(names)
    assert names[::2] == names[1::2]
    assert len(set(names)) == 3


@pytest.mark.current_only
@pytest.mark.parametrize("structures", [
    pytest.param((
        "CCCCNC(=O)NN", "CCC(C)=NNC(=S)NC", "CN(N)C(=O)NN", "CCCOC(=N)NC", "CSC(=NCC)N(C)C",
        "CCNC(=O)NNC(=O)N", "NNC(=N)NCC", "NC(=O)NNc1ccc(F)cc1",
    ), id="carbonic-hydrazine-and-imide"),
    pytest.param((
        "CC1CCC2C(C1)C(=O)NC2=O", "O=C1OC(=O)C2CC(c3ccccc3)CCC12", "CCN1C(=O)C2CCCCC2C1=O", "O=C1C=CC2CCCCC2C1",
    ), id="saturated-hydro-prefixes"),
    pytest.param((
        "Oc1cccc(C=Cc2ccccc2)c1", "CC(C)CC=C1CCCC1", "CCC(C)=Nc1cccc(O)c1", "OC1CCCC(N=Cc2ccccc2)C1",
        "NC(=O)c1cccc(C#Cc2ccccc2)c1",
    ), id="unsaturated-prefixes"),
])
def test_nitrogen_derivatives_and_prefixes_survive_naming(naming, assert_graphs, structures):
    if naming.mode != "full":
        pytest.skip("P-66/P-31.1.4 presentation is a comprehensive-mode contract")
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
