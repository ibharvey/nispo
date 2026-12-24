"""Round trips and order independence where several acids compete (P-42).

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
        "CC(OP(=O)(O)O)P(=O)(O)O", "O=[As](O)(O)c1ccc(OS(=O)(=O)O)c(C)c1",
        "CCOP(=O)(O)CCOP(=O)(O)O", "C[N+](O)([O-])CCP(=O)(O)O",
        "O=P(O)(O)CC(OP(=O)(O)O)CP(=O)(O)O", "OB(O)c1cccc(OP(=O)(O)O)c1",
    ), id="acids-with-an-organyl-centre"),
    pytest.param((
        "O=P(O)(O)OCCCOS(=O)(=O)O", "OB(O)OCCOS(=O)(=O)O", "O=S(O)OCCOP(=O)(O)O",
        "O=[Se](=O)(O)OCCOS(=O)(=O)O", "O=P(O)(O)Oc1ccc2cc(OS(=O)(=O)O)ccc2c1",
        "O[Si](O)(O)OCCCO[As](=O)(O)O", "O=C(O)OCCOP(=O)(O)O",
        "N[C@@H](COP(=O)(O)O)COS(=O)(=O)O",
    ), id="acids-present-as-esters"),
    pytest.param((
        "O=[N+]([O-])OCCCOS(=O)(=O)O", "O=Cl(=O)(=O)OCCCON=O", "O=Br(=O)OCCOCl(=O)=O",
        "CC(=O)OCC(OC(C)=O)COP(=O)(O)O", "CCOP(=O)(OCC)OCCOS(=O)(=O)O",
    ), id="acids-beside-full-esters"),
    pytest.param((
        "O=P(O)(O)OCOP(=O)(O)O", "OS(=O)(=O)OCCOS(=O)(=O)O", "OB(O)Oc1cccc(OB(O)O)c1",
        "O=[N+]([O-])OCC(CO[N+](=O)[O-])(CO[N+](=O)[O-])CO[N+](=O)[O-]",
        "O=NOCC(CO[N+](=O)[O-])O[N+](=O)[O-]", "O=C(O)OCCOC(=O)O",
    ), id="one-acid-several-times"),
    pytest.param((
        "CCOS(=O)O", "CCO[As](=O)(O)O", "CCOC(=O)O", "CCOP(=O)(O)OP(=O)(O)O",
        "O[N+](O)([O-])c1ccccc1",
    ), id="single-acids"),
])
def test_competing_acids_survive_naming(naming, assert_graphs, structures):
    if naming.mode != "full":
        pytest.skip("P-42 acid selection is a comprehensive-mode contract")
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    # Both atom orders of one structure must lead to one name.
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
