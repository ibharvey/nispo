"""Round trips of functional classes and ions named from a related compound.

All structures were drawn for these tests. The oracle reads every name back;
the wording of a name is not asserted.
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
        "Cc1cc([N+]#N)ccc1C(=O)O", "N#[N+]c1cc(OC)ccc1Br", "N#[N+]c1ccc(C(=O)NC)cc1",
        "[O-]C(=O)c1cc([N+]#N)ccc1Cl", "[O-]S(=O)(=O)c1ccc2cc([N+]#N)ccc2c1",
    ), id="diazonium-ions"),
    pytest.param((
        "CC[N+]([O-])=C1CCCC1", "C[N+]([O-])=C1CCOCC1", "CC(C)[N+]([O-])=Cc1ccc(Cl)cc1",
    ), id="imine-oxides"),
    pytest.param((
        "c1ccc2c(c1)C[P+]1(CCCC1)C2", "c1ccc2c(c1)CC[P+]12CCCCC1", "C1CCCC[AsH2-]12CCCC2",
        "[N+2]C(=O)CC(C)C", "CC1=Cc2ccccc2[I+]1", "OOC(=O)c1cc[n+](CC)cc1", "C[NH2+][Si](C)(C)[NH2+]C",
    ), id="lambda-ring-and-nitrogen-ions", marks=pytest.mark.full_only),
    pytest.param((
        "[15N](c1ccc(Cl)cc1)=Nc1ccc(OC)cc1", "CC([15N]=[15N]C)C", "[O-][N+](c1ccc(C)cc1)=[15N]c1ccccc1",
        "COc1ccc(N=Nc2cccc(N=Nc3ccccc3)c2)cc1",
    ), id="diazenes"),
    pytest.param((
        "NOC(=O)C1CCCC1", "CC(C)N(C)ON", "ON=C([N+](=O)[O-])CC(C)C", "CCNN(C)S(=O)CC", "CC(C)CS(=O)NO",
        "CCCCN(N=O)C(=N)N[N+](=O)[O-]", "CCC=NNN=O",
    ), id="hydroxylamines-and-nitroso-compounds"),
    pytest.param((
        "CC(=S)CC1CCC(CC(C)=O)CC1", "O=C(c1ccccc1)CCC(=S)C", "S=S1OCCC1CC", "O=C1SC(=S)c2c(Cl)cccc12",
        "OC(=O)CCSC(=O)SS", "N#CC1CCSC1=S",
    ), id="thiones"),
    pytest.param((
        "OS(=O)(=O)CC(C)OCCCCS(=O)(=O)O", "OC(=O)CCS(=S)(=S)S", "CC(C)=NS(=O)(=O)c1ccc(C)cc1",
        "CCS(=O)(=O)N=C(C)CC(=O)O", "OC(=O)c1ccc([Se](=O)C)cc1", "CS(=O)OS(=O)OCCC(=O)O",
    ), id="sulfur-and-selenium-acids"),
    pytest.param((
        "CCOC(=O)c1cccc(Cc2cccc(C(=O)OC)c2)c1", "COC(=O)c1ccc(OCCOc2ccc(C(=O)OCC)cc2)cc1",
        "CCOC(=O)COCCC(=O)OC", "COC(=O)c1cc(Br)c(Oc2ccc(C(=O)OC)cc2)cc1",
        "CC(=O)SC(=O)CCCc1ccccc1C(=O)O", "OC(=O)OC(=O)OC(=O)CC",
    ), id="esters-and-mixed-acids"),
    pytest.param((
        "CCOI1OC(=O)c2ccccc12", "CC1=Cc2ccccc2I1c1ccccc1", "CC[Si](N=C=O)(N=C=O)N=C=O",
        "[SiH2]1CCCCCC(O)CCCCCC1", "CB(C)NCCCNB(C)C", "N#CC(=O)c1cccc(C(=O)N=C=O)c1",
    ), id="iodine-silicon-boron", marks=pytest.mark.full_only),
    pytest.param((
        "NNC(=O)c1ccc2cc(C(=O)NNC)ccc2c1", "CCC(=NNC(=O)c1cccc2ccccc12)C", "Clc1ccc(Nc2ccc(Cl)cc2)cc1",
        "OC(=O)c1cccc(NC(=O)c2ccc(C(=O)Nc3cccc(C(=O)O)c3)cc2)c1", "CC(CC(=O)OC)=NC1CC1", "NC(=O)NBr",
    ), id="nitrogen-classes"),
])
def test_related_compound_names_survive_naming(naming, assert_graphs, structures):
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
