"""Round trips of names read from a related acid, halide or ketone.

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
        "FC(F)CC(=S)[S-].[K+]", "CCCC(=S)[S-].[Na+]", "O=C(O)CC(=S)OCC", "CCCSC(=S)CC(=O)O",
        "CC(C)C(=O)S.CCN",
    ), id="thioic-anions"),
    pytest.param((
        "CCC(=O)SC(=O)CC(C)C",
        "CC(=O)OS(=O)(=O)c1ccc(C)cc1", "CC(=O)OC(=O)CCC(N)=O", "CCC(=S)SC(=S)CCC",
    ), id="anhydrides"),
    pytest.param((
        "CC[N+](C)([O-])CCC[N+](C)(CC)[O-]", "CN(C)c1ccc([N+](C)(C)[O-])cc1", "C[N+](C)([O-])CC(O)CN(CC)CC",
        "CNCCC[N+](C)(C)[O-]",
    ), id="amine-oxides"),
    pytest.param((
        "[N-]=[N+]=NCc1ccc(CN=[N+]=[N-])cc1", "S=C=NCC1CC1", "O=C=NCc1cccc(C)c1", "CC(C)N=C=S",
    ), id="pseudohalides"),
    pytest.param((
        "O[Se](=O)(=O)C1CCCC1", "O[Te](=O)c1ccc(C)cc1", "OON1CCC(C)CC1", "OCC[SeH]", "SCCC[SeH]",
        "CCC(=S)CCC(C)=S", "S=C(n1cccc1)n1cccc1", "O=C(c1ccsc1)c1ccccn1", "CC[Sn](CC)(Cl)Br", "CC[Ge](C)(Br)CCC",
    ), id="related-group-names"),
    pytest.param((
        "CP(C)CCC(=O)O", "CB(C)CCC(=O)OCC", "OC(=O)CCC(C)PO", "CC(C)S(=O)(=O)CCC(=O)O", "CN(C)NCCC(=O)O",
        "O=C(O)CN(N)c1ccccc1", "NNC(=O)N1CCCC(C)C1", "O=C(O)CC(C)=NNc1ccccc1", "O=C(O)C(=O)Oc1ccc(C(=O)O)cc1", "CC[Si](C)(C)OCCC(=O)O", "COC(=O)CCCP(CC)c1ccccc1", "OC(=O)CCC[Ge](C)(C)C",
    ), id="heteroatom-prefixes-on-acids"),
    pytest.param((
        "CS(=N)(=S)S", "CC(Cl)CS(=N)(=O)N", "O=S(=O)(Cl)c1cc(C)cc(S(=O)(=O)Cl)c1", "ONS(=O)C(C)C",
        "CCCS(O)(=N)=N", "CNS(=O)(=S)CC", "O=S(=O)(c1ccc(C)cc1)C1CCCC1", "CCC(C)S(=O)c1ccccc1",
    ), id="sulfonic-derivatives"),
    pytest.param((
        "Nc1ccc2ccccc2c1-c1c(O)ccc2ccccc12", "OC(=O)c1ccc2ccccc2c1-c1cc(Br)c2ccccc2c1",
        "Oc1cc(-c2ccc3ccccc3n2)nc2ccccc12", "Oc1ccc2cc(-c3ccc4cc(OC)ccc4c3)ccc2c1",
    ), id="suffixes-on-ring-assemblies"),
    pytest.param((
        "CCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCC", "CCOC(=O)CCC(=O)OCCOCCOCCOC(=O)CCCC(=O)OC",
    ), id="oxa-chain-diesters"),
    pytest.param((
        "Cc1ccc(Cl)c(F)c1", "Cc1cc(Br)cc([N+](=O)[O-])c1", "FC(F)(F)C(F)(F)c1cccc(Cl)c1", "C#Cc1ccc(Cl)cc1",
        "BrCC(=O)Cl", "CCCC(=O)[O-].[Cs+]", "O=C(O)c1cccc(S(=O)(=O)Br)c1", "CCNCNCCC",
    ), id="omitted-locants-and-enclosures"),
])
def test_stand_in_names_survive_naming(naming, assert_graphs, structures):
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)


_POLYANHYDRIDES = (
    "CCC(=O)OC(=O)CCC(=O)OC(=O)CC", "CCC(=O)OC(=O)c1ccc(C(=O)OC(C)=O)c(Cl)c1",
    "CC(=O)SC(=O)CCCC(=O)SC(C)=O",
)


@pytest.mark.fast_only
def test_fast_polyanhydride_names_keep_the_structure(naming, assert_graphs):
    """Fast mode names them by substitution, so unlike the full-mode words they can be read."""
    inputs = _with_reordering(_POLYANHYDRIDES)
    names = naming.names(inputs)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)


@pytest.mark.full_only
def test_polyanhydrides_do_not_depend_on_atom_order(naming):
    """P-65.7.7.3 cites the acids as words, which the oracle cannot read."""
    names = naming.names(_with_reordering(_POLYANHYDRIDES))
    assert all(name.endswith(("dianhydride", "bis(thioanhydride)")) for name in names)
    assert names[::2] == names[1::2]


@pytest.mark.current_only
@pytest.mark.parametrize("structures", [
    pytest.param((
        "OC(=O)CC(CCCC)C(CCF)[SiH3]", "OC(=O)CC(CCCC)C(CCCl)[PH4]", "OC(=O)CC(CCC)C(COC)P(C)C",
        "OC(=O)CC(CCCC)C(CC[SiH3])[SiH3]", "COC(=O)c1ccc(CC(B(C)C)CBr)cc1",
    ), id="hydride-prefix-in-a-substituted-branch"),
    pytest.param((
        "CN(C)CC(C(CCF)N(C)C)CC[N+](C)(C)[O-]", "CN(C)CCC(CCl)C[N+](C)(C)[O-]",
    ), id="amine-in-a-substituted-branch"),
    pytest.param((
        "COC(=O)Nc1ccccc1C(C(=O)OC)c1ccc([Si](C)(C)C)cc1", "C[Si](C)(C)OC(=O)CC(C(=O)OC)CC(=O)OC",
    ), id="esters-of-separate-acids"),
])
def test_exchanged_groups_inside_branches_survive_naming(naming, assert_graphs, structures):
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_two_thioic_groups_differ_from_one_dithioic_group(naming):
    pairs = (("SC(=O)CCCC(=O)S", "CCCCC(=S)S"), ("OC(=S)CCCC(O)=S", "SC(=S)CCCC(=S)S"))
    for thioic, dithioic in pairs:
        first, second = naming.names((thioic, dithioic))
        assert "dithioic" not in first and "dithioic" in second
