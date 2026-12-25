"""Round trips and order independence for ions, zwitterions and radicals (P-7).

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
        "C[N+]1(C)CCc2ccccc2C1", "C[n+]1ccc2ccccc2c1", "C[N+]12C=CC=C1C=CC=C2",
        "C[n+]1cccc2oc3ccccc3c21", "C1C[N+]2(CCC1)CCCC2", "C[O+]1CC[O+](C)CC1",
        "C[N+]1(C)CCS(=O)(=O)CC1", "CCn1cc[n+](C)c1", "C[n+]1cccn1C",
    ), id="ring-cations"),
    pytest.param((
        "C[N+](C)(C)CCOC(N)=O", "C[NH2+]CC(O)c1ccccc1", "[NH3+]c1ccc(N)cc1",
        "CN(C)CC[NH+](C)C", "C[N+](C)(C)CCS", "CCOC(=O)C[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        "CS[CH2+]", "ClC1CC[CH+]CC1",
    ), id="chain-cations"),
    pytest.param((
        "[NH3+]CCSSCC[NH3+]", "C[N+](C)(C)CCOCC[N+](C)(C)C",
        "C[n+]1ccc(C=Cc2cc[n+](C)cc2)cc1", "C[n+]1ccccc1-c1cccc[n+]1C",
        "C[N+]1(C)CCC(CC1)C1CC[N+](C)(C)CC1", "[O-]C(=O)CSCC([O-])=O",
    ), id="doubled-parents"),
    pytest.param((
        "O=C1[N-]C(=O)c2ccccc12", "[S-]CC([O-])=O", "[S-]CCS(=O)(=O)[O-]",
        "C[CH-]c1ccccc1", "[C-]#Cc1ccccc1", "C[B-]1(C)OCCO1", "[C-]1=CCCCC1",
        "CC([O-])=CC(C)=O", "[O-]C(=O)CP(=O)([O-])[O-]",
    ), id="anions"),
    pytest.param((
        "[O-]S(=O)(=O)CCCCn1cc[n+](C)c1", "C[S+](C)CCC([NH3+])C([O-])=O",
        "C[P+](C)(C)CCP(=O)([O-])[O-]", "C[n+]1cccc2c[c-]ccc21",
        "[CH2-][n+]1coc2ccccc21",
    ), id="zwitterions"),
    pytest.param((
        "[CH2]CNC(=O)c1ccccc1", "[N]1CCc2ccccc21", "[CH]1CCS(=O)(=O)CC1",
        "C[N]N(C)C", "[CH]1CC[N]CC1", "[C]1=CCCC=[C]CC1", "CC(=O)C[CH2]",
        "[CH2]Cn1cc[n+](C)c1", "[O]c1cc[n+](C)cc1",
    ), id="radicals-and-radical-ions"),
])
def test_ion_or_radical_survives_naming(naming, assert_graphs, structures):
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    # Both atom orders of one structure must lead to one name.
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)


_AZOLIUM_DRAWINGS = ("CC[n+]1ccn(C)c1", "CCn1cc[n+](C)c1", "CC[n+]1cn(C)c2ccccc21", "CCn1c[n+](C)c2ccccc21")


@pytest.mark.fast_only
def test_fast_azolium_names_keep_the_drawn_charge(naming, assert_graphs):
    """Fast mode names each drawing as it stands; only full mode unites the resonance forms."""
    assert_graphs(_AZOLIUM_DRAWINGS, naming.names(_AZOLIUM_DRAWINGS), raw_only=True)


@pytest.mark.full_only
def test_azolium_charge_drawing_does_not_change_the_name(naming):
    names = naming.names(_AZOLIUM_DRAWINGS)
    assert all(names)
    assert names[::2] == names[1::2]


# OPSIN 2.9 cannot read the ylo prefixes of P-71.5, so these are checked for a
# stable, distinct name rather than a round trip.
@pytest.mark.current_only
def test_ylo_prefixes_are_named(naming):
    structures = ("[CH2]c1ccc([O])cc1", "[CH2]C[N]CC", "[NH]c1ccc([CH2])cc1")
    names = naming.names(_with_reordering(structures))
    assert all(names)
    assert names[::2] == names[1::2]
    assert len(set(names)) == len(structures)
