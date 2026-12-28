"""Contracts of ``nispo.parent_decision``; its choices are checked by ``tools/parent_watch.py --self-check``."""
import pytest

from nispo.parent_decision import decide_parent

Chem = pytest.importorskip("rdkit.Chem")


@pytest.mark.parametrize("smiles", ["C[N+](C)(C)CC(=O)[O-]", "CC(=O)O.CCN", "C[CH2]", "*CC(=O)O", "C[Fe]C"])
def test_what_is_not_supported_is_said_so(smiles):
    result = decide_parent(Chem.MolFromSmiles(smiles), Chem)
    assert result.status == "out-of-scope" and result.reason and not result.parents


@pytest.mark.parametrize("smiles", ["COC(=O)CCCCc1ccc(C(=O)OC)cc1CC(O)CN", "CCCOCCOCCOCCOCCC(=O)O", "OCC(O)CC1CCC(O)CC1"])
def test_the_atom_order_does_not_matter(smiles):
    mol = Chem.MolFromSmiles(smiles)
    turned = Chem.RenumberAtoms(mol, list(range(mol.GetNumAtoms()))[::-1])
    found = [{Chem.MolFragmentToSmiles(m, sorted(p.atoms)) for p in decide_parent(m, Chem).parents} for m in (mol, turned)]
    assert found[0] and found[0] == found[1]


def test_the_input_is_not_changed():
    mol = Chem.MolFromSmiles("COC(=O)c1ccccc1")
    before = Chem.MolToSmiles(mol)
    decide_parent(mol, Chem)
    assert Chem.MolToSmiles(mol) == before and mol.GetAtomWithIdx(5).GetIsAromatic()
