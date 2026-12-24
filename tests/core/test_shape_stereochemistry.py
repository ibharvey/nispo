"""P-92.1.2 and P-93.4 to P-93.5: configurations read from coordinates.

The molecules are independent small examples. RDKit embeds one shape; its mirror
image, or the other face, is made by geometry alone. The sense of a unit is worked
out here from a dihedral whose ligand ranks are plain from the atoms.
"""
import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

pytestmark = pytest.mark.full_only


def _shapes(smiles, count=12):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=11, useRandomCoords=True,
                               useExpTorsionAnglePrefs=False, useBasicKnowledge=False)
    if not mol.GetNumConformers():
        pytest.skip('RDKit found no shape for this example')
    AllChem.MMFFOptimizeMoleculeConfs(mol)
    heavy = Chem.RemoveHs(mol)
    for conformer in heavy.GetConformers():
        alone = Chem.Mol(heavy)
        alone.RemoveAllConformers()
        alone.AddConformer(Chem.Conformer(conformer), assignId=True)
        yield alone


def _mirror(mol):
    copy = Chem.Mol(mol)
    conformer = copy.GetConformer()
    for i in range(copy.GetNumAtoms()):
        p = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (-p.x, p.y, p.z))
    return copy


def _turn(mol, atoms):
    from rdkit.Chem import rdMolTransforms

    return rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *atoms)


def _cumulene(smiles, first, last, angle):
    """A straight run of atoms first..last with the chain leaving each end, turned by `angle`."""
    mol = Chem.MolFromSmiles(smiles)
    size = mol.GetNumAtoms()
    conformer = Chem.Conformer(size)
    turn = math.radians(angle)
    for i in range(size):
        if i < first:
            step = first - i
            place = (-0.7 * step, 1.2 * (step % 2), 0.3 * (step - 1))
        elif i > last:
            step = i - last
            out = 1.2 * (step % 2)
            place = (1.3 * (last - first) + 0.7 * step, out * math.cos(turn), out * math.sin(turn))
        else:
            place = (1.3 * (i - first), 0.0, 0.0)
        conformer.SetAtomPosition(i, place)
    conformer.Set3D(True)
    mol.AddConformer(conformer)
    return mol


# (SMILES, ends of the axis, the name around the sense); the highest ligands are first-1 and last+1.
_AXES = (
    ('CC=C=CF', 1, 3, '(1{})-1-fluorobuta-1,2-diene'),
    ('OCC=C=CCl', 2, 4, '(2{})-4-chlorobuta-2,3-dien-1-ol'),
    ('BrC=C=C=C=CC', 1, 5, '(1{})-1-bromohexa-1,2,3,4-tetraene'),
)


@pytest.mark.parametrize('smiles, first, last, pattern', _AXES)
def test_allene_axes_are_m_or_p(naming, smiles, first, last, pattern):
    for angle in (90, -90, 70, -115):
        mol = _cumulene(smiles, first, last, angle)
        sense = 'P' if _turn(mol, (first - 1, first, last, last + 1)) > 0 else 'M'
        assert naming.molecule_result(mol).name == pattern.format(sense)


@pytest.mark.parametrize('smiles, first, last, pattern', (
    ('CC=C=C=CCC', 1, 4, '(2{})-hepta-2,3,4-triene'),
    ('ClC=C=C=CF', 1, 4, '(1{})-1-chloro-4-fluorobuta-1,2,3-triene')))
def test_odd_cumulenes_have_cis_and_trans_ends(naming, smiles, first, last, pattern):
    for angle, code in ((0, 'Z'), (180, 'E'), (20, 'Z'), (-160, 'E')):
        assert naming.molecule_result(_cumulene(smiles, first, last, angle)).name == pattern.format(code)


def test_equal_ends_and_skewed_ends_state_no_configuration(naming):
    assert naming.molecule_result(_cumulene('CC=C=C(C)C', 1, 3, 90)).name == '2-methylpenta-2,3-diene'
    assert naming.molecule_result(_cumulene('CC=C=C=CCC', 1, 4, 90)).name == 'hepta-2,3,4-triene'


def test_the_plane_of_a_cyclophane_is_seen_from_the_bridge(naming):
    # Pilot CH2, attached CH2, ring carbon and its neighbour C-F.
    smiles = 'Fc1cc2ccc1CCc1ccc(cc1)CC2'
    mol = next(_shapes(smiles))
    names = set()
    for shape in (mol, _mirror(mol)):
        sense = 'P' if _turn(shape, (8, 7, 6, 1)) > 0 else 'M'
        name = naming.molecule_result(shape).name
        assert name == f'(1^1{sense})-1^2-fluoro-1,4(1,4)-dibenzenacyclohexaphane'
        names.add(name)
    assert len(names) == 2


def test_a_helicene_names_its_turn(naming):
    smiles = 'Fc1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12'
    mol = next(_shapes(smiles, 2))
    names = [naming.molecule_result(shape).name for shape in (mol, _mirror(mol))]
    assert {name[:4] for name in names} == {'(P)-', '(M)-'}
    assert names[0][4:] == names[1][4:]


def test_a_wedged_hindered_biaryl_names_its_axis(naming):
    text = 'Cc1cccc(Cl)c1-c1c(C)cccc1Cl'
    mol = Chem.MolFromSmiles(text)
    AllChem.Compute2DCoords(mol)
    axis = mol.GetBondBetweenAtoms(7, 8)
    names = []
    for stereo in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW):
        copy = Chem.Mol(mol)
        bond = copy.GetBondWithIdx(axis.GetIdx())
        bond.SetStereoAtoms(6 if copy.GetBondBetweenAtoms(6, 7) else 1, 9)
        bond.SetStereo(stereo)
        names.append(naming.molecule_result(copy).name)
    assert {name[:5] for name in names} == {'(1M)-', '(1P)-'}
    assert names[0][5:] == names[1][5:]


def test_double_bonds_on_a_ring_are_read_from_the_shape(naming, assert_graphs):
    seen = set()
    for shape in _shapes('FC=C1CCC(=CF)CC1', 20):
        name = naming.molecule_result(shape).name
        seen.add(name)
        start = 0 if abs(_turn(shape, (0, 1, 2, 3))) < 90 else 9
        far = _turn(shape, (7, 6, 5, 4))
        same = abs(far) < 90 if start == 0 else abs(far) > 90
        # Both fluorine atoms on the side of the same ring edge, or on opposite ones.
        assert math.isfinite(far) and name.endswith('1,4-bis(fluoromethylidene)cyclohexane')
        assert ('E' in name[:8]) != same or ('Z' in name[:8]) == same
    assert len(seen) == 2


def test_flat_input_says_nothing_about_shape(naming):
    mol = Chem.MolFromSmiles('CC=C=CF')
    AllChem.Compute2DCoords(mol)
    assert naming.molecule_result(mol).name == '1-fluorobuta-1,2-diene'
