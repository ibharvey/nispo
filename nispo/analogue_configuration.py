"""Configuration of a related structure that lends its name to a molecule.

A thioacid is named from its carboxylic acid (P-65.1.5). Changing the group can
change the order of the ligands around a stereogenic unit (P-92.2), so the same
arrangement in space may need another descriptor. The related structure is
therefore drawn with the descriptors of the molecule, not with its geometry.
"""
from __future__ import annotations

_ORIGIN = '_nispoOriginalAtom'
_OPPOSITE = {'R': 'S', 'S': 'R', 'r': 's', 's': 'r', 'E': 'Z', 'Z': 'E'}


def mark_origins(copy):
    """Remember the atom numbers of ``copy`` before atoms are taken out."""
    for atom in copy.GetAtoms():
        atom.SetIntProp(_ORIGIN, atom.GetIdx())


def _labels(mol, Chem):
    """Descriptors of the atoms and double bonds, by original atom numbers."""
    from rdkit.Chem import rdCIPLabeler
    graph = Chem.Mol(mol)
    for obj in [*graph.GetAtoms(), *graph.GetBonds()]:
        obj.ClearProp('_CIPCode')
    try:
        rdCIPLabeler.AssignCIPLabels(graph, maxRecursiveIterations=1_000_000)
    except (ValueError, RuntimeError):
        return None

    def number(atom):
        return atom.GetIntProp(_ORIGIN) if atom.HasProp(_ORIGIN) else None
    rows = {frozenset({number(a)}): a.GetProp('_CIPCode') for a in graph.GetAtoms()
            if a.HasProp('_CIPCode') and number(a) is not None}
    rows |= {frozenset({number(b.GetBeginAtom()), number(b.GetEndAtom())}): b.GetProp('_CIPCode')
             for b in graph.GetBonds() if b.HasProp('_CIPCode')}
    return rows


def with_original_descriptors(mol, copy, Chem):
    """``copy`` redrawn to carry the descriptors of ``mol``, or None."""
    if not (any(int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) for b in mol.GetBonds())):
        return copy
    marked = Chem.Mol(mol)
    mark_origins(marked)
    wanted = _labels(marked, Chem)
    if wanted is None:
        return copy
    out = Chem.RWMol(copy)
    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in out.GetAtoms() if a.HasProp(_ORIGIN)}
    wanted = {unit: label for unit, label in wanted.items() if unit <= set(index)}
    stereo = Chem.BondStereo
    swap = {stereo.STEREOE: stereo.STEREOZ, stereo.STEREOZ: stereo.STEREOE,
            stereo.STEREOCIS: stereo.STEREOTRANS, stereo.STEREOTRANS: stereo.STEREOCIS}
    for _ in range(4):
        found = _labels(out, Chem)
        if found is None:
            return copy
        wrong = [unit for unit, label in wanted.items()
                 if unit in found and found[unit] != label]
        if not wrong:
            return out.GetMol()
        for unit in wrong:
            if found[unit] != _OPPOSITE.get(wanted[unit]):
                return None
            atoms = [index[i] for i in unit]
            if len(atoms) == 1:
                out.GetAtomWithIdx(atoms[0]).InvertChirality()
            else:
                bond = out.GetBondBetweenAtoms(*atoms)
                if bond.GetStereo() not in swap:
                    return None
                bond.SetStereo(swap[bond.GetStereo()])
    return None
