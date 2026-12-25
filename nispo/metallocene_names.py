"""P-69.2.7: ferrocene and its analogues as parents and as prefixes.

A bis(cyclopentadienyl) complex of a divalent metal, written as a metal ion
and two cyclopentadienide ions, takes its retained name. Substituents and
suffixes are placed on it as on a cyclobutane ring with one substituent, or
with substituents on opposite atoms, so that ring stands in for the complex
while the ordinary engine chooses the parent, the suffix and the order.
"""
from __future__ import annotations

import re

from .coordination import _OCENES
from .formatting import format_prefixes
from .modified_acid_names import _nitro_only, split_prefixes

RULE = 'P-69.2.7'


def _cyclopentadienide(mol, atoms):
    """The five ring atoms of one ligand, or None."""
    charged = [i for i in atoms if mol.GetAtomWithIdx(i).GetFormalCharge() == -1
               and mol.GetAtomWithIdx(i).GetAtomicNum() == 6]
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if len(charged) == 1 and charged[0] in r]
    if len(rings) != 1 or len(rings[0]) != 5:
        return None
    ring = rings[0]
    for i in ring:
        atom = mol.GetAtomWithIdx(i)
        inner = [b.GetBondTypeAsDouble() for b in atom.GetBonds() if b.GetOtherAtomIdx(i) in ring]
        if (atom.GetAtomicNum() != 6 or mol.GetRingInfo().NumAtomRings(i) != 1 or atom.GetDegree() > 3
                or atom.GetFormalCharge() == 0 and max(inner) == 1
                or any(b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds() if b.GetOtherAtomIdx(i) not in ring)):
            return None
    return ring


def _model(mol, Chem, rings, arms):
    """The compound with a cyclobutane ring in the place of the complex."""
    copy = Chem.RWMol(mol)
    square = [copy.AddAtom(Chem.Atom(6)) for _ in range(4)]
    for a, b in zip(square, square[1:] + square[:1], strict=True):
        copy.AddBond(a, b, Chem.BondType.SINGLE)
    for (_host, root), corner in zip(arms, (square[0], square[2])):
        copy.AddBond(corner, root, Chem.BondType.SINGLE)
    gone = set().union(*rings) | {a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OCENES}
    for idx in sorted(gone, reverse=True):
        copy.RemoveAtom(idx)
    out = copy.GetMol()
    return None if Chem.SanitizeMol(out, catchErrors=True) else out


def _opposite(name, stem):
    """Rewrite the locants 1 and 3 of one disubstituted cyclobutane as 1 and 1′."""
    if name.count('cyclobut') != 1:
        return ''
    if 'cyclobutane-1,3-' in name:
        return name.replace('cyclobutane-1,3-', f'{stem}ene-1,1′-')
    prefix = re.search(r'(?<=[(\[{])3-([^()\[\]{}]+|\([^()]+\))cyclobutyl(?=[)\]}])', name)
    if prefix:
        return f'{name[:prefix.start()]}1′-{prefix[1]}{stem}en-1-yl{name[prefix.end():]}'
    split = split_prefixes(name)
    if split is None or not re.fullmatch(r'cyclobutane(?:-1-[a-z ]+)?', split[1]):
        return ''
    if any(loc not in {'1', '3'} for loc, _t in split[0]):
        return ''
    rows = [('1′' if loc == '3' else loc, text) for loc, text in split[0]]
    return format_prefixes(rows, hierarchical_enclosures=True) + split[1].replace('cyclobutane', stem + 'ene')


def metallocene_name(mol, Chem):
    """Name of a metallocene with at most one group on each ring, or ''."""
    if mol.GetNumHeavyAtoms() < 11 or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups():
        return ''
    metals = [a for a in mol.GetAtoms() if a.GetSymbol() in _OCENES]
    if len(metals) != 1 or metals[0].GetFormalCharge() != 2 or metals[0].GetDegree():
        return ''
    pieces = [p for p in Chem.GetMolFrags(mol) if metals[0].GetIdx() not in p]
    if len(pieces) != 2:
        return ''
    if any(a.GetIsotope() or int(a.GetChiralTag()) or a.HasQuery()
           or a.GetNumRadicalElectrons() and a.GetIdx() != metals[0].GetIdx() for a in mol.GetAtoms()) or any(
               int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        return ''
    rings = [_cyclopentadienide(mol, p) for p in pieces]
    if None in rings:
        return ''
    arms = []
    for ring in rings:
        found = [(i, n.GetIdx()) for i in ring for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in ring]
        if len(found) > 1:
            return ''
        arms += found
    word = _OCENES[metals[0].GetSymbol()]
    if not arms:
        return word
    model = _model(mol, Chem, rings, arms)
    if model is None or any(len(r) == 4 and i not in r for r in model.GetRingInfo().AtomRings()
                            for i in [model.GetNumAtoms() - 1]):
        return ''
    if any(a.GetFormalCharge() for a in model.GetAtoms()) and not _nitro_only(model):
        return ''
    from .modified_acid_prefixes import _named
    name, stem = _named(Chem.MolToSmiles(model)), word.removesuffix('ene')
    if len(arms) == 2:
        return _opposite(name, stem)
    if name.count('cyclobut') != 1 or re.search(r'cyclobut(?!yl(?!id)|an)', name):
        return ''
    if 'cyclobutan' in name:
        return name.replace('cyclobutan', stem + 'en')
    from .class_followups import exchange
    return exchange(name, {'cyclobutyl': stem + 'enyl'})        # and the alphabetical order, P-14.5
