"""Neutral bridgehead nitrogen atoms whose configuration the ring carbons fix.

The nitrogen of quinuclidine cannot invert, and its configuration follows from
that of the carbon atoms of the cage: (3S)-1-azabicyclo[2.2.2]octan-3-ol is
unambiguous. Files write the nitrogen with or without its mark; both spellings
are one compound and get one name. A cage without a carbon stereocentre keeps the mark, as
Troger's base needs it.
"""
from __future__ import annotations


def without_implied_nitrogen_marks(mol, Chem):
    """A copy without redundant marks, or ``mol`` itself."""
    marked = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and int(a.GetChiralTag())
              and not a.GetFormalCharge() and a.GetDegree() == 3 and a.IsInRing()]
    if not marked or mol.GetStereoGroups():
        return mol
    rings = [frozenset(ring) for ring in mol.GetRingInfo().AtomRings()]
    copy, cleared = Chem.Mol(mol), {}
    for i in marked:
        if not all(b.IsInRing() for b in mol.GetAtomWithIdx(i).GetBonds()):
            continue
        near = [ring for ring in rings if i in ring]
        cage = frozenset().union(*(a | b for a in near for b in near if a != b and len(a & b) >= 3))
        if cage and all(len(ring) <= 8 for ring in near):
            copy.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            cleared[i] = cage
    if not cleared:
        return mol
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    if any(not any(int(copy.GetAtomWithIdx(k).GetChiralTag()) for k in cage) for cage in cleared.values()):
        return mol
    return copy
