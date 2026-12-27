"""Locants of the atoms of a ring parent, read from the frame that gave its name (P-31.1.4)."""
from __future__ import annotations


def frame_locants(mol, Chem, unit, count, atoms):
    """{atom: locant} for the ring parent of the polysulfonic acid ``mol``, or {}.

    ``unit`` is the multivalent group made from the name of that acid, whose ``count`` acid groups are on ``atoms``.
    """
    from . import ring_frames
    from .acid_class_seniority import multivalent_text
    from .ring_parents import ring_parent_name

    if not all(mol.GetAtomWithIdx(i).IsInRing() for i in atoms):
        return {}
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
    match = mol.GetSubstructMatch(plain, useChirality=True) or mol.GetSubstructMatch(plain)
    if len(match) != mol.GetNumAtoms():
        return {}
    token = ring_frames.LOCATED.set({})
    try:
        name = ring_parent_name(plain, Chem, None, last_resort=True)
        table = ring_frames.LOCATED.get().get(name, {})
    finally:
        ring_frames.LOCATED.reset(token)
    if not name or multivalent_text(name, count) != unit:
        return {}
    found = {match[i]: str(loc) for i, loc in table.items()}
    return found if set(atoms) <= found.keys() else {}
