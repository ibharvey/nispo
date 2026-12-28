"""Linear phanes between the equal units of a multiplicative name (P-51.3.1, P-52.2.5.3)."""
from __future__ import annotations

import re
from collections import Counter

from .configuration_census import cited_labels
from .constants import MULT


def held_by_a_phane(mol, systems, inventory, linker):
    """Whether four or more rings of the link make a phane without any of the principal groups."""
    from .ring_frames import suffix_site

    if not inventory.principal or sum(set(system) <= linker for system in systems) < 4:
        return False
    return all(suffix_site(mol, group, linker) is None for group in inventory.principal)


def phane_bridge(mol, Chem, joints, labels=None, record=None):
    """The multivalent phane as in ...phane-1^4,7^4-diyl, or ''.

    It has the locants that suffixes in the place of the units have, so it is read from that sulfonic acid.
    With `labels` the labels of the linker, in its `record`, are in front.
    """
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .branch_rules import collect_subtree
    from .ring_parents import ring_parent_name

    source = getattr(labels, 'source', None)
    if record is not None and source is None:
        return ''
    mol = mol if record is None else source
    copy, removed = Chem.RWMol(mol), set()
    mark_origins(copy)
    for root, connector in joints:
        if not mol.GetAtomWithIdx(connector).IsInRing():
            return ''
        removed |= set(collect_subtree(mol, root, connector))
        sulfur = copy.AddAtom(Chem.Atom(16))
        copy.AddBond(connector, sulfur, Chem.BondType.SINGLE)
        for kind in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            copy.AddBond(sulfur, copy.AddAtom(Chem.Atom(8)), kind)
    for i in sorted(removed, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    acid = with_original_descriptors(mol, acid, Chem)
    if acid is None:
        return ''
    many = MULT.get(len(joints), '?')
    match = re.fullmatch(rf'(.*phan(?:e|.*[ey]ne)-[0-9^,]+)-{many}sulfonic acid', ring_parent_name(acid, Chem))
    if match is None:
        return ''
    if record is not None:
        if cited_labels(match[1])[0] != Counter([*record.atoms.values(), *record.bonds.values()]):
            return ''
        record.cited |= set(record.atoms) | set(record.bonds)
    return f'{match[1]}-{many}yl'
