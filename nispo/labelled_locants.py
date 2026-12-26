"""Locants of ring atoms, read from the name of the isotopically modified compound.

P-82.2.1 cites every nuclide with the locant of its atom. When each carbon atom
in question has a nuclide of its own, the name of the modified compound tells
which atom has which locant. The numbering is one of those that the rules leave
open for the unmodified compound, because nuclides are considered last (P-31.1.4.1).
"""
from __future__ import annotations

import re

_NUCLIDE = re.compile(r"(\d+[a-z]?['\u2032]*)-(\d+)C(?=[,)])")
_GROUP = re.compile(r"\((?:\d+[a-z]?['\u2032]*-\d+C,?)+\)-?")


def ring_locants(mol, atoms):
    """{atom: locant} for ``atoms`` and the other carbon atoms of their ring systems, or {}."""
    from rdkit import Chem

    from .centre_operations import _engine_name
    from .mapped_ring_parents import ring_systems

    systems = [core for core in ring_systems(mol) if set(core) & set(atoms)]
    if len(systems) != 1 or not set(atoms) <= set(systems[0]):
        return {}
    chosen = sorted(i for i in systems[0] if mol.GetAtomWithIdx(i).GetAtomicNum() == 6)
    if not set(atoms) <= set(chosen) or any(a.GetIsotope() for a in mol.GetAtoms()):
        return {}
    copy, number = Chem.Mol(mol), {}
    for mass, i in enumerate(chosen, 13):
        copy.GetAtomWithIdx(i).SetIsotope(mass)
        number[mass] = i
    text, plain = _engine_name(copy), _engine_name(mol)
    if len(_GROUP.findall(text)) != 1 or not plain:
        return {}
    bare = _GROUP.sub('', text)
    if re.sub(r'[-()]', '', bare) != re.sub(r'[-()]', '', plain):
        return {}
    found = {number.get(int(mass)): locant for locant, mass in _NUCLIDE.findall(text)}
    return found if set(found) == set(chosen) else {}
