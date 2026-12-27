"""Hydrogen, double bonds and locants of spiro components (P-24.3.2, P-24.5.1, P-31.2.3.3.3).

Hydro prefixes and indicated hydrogen stand in front of 'spiro' and 'ene'
endings behind its brackets, never inside them, and the locants that belong to
a component stand in brackets.
Older writers kept a hydrogenated component as one word; their names are found
here and the ring frames write the system instead.
"""
from __future__ import annotations

import re

_SPIRO = re.compile(r"spiro(?:bi|ter|quater|quinque|sexi)?\[")
_HYDROGEN = re.compile(r"hydro|\d[a-z]?'*H(?:-|$)|-(?:di|tri|tetra)?ene?(?=-\d|$)"
                       r"|cyclo(?:prop|but|pent|hex|hept|oct|non|dec)ene?(?=-\d|$)")
# The locants in front of a component at the start of the brackets or after a junction.
_COMPONENT_LOCANTS = re.compile(r"(spiro\[|(?<=-)\d+'*,\d+'+-)(\d[\d,]*)-(?=[a-z])(?![a-z]*(?:hydro|cyclo|spiro|a-\d))")


def _components(name):
    """The text between the brackets of each spiro name, without nested marks."""
    for match in _SPIRO.finditer(name):
        depth, kept = 1, []
        for char in name[match.end():]:
            depth -= char in ')]}'
            if not depth:
                break
            if depth == 1 and char not in ')]}([{':
                kept.append(char)
            depth += char in '([{'
        yield ''.join(kept)


def misplaced_hydrogen(name):
    """Whether a component of a spiro name holds its own hydro prefixes, hydrogen or 'ene' ending."""
    return 'spiro' in name and any(
        _HYDROGEN.search(text) for text in _components(name.replace('\u2032', "'")))


def bracketed_component_locants(name):
    """P-24.5.1: spiro[1-benzofuran-2,1'-cyclohexane] is written spiro[[1]benzofuran-2,1'-cyclohexane]."""
    return _COMPONENT_LOCANTS.sub(r"\1[\2]", name)


def spiro_branch(mol, Chem, root, blocked, text, atoms):
    """The prefix of a spiro system written on its ring frames when ``text`` holds hydrogen in the brackets."""
    if not misplaced_hydrogen(text) or not mol.GetAtomWithIdx(root).IsInRing():
        return text, atoms
    from .ring_parents import ring_branch_prefix

    new, owned = ring_branch_prefix(mol, Chem, root, blocked, None, last_resort=True)
    return (new, owned) if new and owned == frozenset(atoms) and not misplaced_hydrogen(new) else (text, atoms)


def spiro_component_name(mol, Chem, name):
    """The whole name written on the ring frames when ``name`` holds hydrogen in the brackets, or ''."""
    if not misplaced_hydrogen(name):
        return ''
    from .mapped_principal_general import mapped_principal_decision
    from .principal_class_gate import name_suffix_class
    from .ring_frames import branch_prefix
    from .ring_parents import ring_parent_name

    def settled(new):
        return new and not misplaced_hydrogen(new) and name_suffix_class(new) == name_suffix_class(name)
    new = ring_parent_name(mol, Chem, None, last_resort=True)
    if settled(new):
        return new
    method = mapped_principal_decision(mol, Chem, carbon_branch_resolver=branch_prefix)
    return method.name if method is not None and settled(method.name) else ''
