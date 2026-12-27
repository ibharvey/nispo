"""One name for one ring system, whichever route wrote the compound (P-52.2.4.1, P-23.2.5.1).

A general route may cite a system of three or more rings by a von Baeyer descriptor of its own
although the system has a fusion or bridged fusion name, or another senior descriptor. The compound
is then named again on its ring parent, and that name is taken when it ends in the same class.
"""
from __future__ import annotations

import re

_DESCRIPTOR = re.compile(r'(?<!bi)cyclo(\[[0-9.^,]+\])')


def agreed_ring_name(mol, Chem, name):
    """The name with the unit names of the ring systems, or '' when ``name`` has them or none is found."""
    cited = _DESCRIPTOR.findall(name)
    if not cited or mol.GetNumHeavyAtoms() > 100:
        return ''
    from .principal_class_gate import name_suffix_class
    from .ring_parents import ring_components, ring_parent_name
    from .ring_units import core_graph, ring_unit

    if not _foreign(mol, cited, ring_components, core_graph, ring_unit):
        return ''
    new = ring_parent_name(mol, Chem, None, last_resort=True)
    if not new or name_suffix_class(new) != name_suffix_class(name):
        return ''
    from .prefix_presentation import normalize_enclosing_marks

    left = _DESCRIPTOR.findall(new)
    return normalize_enclosing_marks(new) if not set(left) & set(cited) or len(left) < len(cited) else ''


def _foreign(mol, cited, ring_components, core_graph, ring_unit):
    """Whether a cited descriptor belongs to no ring system of the compound."""
    from .ring_units import von_baeyer_unit

    known = set()
    for _atoms, blocks in ring_components(mol):
        for block in blocks:
            core = core_graph(mol, block)
            if core is None or len(core.edges) - len(core.atoms) < 2:
                continue
            unit = ring_unit(mol, core)
            if unit is None:
                unit = von_baeyer_unit(core)
            if unit is not None:
                known.update(_DESCRIPTOR.findall(unit.name))
    return not set(cited) <= known
