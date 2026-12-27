"""Rings of a phane that are fused to its large ring (P-52.2.5.1 (1), P-25.0)."""
from __future__ import annotations


def fused_to_large_ring(core, held):
    """Whether the large ring runs along one bond of the unit, or peri along one bond of each of several of its rings.

    `held` are the atoms of the unit that bear the bonds of the large ring.
    """
    held = set(held)
    edges = {frozenset(edge) for edge in core.edges}
    if any(edge <= held for edge in edges):
        return True
    if len(edges) == len(core.atoms):
        return False      # one ring shares two bonds or more with the large ring: bridged
    rings = _small_rings(core)
    near = {i: [] for i in core.atoms}
    for edge in edges:
        a, b = edge
        near[a].append(b)
        near[b].append(a)

    def runs(atom, used, seen):
        for other in near[atom]:
            if other in seen:
                continue
            for k, ring in enumerate(rings):
                # An ortho- and peri-fused ring has two atoms, one bond, in common with each neighbour.
                if k in used or frozenset((atom, other)) not in ring:
                    continue
                if other in held:
                    return True
                # A fusion atom has a third bond, the one that the two rings share.
                if len(near[other]) > 2 and runs(other, used | {k}, seen | {other}):
                    return True
        return False

    return any(runs(atom, frozenset(), frozenset({atom})) for atom in held)


def _small_rings(core):
    from .phane_frames import _basis

    return [{frozenset(pair) for pair in zip(ring, ring[1:] + ring[:1])} for ring in _basis(core)]


def enough_free_units(phane):
    """P-52.2.5.1 (1): two rings or ring systems are not fused to the large ring, and one of them is mancude."""
    free = [unit for k, (unit, core) in enumerate(phane.units)
            if not fused_to_large_ring(core, phane.near['u', k].values())]
    return len(free) > 1 and any(unit.mancude for unit in free)
