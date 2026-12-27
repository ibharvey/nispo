"""Hydrogen of a mancude ring whose suffix is 'iminium' (P-58.2.2, P-58.2.3.1).

Like 'one' and 'imine', the suffix takes two hydrogen atoms of its ring atom. Indicated hydrogen
serves it where that is possible: 3H-xanthen-3-iminium. Otherwise 'added' hydrogen stands beside
its locant: 3,4-dihydronaphthalen-1(2H)-iminium. Where two suffixes remove a double bond,
nothing is added: naphthalene-1,4-diiminium (P-58.2.2.3).
"""
from __future__ import annotations

from dataclasses import replace

from .ring_frames import _part_states, locant_key

_LARGEST = 20


def with_suffix_hydrogen(skeleton, sites, eligible, adjacent, paired, bonds):
    """The states of ``skeleton`` for double-bonded suffixes on the atoms ``sites``.

    ``eligible`` atoms can hold a double bond of the ring, ``paired`` ones do so. ``bonds`` gives
    the number of ring bonds of an atom, so three or more mark a fusion atom.
    """
    if len(eligible) > _LARGEST or not sites <= eligible - paired:
        return ()
    locants = skeleton.locants
    states = _part_states(
        frozenset(eligible), {i: frozenset(row) for i, row in adjacent.items()},
        {i: 4 - bonds[i] for i in eligible}, frozenset(paired), dict.fromkeys(sites, 2))

    def cited(atoms):
        return tuple(sorted((locants[i] for i in atoms), key=locant_key))
    rows = []
    for state in states:
        others = [i for i in (*state.indicated, *state.added) if i not in sites]
        # P-58.2.3.1.1: all suffixes on indicated hydrogen first; then no fusion atom without need.
        rank = not sites <= set(state.indicated), sum(bonds[i] > 2 for i in others)
        rows.append(replace(skeleton, indicated=cited(state.indicated), beside=cited(state.added), added='',
                            hydro=cited(state.hydro), hydrogen_rank=rank))
    return tuple(rows)
