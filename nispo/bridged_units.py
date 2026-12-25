"""P-25.4 bridged fused systems as units of the ring frames.

A ring system that is not fused throughout is read as a fused system with
bridges. Removing chains between branching atoms leaves the possible fused
systems; P-25.4.3.4.2 selects among those with the most rings. The fused atoms
form the mancude part of the unit, bridgeheads included, so indicated hydrogen
and hydro prefixes follow from the bonds that the bridges leave them. The
bridges keep their own multiple bonds in their names.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import replace
from itertools import product
import re

from .constants import MULT
from .bridge_words import carbon_copy, double_bonded_forms, neighbors, readings, single_bonded_form
from .ring_units import CoreGraph, ORDER, Unit, fused_unit, nonstandard, ortho_fused

_MAX_BRIDGES = 6
_MAX_SETS = 600
# P-25.4.2.2.1: marks that belong to a simple word.
_SIMPLE = {'(metheno)', '(azeno)'}
# P-25.4.2.1.1: bridge names of the mononuclear hydrides.
_ONE_ATOM = {15: 'phosphano', 33: 'arsano', 51: 'stibano', 14: 'silano', 32: 'germano', 50: 'stannano', 5: 'borano'}


def _chains(atoms, edges):
    """Atoms of every chain of two-coordinate atoms between two branching atoms."""
    near = neighbors(atoms, edges)
    seen, rows = set(), []
    for start in sorted(atoms):
        if len(near[start]) != 2 or start in seen:
            continue
        run, stack = {start}, [start]
        while stack:
            for other in near[stack.pop()]:
                if len(near[other]) == 2 and other not in run:
                    run.add(other)
                    stack.append(other)
        seen |= run
        ends = {j for i in run for j in near[i]} - run
        if len(ends) == 2:
            rows.append(frozenset(run))
    return rows


def _removals(core):
    """Bridge sets whose removal leaves fused systems with the most rings, or None if one has no name."""
    everything = frozenset(core.atoms)
    level = {frozenset()}
    for _ in range(_MAX_BRIDGES):
        following = set()
        for gone in level:
            for chain in _chains(everything - gone, core.edges):
                following.add(gone | chain)
        if not following or len(following) > _MAX_SETS:
            return ()
        rows, unnamed = [], []
        for gone in following:
            rest = everything - gone
            part = CoreGraph(tuple(sorted(rest)), {i: core.numbers[i] for i in rest},
                             {i: core.bonding[i] for i in rest},
                             tuple(edge for edge in core.edges if set(edge) <= rest))
            degree = Counter(i for edge in part.edges for i in edge)
            if len(rest) < 8 or min((degree[i] for i in rest), default=0) < 2 or not ortho_fused(part):
                continue
            unit = fused_unit(part)
            (rows if unit is not None else unnamed).append((gone, part, unit))
        if rows:
            largest = max(len(part.atoms) for _, part, _ in rows)
            # A larger system without a name here leaves the choice open.
            if any(len(part.atoms) >= largest and _fusible(part) for _, part, _ in unnamed):
                return ()
            return rows
        if any(_fusible(part) for _, part, _ in unnamed):
            return ()
        level = following
    return ()


def _fusible(part):
    """A system that fusion nomenclature may name although no name is found here.

    Its small rings meet in at most one bond each, no bond belongs to three of
    them, and shared bonds connect them all. Rings that also meet in one atom
    (fusion at a bond of a fusion atom, P-25.3.1.3) count as well.
    """
    from .ring_units import _small_rings

    rings = [frozenset(ring) for ring in _small_rings(part)]
    edges = [frozenset(edge) for edge in part.edges]
    if len(rings) != len(edges) - len(part.atoms) + 1:
        return False
    if any(not 1 <= sum(edge <= ring for ring in rings) <= 2 for edge in edges):
        return False
    joined, near = set(edges), {k: set() for k in range(len(rings))}
    for k, a in enumerate(rings):
        for m in range(k + 1, len(rings)):
            common = a & rings[m]
            if len(common) > 2 or len(common) == 2 and common not in joined:
                return False
            if len(common) == 2:
                near[k].add(m)
                near[m].add(k)
    seen, stack = {0}, [0]
    while stack:
        for m in near[stack.pop()] - seen:
            seen.add(m)
            stack.append(m)
    return len(seen) == len(rings)


def _fused_throughout(core):
    """An ortho- or ortho- and peri-fused system that needs no bridge.

    P-25.4.1.1 allows a bridge only where fusion nomenclature cannot name the
    whole system, and P-25.5.1.1 prefers the hydrocarbon's fusion name with 'a'
    prefixes. A system whose name is not settled here has no bridged name either.
    A three- or four-membered ring of a heterocycle is still read as a bridge.
    """
    from .fusion_names import may_have_fusion_name
    from .ring_units import _small_rings

    if not _fusible(core):
        return False
    position = {i: k for k, i in enumerate(core.atoms)}
    faces = tuple(frozenset(position[i] for i in ring) for ring in _small_rings(core))
    edges = tuple((position[a], position[b]) for a, b in core.edges)
    numbers = tuple(core.numbers[i] for i in core.atoms)
    return may_have_fusion_name(numbers, edges, faces) or any(z != 6 for z in numbers) and min(map(len, faces)) > 4 and may_have_fusion_name(
        (6,) * len(numbers), edges, faces)


def _pieces(core, gone):
    """Connected groups of bridge atoms with their bonds to the fused system."""
    near = neighbors(core.atoms, core.edges)
    left, rows = set(gone), []
    while left:
        group, stack = set(), [min(left)]
        while stack:
            atom = stack.pop()
            if atom in group:
                continue
            group.add(atom)
            stack.extend(near[atom] & left - group)
        left -= group
        rows.append((frozenset(group), tuple((i, j) for i in sorted(group) for j in sorted(near[i] - group))))
    return rows


def _written(core, independent, dependent, located):
    """(key, words, all locants) of the bridges on one numbering of the fused system, or None."""
    from .formatting import COMPLEX_MULT, prefix_alphabetization_key
    from .ring_frames import locant_key

    complete = dict(located)
    number = max(locant_key(loc)[0] for loc in located.values())
    texts, heads, cited, hetero = [], [], [], []
    for rows in (independent, dependent):
        groups, runs = {}, []
        for bridge in rows:
            labels = tuple(complete[head] for head in bridge.heads)
            keys = tuple(map(locant_key, labels))
            run = bridge.path if keys[0] > keys[1] or len(bridge.path) == 1 else bridge.back
            if not bridge.fixed and keys[0] > keys[1]:
                labels = labels[::-1]
            groups.setdefault(bridge.word, []).append(labels)
            runs.append((tuple(sorted(keys, reverse=True)), run))
            heads.extend(keys)
        # P-25.4.3.1.2: bridge atoms go on from the bridge at the highest head.
        for _, run in sorted(runs, reverse=True):
            for atom in run:
                number += 1
                complete[atom] = str(number)
                if core.numbers[atom] != 6:
                    hetero.append((locant_key(str(number)), ORDER[core.numbers[atom]]))
        words, order = [], []
        for word in sorted(groups, key=prefix_alphabetization_key):
            pairs = sorted(groups[word], key=lambda pair: tuple(map(locant_key, pair)))
            multiplier = '' if len(pairs) == 1 else (
                COMPLEX_MULT if word[0] in '([' and word not in _SIMPLE else MULT).get(len(pairs))
            if multiplier is None:
                return None
            if multiplier and word.startswith('['):
                word = f'({word})'
            words.append(':'.join(map(','.join, pairs)) + '-' + multiplier + word)
            order.append(tuple(tuple(map(locant_key, pair)) for pair in pairs))
        cited = order + cited
        texts = words + texts  # Dependent bridges are cited first (P-25.4.3.4).
    # P-25.4.3.4.2: all heads low, then in citation order, then heteroatoms of the bridges.
    key = (tuple(sorted(heads)), tuple(cited), tuple(sorted(hetero)))
    return key, '-'.join(texts), complete


def bridged_unit(mol, core):
    """The unit of a bridged fused system, or None when no name is certain."""
    if not 8 < len(core.atoms) <= 60 or len(core.edges) - len(core.atoms) < 2 or nonstandard(core):
        return None
    if _fused_throughout(core):
        return None
    options, unread = [], []
    for gone, part, unit in _removals(core):
        rows = _options(mol, core, gone, part, unit)
        options.extend(rows)
        if not rows:
            unread.append(len(part.atoms))
    if not options:
        return None
    best = min(option[0] for option in options)
    if any(size >= -best[0] for size in unread):
        return None  # A bridge without a name here may leave the senior fused system.
    found = []
    for key, independent, dependent, part, unit in options:
        if key != best:
            continue
        inside = frozenset(core.atoms) - set(part.atoms)
        rows = independent + dependent
        spent = tuple(sorted(head for row in rows for head in row.spent))
        vague = frozenset(i for row in rows for i in row.vague)
        for numbering in unit.numberings:
            written = _written(core, independent, dependent, dict(numbering))
            if written is not None:
                found.append((*written, unit.name, (tuple(sorted(inside)), spent, vague)))
    if not found or len({row[3] for row in found}) != 1:
        return None
    lowest = min(row[0] for row in found)
    found = [row for row in found if row[0] == lowest]
    names = {words + _joined(name) for _, words, _, name, _ in found}
    if len(names) != 1:
        return None
    rings, name = len(core.edges) - len(core.atoms) + 1, names.pop()
    # Bridges that symmetry of the bare skeleton makes equal give one unit each;
    # hydrogen, suffixes and prefixes choose between them.
    units = [Unit(name, True, tuple(dict.fromkeys(tuple(sorted(row[2].items())) for row in found if row[4] == state)),
                  False, 'bridged', rings, (best, lowest), bridge=state[0], spent=state[1], vague=state[2])
             for state in sorted({row[4] for row in found}, key=lambda state: (state[0], state[1]))]
    return replace(units[0], alternatives=tuple(units[1:]))


def _options(mol, core, gone, part, unit):
    """(key, independent bridges, dependent bridges, fused part, fused unit) for one fused part."""
    from .fusion_names import fused_seniority
    from .ring_units import _small_rings

    form = single_bonded_form(mol, core, gone)
    position = {i: k for k, i in enumerate(part.atoms)}
    rank, options = None, []
    # P-25.4.1.2: double bonds on bridgeheads stay in the fused system when they can.
    for fixed in [form] if form is not None else double_bonded_forms(mol, core, gone):
        choices = [readings(fixed, core, group, ends) for group, ends in _pieces(core, gone)]
        if not all(choices):
            continue
        rank = rank or fused_seniority(
            tuple(part.numbers[i] for i in part.atoms), tuple((position[a], position[b]) for a, b in part.edges),
            tuple(frozenset(position[i] for i in ring) for ring in _small_rings(part)))
        doubled = sum(fixed.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() > 1
                      for a, b in core.edges if a in gone and b in gone)
        for combination in product(*choices):
            independent = tuple(row for one, _ in combination for row in one)
            dependent = tuple(row for _, two in combination for row in two)
            # After the most rings: most atoms, fewest in dependent bridges, fewest
            # heteroatoms, the senior fused system and the fewest composite bridges;
            # double bonds then belong in the fused system rather than in a bridge.
            key = (-len(part.atoms), sum(row.size for row in dependent),
                   sum(part.numbers[i] != 6 for i in part.atoms), rank,
                   sum(row.composite for row in independent + dependent), len(dependent), doubled)
            options.append((key, independent, dependent, part, unit))
    return options


def replaced_bridged_unit(mol, core):
    """P-25.5.1.2: a bridged carbocycle with 'a' prefixes when its fused heterocycle has no fusion name."""
    from .ring_frames import locant_key
    from .ring_units import _has_fusion_name, hetero_key

    if set(core.numbers.values()) == {6} or nonstandard(core):
        return None
    copy = carbon_copy(mol, core)
    if copy is None:
        return None
    unit = bridged_unit(*copy)
    if unit is None:
        return None
    units = (unit, *unit.alternatives)
    for one in units:
        fused = tuple(i for i in core.atoms if i not in one.bridge)
        part = CoreGraph(fused, {i: core.numbers[i] for i in fused}, {},
                         tuple(edge for edge in core.edges if set(edge) <= set(fused)))
        # The search for a fusion name is complete only up to three rings, where no
        # second-order component can occur; beyond that a missing name proves nothing.
        if (all(core.numbers[i] == 6 for i in fused) or len(part.edges) - len(fused) + 1 > 3
                or _has_fusion_name(part)):
            return None

    def order(row):
        return hetero_key(core.numbers, [(i, locant_key(loc)) for i, loc in row])
    best = min(order(row) for one in units for row in one.numberings)
    units = [replace(one, numberings=rows, replacements=True, alternatives=()) for one in units
             if (rows := tuple(row for row in one.numberings if order(row) == best))]
    return replace(units[0], alternatives=tuple(units[1:]))


def _joined(name):
    """Several leading locants of the fused name stand in brackets after a bridge."""
    leading = re.match(r'(\d+(?:,\d+)+)-', name)
    if leading:
        return f'[{leading[1]}]{name[leading.end():]}'
    return ('-' if name[0].isdigit() else '') + name
