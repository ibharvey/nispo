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
from functools import lru_cache
from itertools import product
import re

from .constants import MULT
from .bridge_words import carbon_copy, double_bonded_forms, neighbors, readings, single_bonded_form
from .ring_units import CoreGraph, HETERO, ORDER, Unit, fused_unit, lambda_key, nonstandard, ortho_fused

_MAX_LOST = 6
_MAX_SETS = 1500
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
    return _removal_rows(core.atoms, tuple(core.numbers.items()), tuple(core.bonding.items()), core.edges)


@lru_cache(maxsize=512)
def _removal_rows(atoms, numbers, bonding, edges):
    """Bridge sets whose removal leaves fused systems with the most rings, or None if one has no name."""
    core = CoreGraph(atoms, dict(numbers), dict(bonding), edges)
    everything = frozenset(core.atoms)
    # A chain costs one ring, an atom with three or four ring bonds two or three.
    levels = [{frozenset()}]
    for lost in range(1, _MAX_LOST + 1):
        following = set()
        for gone in levels[lost - 1]:
            for chain in _chains(everything - gone, core.edges):
                following.add(gone | chain)
        for cost in (2, 3):
            for gone in levels[lost - cost] if lost >= cost else ():
                following |= {gone | {i} for i in _joints(everything - gone, core.edges, cost + 1)}
        if not following or len(following) > _MAX_SETS:
            return ()
        parts = {}
        for gone in following:
            rest = everything - gone
            if len(rest) < 8:
                continue
            part = _part(core, rest)
            degree = Counter(i for edge in part.edges for i in edge)
            if min(degree[i] for i in rest) > 1 and ortho_fused(part):
                parts.setdefault(len(rest), []).append((gone, part))
        # P-25.4.3.4.2(b): only the largest systems with a name matter. A system of
        # that size or larger without a name here leaves the choice open.
        for size in sorted(parts, reverse=True):
            rows = [(gone, part, fused_unit(part)) for gone, part in parts[size]]
            if any(unit is None and _nameable(part) for _, part, unit in rows):
                return ()
            rows = [row for row in rows if row[2] is not None]
            if rows:
                return rows
        levels.append(following)
    return ()


def _part(core, rest):
    """The ring system of some atoms, equal systems with their atoms in equal order."""
    from rdkit import Chem

    edges = tuple(edge for edge in core.edges if set(edge) <= rest)
    graph, position = Chem.RWMol(), {}
    for i in sorted(rest):
        position[i] = graph.AddAtom(Chem.Atom(core.numbers[i]))
        graph.GetAtomWithIdx(position[i]).SetNoImplicit(True)
    for a, b in edges:
        graph.AddBond(position[a], position[b], Chem.BondType.SINGLE)
    rank = Chem.CanonicalRankAtoms(graph, includeChirality=False)
    atoms = tuple(sorted(rest, key=lambda i: rank[position[i]]))
    order = {i: k for k, i in enumerate(atoms)}
    return CoreGraph(atoms, {i: core.numbers[i] for i in rest}, {i: core.bonding[i] for i in rest},
                     tuple(sorted((tuple(sorted(edge, key=order.get)) for edge in edges),
                                  key=lambda edge: (order[edge[0]], order[edge[1]]))))


def _joints(atoms, edges, count):
    """Atoms with this number of ring bonds that no two-coordinate atom touches."""
    near = neighbors(atoms, edges)
    return [i for i in atoms if len(near[i]) == count and all(len(near[j]) > 2 for j in near[i])]


def _nameable(part):
    """Whether fusion nomenclature may name a system although no name is found here.

    The name of the hydrocarbon with 'a' prefixes counts too (P-25.5.1.1). With a
    three- or four-membered ring the search for a name is not taken as complete.
    """
    from .fusion_names import may_have_fusion_name

    if not _fusible(part):
        return False
    numbers, edges, faces = _graph(part)
    if min(map(len, faces)) < 5 or may_have_fusion_name(numbers, edges, faces):
        return True
    return any(z != 6 for z in numbers) and may_have_fusion_name((6,) * len(numbers), edges, faces)


def _graph(core):
    """(elements, bonds, small rings) with atoms numbered from zero."""
    from .ring_units import _small_rings

    position = {i: k for k, i in enumerate(core.atoms)}
    return (tuple(core.numbers[i] for i in core.atoms), tuple((position[a], position[b]) for a, b in core.edges),
            tuple(frozenset(position[i] for i in ring) for ring in _small_rings(core)))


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

    if not _fusible(core):
        return False
    numbers, edges, faces = _graph(core)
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


def _slotted(bridge, located):
    """(locants in order of citation, atoms in order of numbering) of a polyvalent bridge."""
    from .ring_frames import locant_key

    labels, start = [], 0
    for size in bridge.slots:
        labels += sorted((located[head] for head in bridge.heads[start:start + size]), key=locant_key)
        start += size
    if bridge.rounds:
        # P-25.4.4: from the atom at the highest bridgehead, the way that gives the others low locants.
        def order(row):
            path, pairs = row
            highest = max(locant_key(located[head]) for _, head in pairs)
            first = dict(pairs).get(path[0])
            places = [k for k, i in enumerate(path) if i in dict(pairs)]
            return first is None or locant_key(located[first]) != highest, places
        return tuple(labels), min(bridge.rounds, key=order)[0]
    first, last = (max(locant_key(located[head]) for head in heads) for heads in bridge.tips)
    return tuple(labels), bridge.path if first >= last else bridge.back


def _written(core, independent, dependent, located):
    """(key, words, all locants) of the bridges on one numbering of the fused system, or None."""
    from .formatting import COMPLEX_MULT, prefix_alphabetization_key
    from .ring_frames import locant_key

    complete = dict(located)
    number = max(locant_key(loc)[0] for loc in located.values())
    texts, layers, cited, hetero = [], [], [], []
    for rows in (independent, dependent):
        groups, runs, heads = {}, [], []
        for bridge in rows:
            labels = tuple(complete[head] for head in bridge.heads)
            keys = tuple(map(locant_key, labels))
            if bridge.slots:
                labels, run = _slotted(bridge, complete)
            else:
                run = bridge.path if keys[0] > keys[1] or len(bridge.path) == 1 else bridge.back
                if not bridge.fixed and keys[0] > keys[1]:
                    labels = labels[::-1]
            groups.setdefault(bridge.word, []).append(labels)
            runs.append((tuple(sorted(keys, reverse=True)), run))
            heads.append(keys)
        # P-25.4.4: bridge atoms go on from the bridge at the highest head.
        for _, run in sorted(runs, reverse=True):
            for atom in run:
                number += 1
                complete[atom] = str(number)
                if core.numbers[atom] != 6:
                    hetero.append((locant_key(str(number)), ORDER[core.numbers[atom]]))
        layers.append(tuple(sorted(key for keys in heads for key in keys)))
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
        cited += order
        texts = words + texts  # Dependent bridges are cited first (P-25.4.3.4).
    # P-25.4.3.4.2: the heads of the independent bridges low, then those of the dependent
    # ones, then all in citation order, then heteroatoms of the bridges.
    key = (tuple(layers), tuple(cited), tuple(sorted(hetero)))
    return key, '-'.join(texts), complete


def bridged_unit(mol, core):
    """The unit of a bridged fused system, or None when no name is certain."""
    if not 8 < len(core.atoms) <= 60 or len(core.edges) - len(core.atoms) < 2:
        return None
    if nonstandard(core):
        return _marked_unit(mol, core)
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
        free, filled = (tuple(sorted(i for row in rows for i in getattr(row, name))) for name in ('open', 'filled'))
        for numbering in unit.numberings:
            written = _written(core, independent, dependent, dict(numbering))
            if written is not None:
                found.append((*written, unit.name, (tuple(sorted(inside)), spent, vague, free, filled)))
    if not found or len({row[3] for row in found}) != 1:
        return None
    lowest = min(row[0] for row in found)
    found = [row for row in found if row[0] == lowest]
    names = {words + _joined(name) for _, words, _, name, _ in found}
    if len(names) != 1:
        return None
    rings, name = len(core.edges) - len(core.atoms) + 1, names.pop()
    senior = _seniority(core, options, best, lowest)
    # Bridges that symmetry of the bare skeleton makes equal give one unit each;
    # hydrogen, suffixes and prefixes choose between them.
    units = [Unit(name, True, tuple(dict.fromkeys(tuple(sorted(row[2].items())) for row in found if row[4] == state)),
                  False, 'bridged', rings, senior, bridge=state[0], spent=state[1], vague=state[2], open=state[3], filled=state[4])
             for state in sorted({row[4] for row in found}, key=lambda state: (state[0], state[1], state[3:]))]
    return replace(units[0], alternatives=tuple(units[1:]))


def _marked_unit(mol, core):
    """The unit of a system with atoms of nonstandard bonding number in its fused part (P-14.1), or None.

    Among the numberings that the bridges leave the marked atoms get low locants (P-31.1.4.2).
    """
    from .ring_frames import locant_key

    marks = nonstandard(core)
    unit = bridged_unit(mol, CoreGraph(core.atoms, core.numbers, {
        i: HETERO[core.numbers[i]][1] if i in marks else core.bonding[i] for i in core.atoms}, core.edges))
    if unit is None:
        return None
    near = neighbors(core.atoms, core.edges)
    units = (unit, *unit.alternatives)
    if any({i, *near[i]} & set(marks) for one in units for i in one.bridge):
        return None

    def order(row):
        return lambda_key(core, [(i, locant_key(loc)) for i, loc in row])
    best = min(order(row) for one in units for row in one.numberings)
    units = [replace(one, numberings=rows, marks=tuple(marks), alternatives=()) for one in units
             if (rows := tuple(row for row in one.numberings if order(row) == best))]
    return replace(units[0], alternatives=tuple(units[1:]))


def _seniority(core, options, best, lowest):
    """P-44.2.2.2.4 (a)-(n): the place of a bridged system among those with equal atoms and rings."""
    independent, dependent, part = next(option[1:4] for option in options if option[0] == best)
    rows = independent + dependent
    layers, _, hetero = lowest
    return (len(part.atoms) - len(part.edges), -len(part.atoms), best[1], best[2],
            tuple(sorted(key for heads in layers for key in heads)),
            tuple(loc for loc, _ in hetero), tuple(sorted((rank, loc) for loc, rank in hetero)),
            sum(row.composite for row in rows), len(dependent), sum(row.size for row in dependent),
            -sum(row.valence == (2, 2) for row in rows), layers, best[-1])


def _options(mol, core, gone, part, unit):
    """(key, independent bridges, dependent bridges, fused part, fused unit) for one fused part."""
    from .fusion_names import fused_seniority
    from .ring_units import _small_rings

    form = single_bonded_form(mol, core, gone)
    position = {i: k for k, i in enumerate(part.atoms)}
    rank, options = None, []
    # Drawings of fused systems with small rings are too uncertain for polyvalent bridges.
    small = min(map(len, _small_rings(part))) < 5
    # P-25.4.1.2: double bonds on bridgeheads stay in the fused system when they can.
    for fixed in [form] if form is not None else double_bonded_forms(mol, core, gone):
        choices = [[row for row in readings(fixed, core, group, ends) if not small or not any(
            bridge.slots for bridge in (*row[0], *row[1]))] for group, ends in _pieces(core, gone)]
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
            # P-25.4.1.9: a dependent bridge stands on independent ones, not on another dependent one.
            hanging = {i for row in dependent for i in row.path}
            if any(head in hanging for row in dependent for head in row.heads):
                continue
            # P-25.4.3.4.2 and P-44.2.2.2.4, after the most rings: most atoms, fewest heteroatoms,
            # the senior fused system, fewest polyvalent bridges, fewest dependent bridges and atoms
            # in them (P-25.4.1.9: none that a composite bridge can include), fewest composite
            # bridges, and the higher ranking kinds of bridges; double bonds then belong in the
            # fused system rather than in a bridge.
            rows = independent + dependent
            kinds = sorted(row.valence for row in rows)
            key = (-len(part.atoms), sum(part.numbers[i] != 6 for i in part.atoms), rank,
                   sum(kind != (2, 2) for kind in kinds), len(dependent), sum(row.size for row in dependent),
                   sum(row.composite for row in rows), tuple(kinds), doubled)
            options.append((key, independent, dependent, part, unit))
    return options


def replaced_bridged_unit(mol, core):
    """P-25.5.1.2: a bridged carbocycle with 'a' prefixes when its fused heterocycle has no fusion name."""
    from .ring_frames import locant_key
    from .ring_units import _fusion_name, hetero_key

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
                or _fusion_name(part)):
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
    return ('-' if re.match(r'\d|a?s-', name) else '') + name
