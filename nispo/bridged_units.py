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
from .ring_units import CoreGraph, HETERO, ORDER, Unit, fused_unit, nonstandard, ortho_fused

_MAX_BRIDGES = 4
_MAX_SETS = 600
# P-25.4.2.1.1: bridge names of the mononuclear hydrides.
_ONE_ATOM = {15: 'phosphano', 33: 'arsano', 51: 'stibano', 14: 'silano', 32: 'germano', 50: 'stannano', 5: 'borano'}


def _neighbors(atoms, edges):
    near = {i: set() for i in atoms}
    for a, b in edges:
        if a in near and b in near:
            near[a].add(b)
            near[b].add(a)
    return near


def _chains(atoms, edges):
    """Atoms of every chain of two-coordinate atoms between two branching atoms."""
    near = _neighbors(atoms, edges)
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


def _pieces(core, gone):
    """Connected groups of bridge atoms with their bonds to the fused system."""
    near = _neighbors(core.atoms, core.edges)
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


def _simple_paths(near, start, goal, inside):
    stack = [(start, (start,))]
    while stack:
        atom, path = stack.pop()
        if atom == goal:
            yield path
            continue
        stack.extend((n, path + (n,)) for n in near[atom] if n in inside and n not in path)


def _bridge_bonds(mol, core, gone):
    """A Kekule form with single bonds from the bridges to the fused system, or None."""
    from rdkit import Chem

    if not any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in gone):
        return mol
    form = Chem.RWMol(mol)
    for a, b in core.edges:
        bond = form.GetBondBetweenAtoms(a, b)
        if (a in gone) != (b in gone) and bond.GetIsAromatic():
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetIsAromatic(False)
    for atom in form.GetAtoms():
        if atom.GetIsAromatic() and not any(bond.GetIsAromatic() for bond in atom.GetBonds()):
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(mol.GetAtomWithIdx(atom.GetIdx()).GetTotalNumHs())
            atom.SetIsAromatic(False)
    try:
        Chem.Kekulize(form, clearAromaticFlags=True)
        form.UpdatePropertyCache(strict=True)
    except (Chem.KekulizeException, Chem.AtomValenceException):
        return None
    return form


def _readings(mol, fixed, core, group, ends):
    """((name rows, dependent name rows), ...) of one group of bridge atoms.

    A name row is (word, composite, oriented atoms, (head of the first, head of the last)).
    """
    near = _neighbors(core.atoms, core.edges)
    chain = sum(set(edge) <= group for edge in core.edges) == len(group) - 1
    if len(ends) == 2:
        ring = _benzeno(mol, core, group, ends)
        if ring:
            return [((ring,), ())]
        if not chain:
            return []
        first, last = ends
        for path in _simple_paths(near, first[0], last[0], group):
            if len(path) == len(group):
                rows = _named(fixed, path, first[1], last[1])
                if rows:
                    return [((row,), ()) for row in rows]
        return []
    if len(ends) != 3 or not chain:
        return []
    found = []
    # One independent bridge and one that depends on it.
    for skip in range(3):
        first, last = (end for k, end in enumerate(ends) if k != skip)
        other = ends[skip]
        for path in _simple_paths(near, first[0], last[0], group):
            rest = group - set(path)
            if not rest or other[0] not in rest:
                continue
            joints = [(i, j) for i in rest for j in near[i] & set(path)]
            if len(joints) != 1:
                continue
            for branch in _simple_paths(near, other[0], joints[0][0], rest):
                if len(branch) != len(rest):
                    continue
                for one, two in product(_named(fixed, path, first[1], last[1]),
                                        _named(fixed, branch, other[1], joints[0][1])):
                    found.append(((one,), (two,)))
    if not found:
        return []
    fewest = min(len(two[0][2]) for _, two in found)
    return [row for row in found if len(row[1][0][2]) == fewest]


def _named(mol, path, first, last):
    """Rows for a chain between two heads, in each orientation its name allows."""
    from .extended_fused_bridges import _bridge_specs
    from .simple_fused_bridges import _bridge_prefix

    if any(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() != 1
           for a, b in ((path[0], first), (path[-1], last))):
        return []
    atoms = [mol.GetAtomWithIdx(i) for i in path]
    if any(atom.GetTotalValence() != HETERO.get(atom.GetAtomicNum(), ('', 4))[1] for atom in atoms):
        return []
    plain = all(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() == 1 for a, b in zip(path, path[1:]))
    word = _bridge_prefix(atoms) if plain else ''
    if len(atoms) == 1 and atoms[0].GetAtomicNum() in _ONE_ATOM:
        word = _ONE_ATOM[atoms[0].GetAtomicNum()]
    if word:
        return [(word, False, path, (first, last)), (word, False, path[::-1], (last, first))]
    rows = []
    for word, ordered in _bridge_specs(mol, path) if len(path) > 1 else ():
        heads = (first, last) if ordered == path else (last, first)
        rows.append((word, word.startswith('(') or '[' in word, tuple(ordered), heads))
    return rows


def _benzeno(mol, core, group, ends):
    if len(group) != 6 or any(core.numbers[i] != 6 for i in group) or ends[0][0] == ends[1][0]:
        return None
    if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in group):
        return None
    near = _neighbors(group, core.edges)
    if any(len(row) != 2 for row in near.values()):
        return None
    first, last = ends
    path = min(_simple_paths(near, first[0], last[0], group), key=len)
    order = [first[0], *path[1:]]
    while len(order) < 6:
        order.append(next(n for n in near[order[-1]] if n not in order))
    return (f'[1,{len(path)}]benzeno', False, tuple(order), (first[1], last[1]))


def _written(core, independent, dependent, located):
    """(key, words, all locants) of the bridges on one numbering of the fused system, or None."""
    from .formatting import COMPLEX_MULT, prefix_alphabetization_key
    from .ring_frames import locant_key

    complete = dict(located)
    number = max(locant_key(loc)[0] for loc in located.values())
    texts, heads, cited, hetero = [], [], [], []
    for rows in (independent, dependent):
        groups, runs = {}, []
        for word, composite, path, (first, last) in rows:
            labels = (complete[first], complete[last])
            keys = tuple(map(locant_key, labels))
            run = path if keys[0] > keys[1] or len(path) == 1 else path[::-1]
            if word.startswith('[1,') and word.endswith(']benzeno'):
                run = path if keys[0] > keys[1] else (path[int(word[3]) - 1::-1] + path[:int(word[3]) - 1:-1])
            if not composite and keys[0] > keys[1]:
                labels = labels[::-1]
            groups.setdefault(word, []).append(labels)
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
                COMPLEX_MULT if word[0] in '([' else MULT).get(len(pairs))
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
    from .fusion_names import fused_seniority
    from .ring_units import _small_rings

    if not 8 < len(core.atoms) <= 60 or len(core.edges) - len(core.atoms) < 2 or nonstandard(core):
        return None
    options, unread = [], []
    for gone, part, unit in _removals(core):
        fixed = _bridge_bonds(mol, core, gone)
        choices = [_readings(mol, fixed, core, group, ends) for group, ends in _pieces(core, gone)] if fixed else [()]
        if not all(choices):
            unread.append(len(part.atoms))
            continue
        position = {i: k for k, i in enumerate(part.atoms)}
        rank = fused_seniority(tuple(part.numbers[i] for i in part.atoms),
                               tuple((position[a], position[b]) for a, b in part.edges),
                               tuple(frozenset(position[i] for i in ring) for ring in _small_rings(part)))
        doubled = sum(fixed.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() > 1
                      for a, b in core.edges if a in gone and b in gone)
        for combination in product(*choices):
            independent = tuple(row for one, _ in combination for row in one)
            dependent = tuple(row for _, two in combination for row in two)
            loose = sum(len(row[2]) for row in dependent)
            # After the most rings: most atoms, fewest in dependent bridges, fewest
            # heteroatoms, the senior fused system and the fewest composite bridges;
            # double bonds then belong in the fused system rather than in a bridge.
            key = (-len(part.atoms), loose, sum(part.numbers[i] != 6 for i in part.atoms), rank,
                   sum(row[1] and row[0][0] == '(' for row in independent + dependent), len(dependent), doubled)
            options.append((key, independent, dependent, part, unit))
    if not options:
        return None
    best = min(option[0] for option in options)
    if any(size >= -best[0] for size in unread):
        return None  # A bridge without a name here may leave the senior fused system.
    found = []
    for key, independent, dependent, part, unit in options:
        if key != best:
            continue
        for numbering in unit.numberings:
            written = _written(core, independent, dependent, dict(numbering))
            if written is not None:
                found.append((*written, unit.name, frozenset(core.atoms) - set(part.atoms)))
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
    units = [Unit(name, True, tuple(dict.fromkeys(tuple(sorted(row[2].items())) for row in found if row[4] == bridge)),
                  False, 'bridged', rings, (best, lowest), bridge=tuple(sorted(bridge)))
             for bridge in sorted({row[4] for row in found}, key=sorted)]
    return replace(units[0], alternatives=tuple(units[1:]))


def _joined(name):
    """Several leading locants of the fused name stand in brackets after a bridge."""
    leading = re.match(r'(\d+(?:,\d+)+)-', name)
    if leading:
        return f'[{leading[1]}]{name[leading.end():]}'
    return ('-' if name[0].isdigit() else '') + name
