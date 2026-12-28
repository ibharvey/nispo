"""Bridges attached at three or more places and dependent bridges (P-25.4.2.2, P-25.4.1.9).

A connected group of bridge atoms is one polyvalent bridge, or an independent
bridge with dependent bridges on it. All ways to divide the group are returned;
`bridged_units` chooses among them by P-25.4.3.4.2.
"""
from __future__ import annotations

from itertools import groupby

from .constants import MULT, ROOTS
from .ring_units import HETERO

_MAX_ATOMS = 16
_MAX_WAYS = 400
_COUNT = {1: '', 2: 'di', 3: 'tri', 4: 'tetra', 5: 'penta', 6: 'hexa'}
# P-25.4.2.2.1: preselected words of one-atom bridges with single bonds.
_CENTRES = {6: 'epimethane', 7: 'epinitrilo', 15: 'epiphosphane', 33: 'epiarsane', 51: 'epistibane',
            14: 'episilane', 32: 'epigermane', 50: 'epistannane', 5: 'epiborane'}
_LINKS = {8: 'epoxy', 16: 'sulfano', 34: 'selano', 52: 'tellano', 7: 'azano'}


def _order(mol, a, b):
    return int(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble())


def polyvalent_bridges(mol, core, group, ends):
    """The names of a whole group as one bridge with three or more free valences."""
    from .bridge_words import neighbors

    heads = [head for _, head in ends]
    if len(set(heads)) != len(heads) or len(heads) < 3 or any(
            mol.GetAtomWithIdx(i).GetTotalValence() != HETERO.get(core.numbers[i], ('', 4))[1] for i in group):
        return []
    near = neighbors(group, core.edges)
    outer = {i: [head for atom, head in ends if atom == i] for i in group}
    bonds = sum(map(len, near.values())) // 2
    if len(group) == bonds == 6 and all(len(row) == 2 and core.numbers[i] == 6 for i, row in near.items()):
        return _benzene(mol, group, near, outer)
    if bonds != len(group) - 1 or max(map(len, near.values())) > 2:
        return []
    tips = [i for i in sorted(group) if len(near[i]) < 2]
    path = [tips[0]]
    while len(path) < len(group):
        path.append(next(i for i in near[path[-1]] if i not in path))
    path = tuple(path)
    if not outer[path[0]] or not outer[path[-1]]:
        return []
    kinds = {core.numbers[i] for i in path}
    if len(path) == 1:
        return _centre(mol, path[0], kinds.pop(), outer)
    if kinds == {6} or kinds == {7} and len(path) == 2:
        return _chain(mol, path, outer, 'epidiaz' if kinds == {7} else 'epi' + ROOTS.get(len(path), ''))
    return [row for one in (path, path[::-1]) for row in _linked(mol, core, one, outer)]


def _bridge(word, path, heads, slots, tips, spent=(), ring=()):
    from .bridge_words import Bridge

    return Bridge(word, True, path, tuple(heads), path[::-1], tuple(sorted(spent)), (), tuple(slots), tips, ring)


def _split(mol, path, outer):
    """(position, head) of the single and of the double bonds from a chain, or None."""
    single, double = [], []
    for k, i in enumerate(path, 1):
        for head in outer[i]:
            order = _order(mol, i, head)
            if order > 2:
                return None
            (single if order == 1 else double).append((k, head))
    return single, double


def _slots(*rows):
    """Heads in order of citation; those of one slot are cited in numerical order."""
    heads, slots = [], []
    for row in rows:
        for _, members in groupby(row, key=lambda pair: pair[0]):
            members = [head for _, head in members]
            heads += members
            slots.append(len(members))
    return heads, slots


def _centre(mol, atom, number, outer):
    found = _split(mol, (atom,), outer)
    if found is None or number not in _CENTRES:
        return []
    single, double = found
    if number == 7:
        word = _CENTRES[7]
    else:
        endings = [_COUNT[len(row)] + kind for row, kind in ((single, 'yl'), (double, 'ylidene')) if row]
        word = _CENTRES[number][:-1] + ('e' if not double and endings[0][0] != 'y' else '') + ''.join(endings)
        if not single:
            word = _CENTRES[number] + endings[0]
        elif double and endings[0][0] == 'd':
            word = _CENTRES[number] + ''.join(endings)
    heads, slots = _slots(single, double)
    return [_bridge(f'({word})', (atom,), heads, slots, (tuple(heads),) * 2, [head for _, head in double])]


def _chain(mol, path, outer, root):
    """P-25.4.2.2.2: low locants for 'yl', then for 'ylidene', then for double bonds."""
    rows = []
    for one in (path, path[::-1]):
        found = _split(mol, one, outer)
        inside = [_order(mol, a, b) for a, b in zip(one, one[1:])]
        if found is None or max(inside) > 2 or root == 'epi':
            return []
        single, double = found
        places = [k for k, order in enumerate(inside, 1) if order == 2]
        rows.append((([k for k, _ in single] or [99], [k for k, _ in double], places), one, single, double))
    best = min(row[0] for row in rows)
    bridges = []
    for key, one, single, double in rows:
        if key != best:
            continue
        places = key[2]
        located = f"[{','.join(map(str, places))}]" if places and len(one) > 2 else ''
        stem = root
        if len(places) > 1:
            stem += 'a' + located + _COUNT[len(places)] + 'en'
        else:
            stem += located + ('en' if places else 'an')
        endings = ''.join('[' + ','.join(str(k) for k, _ in row) + ']' + _COUNT[len(row)] + kind
                          for row, kind in ((single, 'yl'), (double, 'ylidene')) if row)
        # The final 'e' stands only before one multiplied ending: ethane[1,1,2]triyl.
        word = stem + ('e' if not (single and double) else '') + endings
        heads, slots = _slots(single, double)
        bridges.append(_bridge(f'({word})', one, heads, slots, (tuple(outer[one[0]]), tuple(outer[one[-1]])),
                               [head for _, head in double]))
    return bridges


def _linked(mol, core, path, outer):
    """P-25.4.2.3: epoxymethanetriyl, epoxyethane[1,2,2]triyl, epoxymethanediylylidene; a heteroatom and a chain."""
    first, rest = path[0], path[1:]
    if core.numbers[first] not in _LINKS or any(core.numbers[i] != 6 for i in rest) or len(outer[first]) != 1:
        return []
    found = _split(mol, path, outer)
    inside = [_order(mol, a, b) for a, b in zip(rest, rest[1:])]
    if found is None or _order(mol, first, rest[0]) != 1 or max(inside, default=1) > 2:
        return []
    single, double = found
    # The bond to the heteroatom counts as the first free valence of the chain.
    if not single or single[0][0] != 1:
        return []
    ends = [1] + [k - 1 for k, _ in single[1:]]
    kinds = [(ends, 'yl')] + ([([k - 1 for k, _ in double], 'ylidene')] if double else [])
    if any(len(row) not in _COUNT for row, _ in kinds) or len(rest) not in ROOTS:
        return []
    places = [k for k, order in enumerate(inside, 1) if order == 2]
    located = f"[{','.join(map(str, places))}]" if places and len(rest) > 2 else ''
    stem = ROOTS[len(rest)] + ('a' if len(places) > 1 else '') + located + (
        _COUNT[len(places)] + 'en' if places else 'an')
    # P-25.4.3.2.2: a single 'yl' has a lower locant than 'ylidene', so two one-carbon ends need none.
    bare = len(rest) == 1 or double and len(rest) == 2 and ends == [1] and kinds[1][0] == [2]
    endings = [('' if bare else f"[{','.join(map(str, row))}]") + _COUNT[len(row)] + kind for row, kind in kinds]
    word = _LINKS[core.numbers[first]] + stem + ('' if endings[0][0] == 'y' or double and not bare else 'e') + ''.join(endings)
    heads, slots = _slots(single, double)
    return [_bridge(f'({word})', path, heads, slots, (tuple(outer[first]), tuple(outer[path[-1]])),
                    [head for _, head in double])]


def linked_chain(mol, core, path, one, two):
    """Simple parts and one atom with a double bond outwards: (epoxymetheno), (epoxybut[2]enoazeno), (azenoethano)."""
    from .extended_fused_bridges import _carbon_word

    order, first, last = (path, one, two) if _order(mol, path[-1], two) == 2 else (path[::-1], two, one)
    joints = {_order(mol, a, b) for a, b in zip(order, order[1:]) if core.numbers[a] != 6 or core.numbers[b] != 6}
    end = {6: 'metheno', 7: 'azeno'}.get(core.numbers[order[-1]])
    if len(order) < 2 or end is None or core.numbers[order[-2]] == core.numbers[order[-1]] or joints != {1}:
        return []
    runs = [(number, tuple(run)) for number, run in groupby(order[:-1], key=core.numbers.get)]
    # P-25.4.2.3.1: the senior simple bridge comes first, and nitrogen is senior to carbon.
    turned = end == 'azeno' and runs[0][0] == 6
    words = ['azeno'] if turned else []
    for number, run in runs[::-1] if turned else runs:
        if number == 6:
            words.append(_carbon_word(mol, [mol.GetAtomWithIdx(i) for i in (run[::-1] if turned else run)]))
        elif number in _LINKS and len(run) == 1:
            words.append(_LINKS[number][2:] if words and number == 8 else _LINKS[number])
        else:
            return []
    if not all(words) or turned and len(order) == 3 and words[1] == 'etheno':
        return []                 # -CH=CH-N= has the name of the example in P-25.4.3.2.3
    if turned:
        return [_bridge(f"({''.join(words)})", order[::-1], [last, first], [1, 1], ((last,), (first,)), [last])]
    return [_bridge(f"({''.join(words)}{end})", order, [first, last], [1, 1], ((first,), (last,)), [last])]


def _benzene(mol, group, near, outer):
    """P-25.4.2.2.2: epibenzene[1,2,3,4]tetrayl."""
    if any(len(row) > 1 or any(_order(mol, i, head) != 1 for head in row) for i, row in outer.items()) or any(
            sorted(_order(mol, i, j) for j in near[i]) != [1, 2] for i in group):
        return []
    rows = []
    for start in sorted(group):
        for following in sorted(near[start]):
            path = [start, following]
            while len(path) < 6:
                path.append(next(i for i in near[path[-1]] if i not in path))
            rows.append((tuple(k for k, i in enumerate(path, 1) if outer[i]), tuple(path)))
    best = min(key for key, _ in rows)
    word = f"(epibenzene[{','.join(map(str, best))}]{_COUNT[len(best)]}yl)"
    ring = tuple(path for _, path in rows)
    return [_bridge(word, path, [outer[i][0] for i in path if outer[i]], [1] * len(best), ((), ()),
                    ring=tuple((path, tuple((i, outer[i][0]) for i in path if outer[i])) for path in ring))
            for key, path in rows if key == best]


def divided(mol, core, group):
    """((independent bridge,), dependent bridges) for each way to divide a group."""
    from .bridge_words import bridges, neighbors

    if not 1 < len(group) <= _MAX_ATOMS:
        return []
    near = neighbors(core.atoms, core.edges)

    def named(atoms):
        ends = tuple((i, j) for i in sorted(atoms) for j in sorted(near[i] - atoms) if j not in absent)
        if len(ends) == 2:
            return bridges(mol, core, atoms, ends)
        return polyvalent_bridges(mol, core, atoms, ends)

    found, ways = [], 0
    for own in _paths(group, near):
        ways += 1
        if ways > _MAX_WAYS:
            return []
        rest = _parts(group - own, near)
        if not rest:
            continue
        absent = group - own
        first = named(own)
        if not first:
            continue
        absent = frozenset()
        choices = [()]
        for part in rest:
            if not any(near[i] - group for i in part):
                choices = []
                break
            absent = group - own - part
            rows = named(part)
            choices = [one + (row,) for one in choices for row in rows]
        found.extend(((row,), tuple(sorted(one, key=lambda x: x.path))) for row in first for one in choices)
    return list(dict.fromkeys(found))


def _paths(group, near):
    """Every unbranched run of atoms in the group, each once."""
    seen = set()
    stack = [(i,) for i in sorted(group)]
    while stack:
        path = stack.pop()
        atoms = frozenset(path)
        if atoms not in seen:
            seen.add(atoms)
            yield atoms
        # A run closing on itself is no chain.
        stack.extend(path + (j,) for j in sorted(near[path[-1]] & group - atoms)
                     if len(near[j] & atoms) == 1 and len(path) < _MAX_ATOMS)


def _parts(atoms, near):
    left, rows = set(atoms), []
    while left:
        part, stack = set(), [min(left)]
        while stack:
            i = stack.pop()
            if i not in part:
                part.add(i)
                stack.extend(near[i] & left - part)
        left -= part
        rows.append(frozenset(part))
    return rows
