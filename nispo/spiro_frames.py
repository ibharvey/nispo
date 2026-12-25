"""Frames of spiro ring systems (P-24).

Systems made of monocycles only take the von Baeyer spiro names of P-24.2;
a polycyclic component calls for the component names of P-24.3 to P-24.8.
"""
from __future__ import annotations

import re
from itertools import permutations, product

from .constants import MULT, ROOTS
from .ring_frames import Frame, locant_key
from .ring_units import _HYDRIDE, _alternating, _alternating_name, nonstandard

_SPIRO = {1: 'spiro', **{n: MULT[n] + 'spiro' for n in range(2, 13)}}
_TIMES = {2: 'bi', 3: 'ter', 4: 'quater', 5: 'quinque', 6: 'sexi'}
_GROUPS = {2: 'bis', 3: 'tris', 4: 'tetrakis'}
_MAX_ROWS = 40000


def prime(locant, count):
    """3a with one prime is written 3'a (P-16.9.2)."""
    match = re.match(r"(\d+)(.*)$", locant)
    return match.group(1) + "'" * count + match.group(2)


def component_text(name):
    """Heteroatom locants of a component stand in brackets inside a larger name."""
    match = re.match(r"(\d+(?:,\d+)*)-(?=[a-z])", name)
    return f'[{match.group(1)}]' + name[match.end():] if match else name


def citation_key(name):
    """Alphanumerical order of components (P-24.5.1, P-24.5.3)."""
    lead = re.match(r"(\d+(?:,\d+)*)-(?=[a-z])", name)
    locants = tuple(map(int, lead.group(1).split(','))) if lead else ()
    body = name[lead.end():] if lead else name
    letters = re.sub(r"[^a-z]", '', re.sub(r"\[[^\]]*\]", '', body))
    return (letters, tuple(sorted(locants)), locants,
            tuple(int(n) for n in re.findall(r"\d+", body)), body)


def spiro_frames(core, units, cores):
    """Frames of a system of units that share atoms only."""
    members = {}
    for index, part in enumerate(cores):
        for i in part.atoms:
            members.setdefault(i, []).append(index)
    joins = {i: tuple(rows) for i, rows in members.items() if len(rows) > 1}
    if not joins or sum(len(rows) - 1 for rows in joins.values()) != len(cores) - 1:
        return ()
    if all(part.rings == 1 for part in units):
        return _monocyclic(core, cores, joins)
    if len(joins) == 1:
        return _one_junction(core, units, joins)
    if any(len(rows) != 2 for rows in joins.values()):
        return ()
    degree = [sum(index in rows for rows in joins.values()) for index in range(len(units))]
    if max(degree) == 2:
        return _chain(core, units, joins, degree)
    if sorted(degree)[-2] == 1:
        return _star(core, units, joins, degree.index(max(degree)))
    return ()


# --- P-24.2 -----------------------------------------------------------------

def _monocyclic(core, cores, joins):
    adjacency = {i: [] for i in core.atoms}
    where = {}
    for index, part in enumerate(cores):
        for a, b in part.edges:
            adjacency[a].append((index, b))
            adjacency[b].append((index, a))
            where[index] = part
    terminal = [index for index, part in enumerate(cores) if sum(i in joins for i in part.atoms) == 1]
    rows = []

    def ring_from(index, start, second):
        path = [start, second]
        while True:
            following = [b for ring, b in adjacency[path[-1]] if ring == index and b != path[-2]]
            if following[0] == start:
                return path
            path.append(following[0])

    def tour(index, start):
        """Closed walks from a spiro atom through ring `index`: (new atoms, descriptor)."""
        for second in [b for ring, b in adjacency[start] if ring == index]:
            yield from walk(ring_from(index, start, second)[1:], index, start)

    def walk(rest, index, start):
        # Tokens: atoms in order, with (start,) marking the return to a spiro atom.
        options = [()]
        for atom in rest:
            if atom not in joins:
                options = [row + (atom,) for row in options]
                continue
            others = [ring for ring in joins[atom] if ring != index]
            branches = []
            for order in permutations(others):
                parts = [tuple(tour(ring, atom)) for ring in order]
                for choice in product(*parts):
                    branches.append(sum(choice, ()))
            options = [row + (atom,) + branch for row in options for branch in branches]
            if len(options) > _MAX_ROWS:
                raise OverflowError
        for row in options:
            yield row + ((start,),)

    try:
        for index in terminal:
            part = cores[index]
            spiro, = (i for i in part.atoms if i in joins)
            for second in [b for ring, b in adjacency[spiro] if ring == index]:
                first = ring_from(index, spiro, second)[1:]
                others = [ring for ring in joins[spiro] if ring != index]
                for order in permutations(others):
                    for choice in product(*[tuple(tour(ring, spiro)) for ring in order]):
                        rows.append(tuple(first) + (spiro,) + sum(choice, ()))
                        if len(rows) > _MAX_ROWS:
                            return ()
    except OverflowError:
        return ()
    best, kept = None, []
    for row in rows:
        locant, sizes, run = {}, [], 0
        for token in row:
            if isinstance(token, tuple):
                sizes.append((run, locant[token[0]]))
                run = 0
                continue
            locant[token] = len(locant) + 1
            if token in joins:
                sizes.append((run, 0))
                run = 0
            else:
                run += 1
        key = (tuple(sorted(locant[i] for i in joins)), tuple(size for size, _ in sizes),
               tuple(upper for _, upper in sizes))
        if best is None or key < best:
            best, kept = key, []
        if key == best:
            kept.append((sizes, locant))
    sizes = kept[0][0]
    single = len(sizes) == 2
    text = '.'.join(str(size) + (f'^{upper}' if upper and not single else '') for size, upper in sizes)
    head = _SPIRO.get(len(joins))
    count = len(core.atoms)
    if not head or count not in ROOTS:
        return ()
    head += f'[{text}]'
    hetero = tuple(i for i in core.atoms if core.numbers[i] != 6)
    elements = set(core.numbers.values())
    marks = tuple(nonstandard(core))
    name, replaced = head + ROOTS[count] + 'ane', hetero
    if len(elements) == 1 and 6 not in elements:
        number, = elements
        if number in _HYDRIDE and count in MULT:
            name, replaced = head + MULT[count] + _HYDRIDE[number], ()
    elif not marks and (pair := _alternating(core)) is not None and (word := _alternating_name(pair)):
        name, replaced = head + word, ()
    unique = {tuple(sorted(locant.items())) for _, locant in kept}
    return tuple(Frame(name, tuple((i, str(k)) for i, k in row), best, replaced,
                       marks=() if replaced else marks) for row in sorted(unique))


# --- P-24.3 to P-24.8 ---------------------------------------------------------

def _rows(unit):
    return unit.skeletal or unit.numberings


def _best_rows(units, spiro_atoms):
    """Numberings of each unit, thinned to those with distinct interest."""
    return [_rows(unit) for unit in units]


def _frame(core, units, order, rows, name, fixed, primes=None):
    """Join unit numberings; `order[k]` is the unit written with k primes."""
    located = {}
    for count, index in enumerate(order):
        for i, loc in rows[index]:
            text = prime(loc, count)
            if i not in located or locant_key(text) < locant_key(located[i]):
                located[i] = text
    replaced = tuple(sorted({i for index in order if units[index].replacements
                             for i, _ in rows[index] if core.numbers[i] != 6}))
    marks = tuple(i for i in nonstandard(core) if i not in replaced)
    return Frame(name, tuple(sorted(located.items())), fixed, replaced, marks)


def _fixed(locants):
    keys = [locant_key(loc) for loc in locants]
    return (tuple(sorted(keys)), tuple(keys))


def _lowest_product(sets, key):
    """Combinations of numberings with the lowest spiro locants."""
    best, kept, count = None, [], 1
    for rows in sets:
        count *= len(rows)
    if count > _MAX_ROWS:
        return None, ()
    for combo in product(*sets):
        value = key(combo)
        if best is None or value < best:
            best, kept = value, []
        if value == best:
            kept.append(combo)
    return best, kept


def _one_junction(core, units, joins):
    (atom, members), = joins.items()
    count = len(members)
    names = {units[k].name for k in members}
    frames = []
    if len(names) == 1 and len({units[k].mancude for k in members}) == 1:
        if count not in _TIMES:
            return ()
        word = 'spiro' + _TIMES[count]
        for order in permutations(members):
            sets = [_rows(units[k]) for k in order]

            def cited(combo):
                return [prime(dict(row)[atom], k) for k, row in enumerate(combo)]
            best, combos = _lowest_product(sets, lambda combo: _fixed(cited(combo)))
            for combo in combos:
                rows = dict(zip(order, combo))
                name = ','.join(cited(combo)) + f'-{word}[{component_text(units[order[0]].name)}]'
                frames.append(_frame(core, units, order, rows, name, best))
        return frames
    if count == 2 and len(names) == 2:
        order = sorted(members, key=lambda k: citation_key(units[k].name))
        return _linear(core, units, order, [atom])
    if count == 3 and len(names) > 1:
        return _three_at_one_atom(core, units, sorted(members, key=lambda k: citation_key(units[k].name)), atom)
    return ()


def _three_at_one_atom(core, units, order, atom):
    """P-24.8.2: three components that share one atom of high bonding number."""
    first, second, third = (units[k].name for k in order)
    if second == third or units[order[0]].mancude != units[order[1]].mancude and first == second:
        return ()  # No example settles a repeated component that is cited last.
    sets = [_rows(units[k]) for k in order]

    def cited(combo):
        return [prime(dict(row)[atom], k) for k, row in enumerate(combo)]
    best, combos = _lowest_product(sets, lambda combo: _fixed(cited(combo)))
    frames = []
    for combo in combos:
        one, two, three = cited(combo)
        a, b, c = map(component_text, (first, second, third))
        text = (f'bis({a})-{one},{three}:{two},{three}-{c}' if first == second
                else f'{a}-{one},{two}-({b})-{one},{three}-{c}')
        frames.append(_frame(core, units, order, dict(zip(order, combo)), f'spiro[{text}]', best))
    return frames


def _chain(core, units, joins, degree):
    start = degree.index(1)
    order, atoms, used = [start], [], set()
    while len(order) < len(units):
        atom = next(i for i, rows in joins.items() if order[-1] in rows and i not in used)
        used.add(atom)
        atoms.append(atom)
        order.append(next(k for k in joins[atom] if k != order[-1]))
    names = {units[k].name for k in order}
    if len(names) == 1 and len({units[k].mancude for k in order}) == 1 and units[order[0]].rings > 1:
        frames = _same_chain(core, units, order, atoms) + _same_chain(core, units, order[::-1], atoms[::-1])
        return frames
    first, last = (citation_key(units[k].name) for k in (order[0], order[-1]))
    if first < last:
        return _linear(core, units, order, atoms)
    if last < first:
        return _linear(core, units, order[::-1], atoms[::-1])
    return _linear(core, units, order, atoms) + _linear(core, units, order[::-1], atoms[::-1])


def _pairs(order, atoms, combo):
    """Spiro locants along a chain: [(left, right), ...] with primes."""
    maps = [dict(row) for row in combo]
    return [(prime(maps[k][atom], k), prime(maps[k + 1][atom], k + 1)) for k, atom in enumerate(atoms)]


def _chain_rows(units, order, atoms):
    """Terminal units need only their own lowest spiro locant."""
    sets = []
    for k, index in enumerate(order):
        rows = _rows(units[index])
        own = [atom for j, atom in enumerate(atoms) if j in (k - 1, k)]
        def key(row):
            located = dict(row)
            return tuple(sorted(locant_key(located[atom]) for atom in own))
        best = min(map(key, rows))
        sets.append([row for row in rows if key(row) == best])
    return sets


def _linear(core, units, order, atoms):
    sets = _chain_rows(units, order, atoms)
    best, combos = _lowest_product(
        sets, lambda combo: _fixed([loc for pair in _pairs(order, atoms, combo) for loc in pair]))
    frames = []
    for combo in combos:
        text = component_text(units[order[0]].name)
        for (left, right), index in zip(_pairs(order, atoms, combo), order[1:]):
            text += f'-{left},{right}-{component_text(units[index].name)}'
        name = f'{_SPIRO[len(atoms)]}[{text}]'
        frames.append(_frame(core, units, order, dict(zip(order, combo)), name, best))
    return frames


def _same_chain(core, units, order, atoms):
    if len(order) not in _TIMES:
        return []
    sets = _chain_rows(units, order, atoms)
    best, combos = _lowest_product(
        sets, lambda combo: _fixed([loc for pair in _pairs(order, atoms, combo) for loc in pair]))
    word = (_SPIRO[len(atoms)] if len(atoms) > 1 else 'spiro') + _TIMES[len(order)]
    frames = []
    for combo in combos:
        cited = ':'.join(f'{left},{right}' for left, right in _pairs(order, atoms, combo))
        name = f'{cited}-{word}[{component_text(units[order[0]].name)}]'
        frames.append(_frame(core, units, order, dict(zip(order, combo)), name, best))
    return frames


def _star(core, units, joins, center):
    """P-24.7: a central component with three or more others around it."""
    arms = []
    for atom, rows in joins.items():
        if center not in rows:
            return ()
        arms.append((next(k for k in rows if k != center), atom))
    if len(arms) != len(units) - 1:
        return ()
    names = {}
    for index, atom in arms:
        names.setdefault((units[index].name, units[index].mancude), []).append((index, atom))
    if len(names) == 1 and units[center].name not in {name for name, _ in names}:
        groups = [list(arms)]
        central = 0
    else:
        groups = [names[key] for key in sorted(names, key=lambda key: citation_key(key[0]))]
        central = 1
        if units[center].name in {name for name, _ in names}:
            return ()
    frames, fixed = [], None
    word = _SPIRO.get(len(arms))
    if not word or len(arms) > 5:
        return ()
    for arrangement in product(*[tuple(permutations(group)) for group in groups]):
        order = [arm for group in arrangement for arm in group]
        sequence = [index for index, _ in order]
        sequence.insert(central, center)
        sets = []
        for index in sequence:
            rows = _rows(units[index])
            own = [atom for k, atom in arms if k == index or index == center]
            def key(row):
                located = dict(row)
                return tuple(sorted(locant_key(located[atom]) for atom in own))
            best = min(map(key, rows))
            sets.append([row for row in rows if key(row) == best])

        def pairs(combo):
            maps = {index: dict(row) for index, row in zip(sequence, combo)}
            count = {index: k for k, index in enumerate(sequence)}
            result = []
            for index, atom in order:
                outer = prime(maps[index][atom], count[index])
                inner = prime(maps[center][atom], count[center])
                result.append((outer, inner) if count[index] < count[center] else (inner, outer))
            return result
        best, combos = _lowest_product(
            sets, lambda combo: _fixed([loc for pair in pairs(combo) for loc in pair]))
        for combo in combos:
            frames.append((best, sequence, combo, pairs(combo), arrangement))
    if not frames:
        return ()
    fixed = min(row[0] for row in frames)
    result = []
    for best, sequence, combo, cited, arrangement in frames:
        if best != fixed:
            continue
        def group_text(group):
            text = component_text(units[group[0][0]].name)
            return text if len(group) == 1 else f'{_GROUPS[len(group)]}({text})'
        middle = component_text(units[center].name)
        cited = list(cited)
        if central == 0:
            text = middle + '-' + ':'.join(','.join(pair) for pair in cited) + '-' + group_text(arrangement[0])
        else:
            text, used = '', 0
            for number, group in enumerate(arrangement):
                here = ':'.join(','.join(pair) for pair in cited[used:used + len(group)])
                if number == 0 and len(group) == 1:
                    text = group_text(group) + '-' + here + '-' + middle
                elif number == 0:
                    text = group_text(group) + '-' + here + '-' + middle
                else:
                    text += '-' + here + '-' + group_text(group)
                used += len(group)
        opening = '[]' if '{' not in text else '{}'
        name = word + opening[0] + text + opening[1]
        result.append(_frame(core, units, sequence, dict(zip(sequence, combo)), name, best))
    return result
