"""Frames of spiro ring systems (P-24).

Systems made of monocycles only take the von Baeyer spiro names of P-24.2;
a polycyclic component calls for the component names of P-24.3 to P-24.8.
"""
from __future__ import annotations

import re
from dataclasses import replace
from itertools import permutations, product

from .constants import MULT, ROOTS
from .ring_frames import Frame, locant_key
from .ring_units import (_HYDRIDE, CoreGraph, _alternating, _alternating_name, hetero_key, lowest, nonstandard,
                         replacement_text)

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
    match = re.match(r"(\d+(?:,\d+)*)-(?=[a-z])(?!.*cyclo\[)", name)
    return f'[{match.group(1)}]' + name[match.end():] if match else name


def leading_text(name):
    """The component that opens the name cites the 'a' prefixes of a cage as the cage itself does."""
    cage = re.fullmatch(r"((?:\[[\d,]+\][a-z]+?a(?=\[|adamantane|cubane))+)(adamantane|cubane)", name)
    if cage is None:
        return component_text(name)
    return re.sub(r"(?<!^)\[", "-[", cage[1]).replace("[", "").replace("]", "-") + cage[2]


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
        return _forked(core, units, joins)
    degree = [sum(index in rows for rows in joins.values()) for index in range(len(units))]
    if max(degree) == 2:
        return _chain(core, units, joins, degree)
    if sorted(degree)[-2] == 1:
        frames = _star(core, units, joins, degree.index(max(degree)))
        if frames:
            return frames
    return _ringed(core, units, cores, joins, degree)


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
    located, replacing = {}, set()
    for count, index in enumerate(order):
        # A spiro atom that an 'a' prefix of a cage introduces is marked at the locant of that prefix.
        cage = units[index].name.startswith('[') and units[index].name.endswith(('adamantane', 'cubane'))
        for i, loc in rows[index]:
            text = prime(loc, count)
            if cage and core.numbers[i] != 6 or i not in located or (
                    i not in replacing and locant_key(text) < locant_key(located[i])):
                located[i] = text
                if cage and core.numbers[i] != 6:
                    replacing.add(i)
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
        shared = _shared_heteroatom(core, units, members, atom)
        if shared:
            units = {**dict(enumerate(units)), **shared}
        order = sorted(members, key=lambda k: citation_key(units[k].name))
        return _linear(core, units, order, [atom])
    if count == 3 and len(names) > 1:
        return _three_at_one_atom(core, units, sorted(members, key=lambda k: citation_key(units[k].name)), atom)
    return ()


def _shared_heteroatom(core, units, members, atom):
    """A von Baeyer unit that shares a heteroatom with a heterocycle named as such.

    The heterocycle already states that atom, so an 'a' prefix before 'spiro'
    would state it twice: the von Baeyer unit is named as a heterocycle too.
    """
    from .ring_frames import replacement_groups
    from .ring_units import join_replacements

    cage, other = sorted(members, key=lambda k: units[k].kind != 'von-baeyer')
    if (core.numbers[atom] == 6 or units[cage].kind != 'von-baeyer' or not units[cage].replacements
            or units[other].kind == 'von-baeyer' or units[other].replacements):
        return {}
    named = {}
    for row in units[cage].numberings:
        front = join_replacements(replacement_groups(
            core.numbers, core.bonding, [(i, loc) for i, loc in row if core.numbers[i] != 6], False))
        if front is None:
            return {}
        named.setdefault(front, []).append(row)
    front, rows = min(named.items())
    return {cage: replace(units[cage], name=front + units[cage].name, numberings=tuple(rows),
                          skeletal=(), replacements=False)}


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


def _forked(core, units, joins):
    """P-24.8.2 with P-24.6: two like components end a chain at one atom of high bonding number."""
    forks = [atom for atom, rows in joins.items() if len(rows) == 3]
    if len(forks) != 1 or any(len(rows) > 3 for rows in joins.values()):
        return ()
    fork, = forks
    degree = [sum(index in rows for rows in joins.values()) for index in range(len(units))]
    ends = [k for k in joins[fork] if degree[k] == 1]
    if len(ends) != 2 or max(degree) != 2 or len({(units[k].name, units[k].mancude) for k in ends}) != 1:
        return ()
    order, atoms = [next(k for k in joins[fork] if k not in ends)], []
    while degree[order[-1]] == 2 and len(order) < len(units):
        before = atoms[-1] if atoms else fork
        atoms.append(next(i for i, rows in joins.items() if order[-1] in rows and i != before))
        order.append(next(k for k in joins[atoms[-1]] if k != order[-1]))
    if len(order) + 2 != len(units):
        return ()
    pair, last = (citation_key(units[k].name) for k in (ends[0], order[-1]))
    if pair == last or len(joins) not in _SPIRO:
        return ()
    first = pair < last
    sequence = [*ends, *order] if first else [*order[::-1], *ends]
    path = atoms if first else atoms[::-1]
    sets = []
    for index in sequence:
        own = [atom for atom, rows in joins.items() if index in rows]
        sets.append(lowest(_rows(units[index]), lambda row: tuple(sorted(
            locant_key(dict(row)[atom]) for atom in own))))

    def cited(combo):
        maps = [{i: prime(loc, k) for i, loc in row} for k, row in enumerate(combo)]
        at = 2 if first else len(order) - 1
        fork_pairs = [(maps[k][fork], maps[at][fork]) if first else (maps[at][fork], maps[k][fork])
                      for k in ((0, 1) if first else (at + 1, at + 2))]
        shift = 2 if first else 0
        return fork_pairs, [(maps[k + shift][atom], maps[k + shift + 1][atom]) for k, atom in enumerate(path)]

    def flat(combo):
        two, rest = cited(combo)
        return _fixed([loc for row in (two + rest if first else rest + two) for loc in row])
    best, combos = _lowest_product(sets, flat)
    frames = []
    for combo in combos:
        two, rest = cited(combo)
        both = ':'.join(','.join(row) for row in two)
        words = [component_text(units[k].name) for k in (order if first else order[::-1])]
        line = words[0] + ''.join(f"-{','.join(row)}-{word}" for row, word in zip(rest, words[1:]))
        group = f'bis({component_text(units[ends[0]].name)})'
        text = f'{group}-{both}-{line}' if first else f'{line}-{both}-{group}'
        frames.append(_frame(core, units, sequence, dict(zip(sequence, combo)), f'{_SPIRO[len(joins)]}[{text}]', best))
    return frames


def _part(core, cores, members):
    """The part of a spiro system that the given units make."""
    atoms = tuple(sorted({i for k in members for i in cores[k].atoms}))
    return CoreGraph(atoms, {i: core.numbers[i] for i in atoms}, {i: core.bonding[i] for i in atoms},
                     tuple(edge for k in members for edge in cores[k].edges))


def _ringed(core, units, cores, joins, degree):
    """P-24.7.4: like components at every end of a spiro system that has its own name.

    The inner system is cited first, with its own numbering, and the ends
    follow with a multiplier.
    """
    ends = [k for k, count in enumerate(degree) if count == 1]
    inner = [k for k, count in enumerate(degree) if count > 1]
    if (len(ends) not in _GROUPS or len(inner) < 2 or units[ends[0]].rings < 2
            or len({(units[k].name, units[k].mancude) for k in ends}) != 1):
        return ()
    part = _part(core, cores, inner)
    frames = spiro_frames(part, tuple(units[k] for k in inner), tuple(cores[k] for k in inner))
    if not frames:
        return ()
    merged = all(units[k].rings == 1 for k in inner)   # one von Baeyer numbering, not one for each ring
    if any(frame.replacements for frame in frames):
        if not merged or nonstandard(part):
            return ()
        frames = lowest(frames, lambda frame: (frame.fixed, hetero_key(
            core.numbers, [(i, int(loc)) for i, loc in frame.locants])))
        frames = tuple(replace(frame, name=replacement_text(
            part, [(i, loc, int(loc)) for i, loc in frame.locants]) + frame.name, replacements=()) for frame in frames)
    first = min(frame.fixed for frame in frames)
    frames = [frame for frame in frames if frame.fixed == first]
    used = 1 if merged else len(inner)
    outer = {next(i for i, rows in joins.items() if k in rows): k for k in ends}
    if len(outer) != len(ends):
        return ()
    rows = {k: lowest(_rows(units[k]), lambda row, atom=atom: locant_key(dict(row)[atom])) for atom, k in outer.items()}
    name = component_text(units[ends[0]].name)
    best, result = None, []
    for frame in frames:
        located = dict(frame.locants)
        for order in permutations(outer):
            pairs = [(located[atom], prime(dict(rows[outer[atom]][0])[atom], used + n)) for n, atom in enumerate(order)]
            key = _fixed([loc for pair in pairs for loc in pair])
            if best is None or key < best:
                best, result = key, []
            if key != best:
                continue
            text = f"{frame.name}-{':'.join(','.join(pair) for pair in pairs)}-{_GROUPS[len(ends)]}({name})"
            for combo in product(*[rows[outer[atom]] for atom in order]):
                full = dict(located)
                for n, row in enumerate(combo):
                    for i, loc in row:
                        full.setdefault(i, prime(loc, used + n))
                result.append(Frame(f'{_SPIRO[len(ends)]}{{{text}}}', tuple(sorted(full.items())), (first, key), (),
                                    nonstandard(core) and tuple(nonstandard(core))))
                if len(result) > _MAX_ROWS:
                    return ()
    return tuple(result)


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
        text = leading_text(units[order[0]].name)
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
            if len(group) == 1 and group is arrangement[0]:
                text = leading_text(units[group[0][0]].name)
            return text if len(group) == 1 else f'{_GROUPS[len(group)]}({text})'
        middle = (component_text if central else leading_text)(units[center].name)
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
