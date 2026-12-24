"""Two fused monocycles, and dibenzo heteroles, with rarer elements (P-25.3.1).

Both rings are named by the Hantzsch-Widman system or by retained names. The
fusion prefix, the letters and the numbering of the bicycle follow P-25.3.1.3
and P-25.3.3.1: germolo[2,3-b]silole.
"""
from __future__ import annotations

import re

from .constants import ROOTS

# P-25.3.1.3 order of the heteroatoms, nitrogen being chosen first.
_BASE = (7, 9, 17, 35, 53, 8, 16, 34, 52, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81)
_NUMBERING = (9, 17, 35, 53, 8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81)
_RETAINED = {'pyridine': 'pyrido', 'furan': 'furo', 'thiophene': 'thieno', 'imidazole': 'imidazo',
             'pyrimidine': 'pyrimido', 'pyrrole': 'pyrrolo', 'pyrazole': 'pyrazolo',
             'pyridazine': 'pyridazino', 'pyrazine': 'pyrazino', 'pyran': 'pyrano',
             'thiopyran': 'thiopyrano', 'selenophene': 'selenopheno'}


def fused_numberings(numbers, neighbours, rings, ring_name):
    """[(name, {atom: locant})] or () when the system is not covered here.

    ``numbers`` maps atoms to elements and ``ring_name`` names one numbered
    monocycle (P-22.2) from its elements.
    """
    if len(rings) == 2:
        return _two_rings(numbers, neighbours, rings, ring_name)
    if len(rings) == 3:
        return _dibenzo(numbers, neighbours, rings, ring_name)
    return ()


def _cycle(ring, neighbours):
    path = [min(ring)]
    while len(path) < len(ring):
        path.append(next(n for n in neighbours[path[-1]] if n in ring and n not in path))
    return path


def _numberings(ring, numbers, neighbours):
    """Every permitted numbering of one ring as an isolated component."""
    cycle, best, rows = _cycle(ring, neighbours), None, []
    for shift in range(len(cycle)):
        turned = cycle[shift:] + cycle[:shift]
        for sequence in (turned, turned[:1] + turned[:0:-1]):
            places = [(_NUMBERING.index(numbers[a]), k) for k, a in enumerate(sequence, 1)
                      if numbers[a] != 6]
            first = _NUMBERING.index(numbers[sequence[0]]) if numbers[sequence[0]] != 6 else 99
            key = (first if places else 0, tuple(k for _, k in places), tuple(sorted(places)))
            if best is None or key < best:
                best, rows = key, []
            if key == best:
                rows.append(sequence)
    return best, rows


def _component(ring, numbers, neighbours, ring_name):
    key, rows = _numberings(ring, numbers, neighbours)
    elements = [numbers[a] for a in rows[0]]
    if set(elements) == {6}:
        return '', key, rows
    return ring_name(elements), key, rows


def _prefix(name, size, elements):
    if set(elements) == {6}:
        return 'benzo' if size == 6 else 'cyclo' + ROOTS[size] + 'a'
    if name in _RETAINED:
        return _RETAINED[name]
    return re.sub(r'^([\d,]+)-', r'[\1]', name.removesuffix('e') + 'o')


def _seniority(elements, key):
    hetero = [n for n in elements if n != 6]
    if not hetero:
        return (99, -len(elements))
    return (min(_BASE.index(n) for n in hetero), -len(elements), -len(hetero), -len(set(hetero)),
            tuple(sorted(_NUMBERING.index(n) for n in hetero)), key[1], key[2])


def _two_rings(numbers, neighbours, rings, ring_name):
    shared = set(rings[0]) & set(rings[1])
    if len(shared) != 2 or min(map(len, rings)) < 5 or max(map(len, rings)) > 10:
        return ()
    parts = []
    for ring in rings:
        name, key, rows = _component(ring, numbers, neighbours, ring_name)
        elements = [numbers[a] for a in ring]
        parts.append((_seniority(elements, key), name, rows, elements))
    parts.sort(key=lambda p: p[0])
    (_, base, base_rows, _), (_, other, other_rows, elements) = parts
    if not base or set(elements) != {6} and not other:
        return ()
    choices = []
    for sequence in base_rows:
        size = len(sequence)
        for k in range(size):
            pair = sequence[k], sequence[(k + 1) % size]
            if set(pair) != shared:
                continue
            for attached in other_rows:
                where = tuple(attached.index(a) + 1 for a in pair)
                choices.append((k, tuple(sorted(where)), where))
    letter, _, where = min(choices)
    prefix = _prefix(other, len(elements), elements)
    if set(elements) == {6}:
        bridge = f'[{chr(97 + letter)}]'
        if prefix == 'benzo':
            return ()               # P-25.2.2.4 names benzo heterocycles
    else:
        bridge = f'[{where[0]},{where[1]}-{chr(97 + letter)}]'
    # P-25.2.1, Table 2.8: phosphorus and arsenic analogues of indolizine and quinolizine.
    hetero = [a for a in set().union(*rings) if numbers[a] != 6]
    if len(hetero) == 1 and hetero[0] in shared and numbers[hetero[0]] in (15, 33):
        stem = {(5, 6): 'indolizine', (6, 6): 'inolizine'}.get(tuple(sorted(map(len, rings))))
        if stem:
            name = {15: 'phosph', 33: 'ars'}[numbers[hetero[0]]] + stem
            return tuple((name, row) for row in _perimeter(
                numbers, neighbours, set().union(*rings), shared))
    name = prefix + bridge + re.sub(r'^([\d,]+)-', r'[\1]', base)
    return tuple((name, row) for row in _perimeter(numbers, neighbours, set().union(*rings), shared))


def _perimeter(numbers, neighbours, core, junctions, edges=None, barred=()):
    """P-25.3.3.1: low locants to heteroatoms, then to fusion carbon atoms."""
    inner = edges or {frozenset(junctions)}
    best, rows = None, []
    for junction in junctions:
        for start in neighbours[junction]:
            if start not in core or start in junctions or start in barred:
                continue
            path, last = [start], junction
            while len(path) < len(core):
                step = [n for n in neighbours[path[-1]] if n in core and n != last
                        and frozenset((n, path[-1])) not in inner]
                last = path[-1]
                path.append(step[0])
            locants, count, letter = {}, 0, 0
            for atom in path:
                if atom in junctions and numbers[atom] == 6:
                    locants[atom] = f'{count}{chr(97 + letter)}'
                    letter += 1
                else:
                    count, letter = count + 1, 0
                    locants[atom] = str(count)

            def cited(test):
                return tuple(sorted((int(re.match(r'\d+', locants[a])[0]), locants[a])
                                    for a in path if test(a)))
            key = (cited(lambda a: numbers[a] != 6),
                   tuple(cited(lambda a, e=e: numbers[a] == e) or ((99, ''),) for e in _NUMBERING),
                   cited(lambda a: a in junctions and numbers[a] == 6))
            if best is None or key < best:
                best, rows = key, []
            if key == best and locants not in rows:
                rows.append(locants)
    return rows


def _dibenzo(numbers, neighbours, rings, ring_name):
    """Dibenzo[b,d]borole: two benzene rings on the free bonds of a heterole."""
    rings = [set(r) for r in rings]
    middle = [r for r in rings if len(r) == 5 and sum(numbers[a] != 6 for a in r) == 1
              and all(len(r & o) == 2 for o in rings if o is not r)]
    outer = [r for r in rings if len(r) == 6 and all(numbers[a] == 6 for a in r)]
    if len(middle) != 1 or len(outer) != 2 or outer[0] & outer[1]:
        return ()
    hetero = next(a for a in middle[0] if numbers[a] != 6)
    if any(hetero in r for r in outer):
        return ()
    name = _component(middle[0], numbers, neighbours, ring_name)[0]
    pairs = [frozenset(middle[0] & r) for r in outer]
    junctions = set().union(*pairs)
    return tuple(('dibenzo[b,d]' + name, row) for row in _perimeter(
        numbers, neighbours, set().union(*rings), junctions, set(pairs), middle[0]))
