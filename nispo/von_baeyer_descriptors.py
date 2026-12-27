"""Complete von Baeyer descriptors and numberings of one ring system (P-23.2).

Every admissible main ring, main bridge and set of secondary bridges is
enumerated on the bridgehead graph, so the choice follows the criteria in
their order instead of a first traversal:

* P-23.2.1/P-23.2.4: largest main ring, largest main bridge, most symmetrical
  division of the main ring;
* P-23.2.6.2: fewest dependent bridges, largest independent then dependent
  bridges;
* P-23.2.6.4: lowest bridgehead locants, first as one set, then as cited.

Heteroatoms, unsaturation and substituents do not enter; all numberings that
tie are returned for the later criteria (P-23.3, P-31.1.4).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

_MAX_RINGS = 12
_BUDGET = 300000


@dataclass(frozen=True, slots=True)
class VonBaeyer:
    descriptor: str                 # '[4.2.1.0^2,5]'
    rings: int
    numberings: tuple               # tuples of vertices; index 0 carries locant 1
    seniority: tuple                # P-44.2.2.2.5: descriptor numbers, superscripts


class _Budget(Exception):
    pass


def _segments(count, edges):
    """Bridgeheads and the paths of divalent atoms between them."""
    adjacency = [[] for _ in range(count)]
    for a, b in edges:
        adjacency[a].append(b)
        adjacency[b].append(a)
    if any(len(row) < 2 for row in adjacency):
        return None
    heads = [i for i in range(count) if len(adjacency[i]) > 2]
    if not heads:
        return None
    paths = []
    for head in heads:
        for following in adjacency[head]:
            path = [head, following]
            while len(adjacency[path[-1]]) == 2:
                a, b = adjacency[path[-1]]
                path.append(b if a == path[-2] else a)
            if path[-1] == head:
                return None  # A ring held by one atom is a spiro system.
            if (path[0], path[1:]) <= (path[-1], path[-2::-1]):
                paths.append(tuple(path))
    return adjacency, heads, sorted(set(paths))


def _cycles(heads, paths, spend):
    """Simple cycles as tuples of (path index, reversed) with their vertices."""
    at = {head: [] for head in heads}
    for index, path in enumerate(paths):
        at[path[0]].append((index, False, path[-1]))
        at[path[-1]].append((index, True, path[0]))
    rows = []
    for start in heads:
        stack = [(start, (), frozenset({start}))]
        while stack:
            current, used, seen = stack.pop()
            spend()
            for index, backwards, target in at[current]:
                if any(index == other for other, _ in used):
                    continue
                if target == start and used:
                    if used[0][0] < index:
                        rows.append(used + ((index, backwards),))
                elif target > start and target not in seen:
                    stack.append((target, used + ((index, backwards),), seen | {target}))
    return rows


def _walk(cycle, paths):
    vertices = []
    for index, backwards in cycle:
        path = paths[index][::-1] if backwards else paths[index]
        vertices.extend(path[:-1])
    return tuple(vertices)


def _bridge_paths(adjacency, attached, blocked, spend):
    """Paths between two attached vertices through vertices outside `blocked`."""
    rows = []
    for start in attached:
        stack = [(start,)]
        while stack:
            path = stack.pop()
            spend()
            for following in adjacency[path[-1]]:
                if following in attached and following > start:
                    rows.append(path + (following,))
                elif following not in blocked and following not in path:
                    stack.append(path + (following,))
    return rows


def _secondary(adjacency, main, covered_edges, remaining, spend):
    """All ways to add the remaining atoms and bonds as secondary bridges.

    A state lists (path, dependent) rows. Independent bridges join atoms of
    the main bicycle; a dependent bridge has an end on another secondary one.
    """
    total = {frozenset((a, b)) for a in range(len(adjacency)) for b in adjacency[a]}
    results = {}

    def extend(rows, covered, edges):
        spend()
        open_edges = total - edges
        if not open_edges:
            results[frozenset(path for path, _ in rows)] = rows
            return
        choices = []
        for start in covered:
            for first in adjacency[start]:
                if frozenset((start, first)) in edges:
                    continue
                stack = [(start, first)]
                while stack:
                    path = stack.pop()
                    spend()
                    if path[-1] in covered:
                        if path[-1] > start:
                            choices.append(path)
                        continue
                    for following in adjacency[path[-1]]:
                        if following not in path and frozenset((path[-1], following)) not in edges:
                            stack.append(path + (following,))
        # Every decomposition must cover one particular open bond; branching on
        # it alone visits each set of bridges without repeating their orders.
        reachable = {}
        for path in choices:
            for a, b in zip(path, path[1:]):
                reachable.setdefault(frozenset((a, b)), []).append(path)
        if not reachable:
            return
        bond = min(reachable, key=lambda edge: (len(reachable[edge]), sorted(edge)))
        for path in reachable[bond]:
            independent = path[0] in main and path[-1] in main
            extend(rows + ((path, not independent),), covered | set(path),
                   edges | {frozenset(pair) for pair in zip(path, path[1:])})

    extend((), frozenset(main), frozenset(covered_edges))
    return tuple(results.values())


def _classify(rows, main):
    """P-23.1: a bridge is dependent when a bridgehead lies on a secondary one."""
    return tuple(path for path, _ in rows if path[0] in main and path[-1] in main), tuple(
        path for path, _ in rows if not (path[0] in main and path[-1] in main))


def _numbered(ring, bridge, independent, dependent):
    """Numberings of one decomposition with their superscript keys."""
    size = len(ring)
    ends = (bridge[0], bridge[-1])
    at = {vertex: i for i, vertex in enumerate(ring)}
    rows = []
    for first, last in (ends, ends[::-1]):
        for step in (1, -1):
            around = [ring[(at[first] + step * k) % size] for k in range(size)]
            split = around.index(last)
            if split - 1 < size - split - 1:
                continue  # The longer segment is numbered first.
            order = around + list(bridge if bridge[0] == first else bridge[::-1])[1:-1]
            locant = {vertex: i + 1 for i, vertex in enumerate(order)}
            for complete in _number_secondary(order, locant, independent, dependent):
                rows.append(complete)
    return rows


def _number_secondary(order, locant, independent, dependent):
    """P-23.2.6.3: each bridge continues from the highest numbered bridgehead."""
    states = [(tuple(order), dict(locant))]
    for group in (independent, dependent):
        if not any(len(path) > 2 for path in group):
            continue
        finished, pending = [], [(state, tuple(path for path in group if len(path) > 2)) for state in states]
        while pending:
            (sequence, located), rest = pending.pop()
            if not rest:
                finished.append((sequence, located))
                continue
            ready = [path for path in rest if path[0] in located and path[-1] in located]
            if not ready:
                continue
            def heads(path):
                return tuple(sorted((located[path[0]], located[path[-1]]), reverse=True))
            top = max(heads(path) for path in ready)
            for path in ready:
                if heads(path) != top:
                    continue
                inner = path[1:-1] if located[path[0]] > located[path[-1]] else path[-2:0:-1]
                following = dict(located)
                for vertex in inner:
                    following[vertex] = len(following) + 1
                pending.append(((sequence + inner, following), tuple(p for p in rest if p is not path)))
        states = finished
    rows = []
    for sequence, located in states:
        def cited(group):
            return sorted((-(len(path) - 2), *sorted((located[path[0]], located[path[-1]]))) for path in group)
        bridges = cited(independent) + cited(dependent)
        superscripts = tuple(sorted(locant for row in bridges for locant in row[1:]))
        rows.append(((superscripts, tuple(locant for row in bridges for locant in row[1:])),
                     tuple((-size, a, b) for size, a, b in bridges), sequence))
    return rows


@lru_cache(maxsize=2048)
def von_baeyer(count, edges) -> VonBaeyer | None:
    """The preferred descriptor with every tied numbering, or None."""
    edges = tuple(sorted(tuple(sorted(edge)) for edge in edges))
    rings = len(edges) - count + 1
    if not 2 <= rings <= _MAX_RINGS:
        return None
    prepared = _segments(count, edges)
    if prepared is None:
        return None
    adjacency, heads, paths = prepared
    left = [_BUDGET]

    def spend():
        left[0] -= 1
        if left[0] < 0:
            raise _Budget

    try:
        cycles = {}
        for cycle in _cycles(heads, paths, spend):
            vertices = _walk(cycle, paths)
            cycles.setdefault(len(vertices), []).append(vertices)
        if not cycles:
            return None
        main_rows = {}
        for ring in cycles[max(cycles)]:
            on = frozenset(ring)
            used = {frozenset(pair) for pair in zip(ring, ring[1:] + ring[:1])}
            attached = sorted(on)
            for path in _bridge_paths(adjacency, attached, on, spend):
                if len(path) == 2 and frozenset(path) in used:
                    continue
                a, b = ring.index(path[0]), ring.index(path[-1])
                gap = abs(a - b)
                difference = abs(len(ring) - 2 * gap)
                main_rows.setdefault((-(len(path) - 2), difference), []).append((ring, path, used))
        if not main_rows:
            return None
        best, winners = None, []
        for ring, bridge, used in main_rows[min(main_rows)]:
            main = frozenset(ring) | frozenset(bridge)
            covered = used | {frozenset(pair) for pair in zip(bridge, bridge[1:])}
            for rows in _secondary(adjacency, main, covered, None, spend):
                independent, dependent = _classify(rows, main)
                key = (len(dependent), tuple(sorted(2 - len(path) for path in independent)),
                       tuple(sorted(2 - len(path) for path in dependent)))
                if best is None or key < best:
                    best, winners = key, []
                if key == best:
                    winners.append((ring, bridge, independent, dependent))
        numbered, lowest = [], None
        for ring, bridge, independent, dependent in winners:
            for key, bridges, sequence in _numbered(ring, bridge, independent, dependent):
                spend()
                if lowest is None or key < lowest:
                    lowest, numbered = key, []
                if key == lowest:
                    numbered.append((len(ring), len(bridge) - 2, bridges, sequence))
    except _Budget:
        return None
    if not numbered:
        return None
    ring_size, bridge_size, bridges, _ = numbered[0]
    difference = min(main_rows)[1]
    small = (ring_size - difference) // 2 - 1
    head = '.'.join(map(str, (ring_size - 2 - small, small, bridge_size)))
    body = ''.join(f'.{size}^{a},{b}' for size, a, b in bridges)
    return VonBaeyer(
        f'[{head}{body}]', rings, tuple(sorted({row[3] for row in numbered})),
        ((ring_size - 2 - small, small, bridge_size, *(size for size, _, _ in bridges)), *lowest))


def ring_word(rings):
    from .number_terms import basic_number_term

    return ('bi' if rings == 2 else basic_number_term(rings)) + 'cyclo'
