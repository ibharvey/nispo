"""Frames of cyclic, polycyclic and linear phanes (P-26, P-52.2.5).

Any ring unit with a hydride name may serve as an amplificant. The simplified
skeleton is a single ring, a von Baeyer or spiro system, or an unbranched
chain of at least seven nodes with four or more amplificants, two of them
terminal.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
from itertools import product

from .constants import MULT
from .number_terms import basic_number_term
from .phane_fused_units import enough_free_units
from .ring_frames import Frame, Skeleton, hydrogen_states, locant_key
from .ring_units import RING_ONIUM, CoreGraph, HETERO, ORDER, core_graph, keeps_ring_pi, nonstandard, ring_unit
from .spiro_frames import _monocyclic, component_text

_MAX_FRAMES = 6000
_MAX_LARGE = 6
# P-26.2.3.2: 'dioxana' would be read as an amplificant from dioxane, so oxane takes 'bis'.
_ONE_HETEROATOM = re.compile(r'(?:ox|thi|selen|tellur|az)(?:ir|et|ol|an|in|ep|oc|on|ec)')


@dataclass(frozen=True, slots=True)
class Phane:
    skeleton: object
    units: tuple          # (Unit, core)
    nodes: tuple          # atom index (chain) or ('u', k)
    near: dict            # node -> {node: atom of the first node that is bonded}
    cyclic: bool
    rings: int
    saturated: frozenset = frozenset()   # mancude atoms without a double bond in their unit


def _amplificant_text(name):
    text = component_text(name)
    return text.removesuffix('e') + 'a' if text else ''


def _amplificant(mol, core):
    """The unit of a ring system that may stand in a phane (P-26.2.2.2), or None.

    P-26.2.2.2.1 allows spiro alkanes, whose heteroatoms are 'a' prefixes of the phane;
    P-26.2.2.2.2 excludes spiro systems with a fused or bridged part.
    """
    unit = ring_unit(mol, core)
    if unit is None or unit.kind == 'von-baeyer' and not _connected_twice(core):
        unit = _spiro_alkane(core)
    if unit is None or not _amplificant_text(unit.name) or unit.spent or unit.vague:
        return None
    return unit


def _connected_twice(core):
    """Whether no single atom holds the ring system together."""
    return len(_blocks(len(core.atoms), tuple((core.atoms.index(a), core.atoms.index(b)) for a, b in core.edges))) == 1


def _spiro_alkane(core):
    from .number_terms import basic_number_term as term
    from .ring_units import Unit

    place = {i: k for k, i in enumerate(core.atoms)}
    parts = []
    for rows in _blocks(len(core.atoms), tuple((place[a], place[b]) for a, b in core.edges)):
        atoms = tuple(sorted({core.atoms[i] for edge in rows for i in edge}))
        if len(atoms) != len(rows):
            return None
        parts.append(CoreGraph(atoms, core.numbers, core.bonding, tuple(
            (core.atoms[a], core.atoms[b]) for a, b in rows)))
    if len(parts) < 2:
        return None
    where = {}
    for k, part in enumerate(parts):
        for i in part.atoms:
            where.setdefault(i, []).append(k)
    carbon = CoreGraph(core.atoms, dict.fromkeys(core.atoms, 6), dict.fromkeys(core.atoms, 4), core.edges)
    parts = [CoreGraph(part.atoms, carbon.numbers, carbon.bonding, part.edges) for part in parts]
    frames = _monocyclic(carbon, parts, {i: tuple(rows) for i, rows in where.items() if len(rows) > 1})
    if not frames or not term(len(core.atoms)):
        return None
    rows = tuple(frame.locants for frame in frames)
    return Unit(frames[0].name, False, rows, any(z != 6 for z in core.numbers.values()), 'spiro', len(parts),
                skeletal=rows)


def _contract(mol, atoms, groups):
    """Simplified graph after replacing each atom group by one node."""
    where = {}
    for k, group in enumerate(groups):
        for i in group:
            where[i] = ('u', k)
    near = {where.get(i, i): {} for i in atoms}
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a not in atoms or b not in atoms:
            continue
        one, two = where.get(a, a), where.get(b, b)
        if one == two:
            continue
        if two in near[one]:
            return None  # Two bonds between the same nodes: not a phane skeleton.
        near[one][two] = a
        near[two][one] = b
    return near


def _phane(mol, near, groups, cyclic, rings):
    units = []
    for group in groups:
        core = core_graph(mol, group)
        unit = _amplificant(mol, core) if core is not None else None
        if unit is None:
            return None
        units.append((unit, core))
    atoms, mancude, degree, bonding, numbers, edges, links = set(), set(), Counter(), {}, {}, [], []
    bridge, apart = set(), set()
    for unit, core in units:
        atoms |= set(core.atoms)
        bonding.update(core.bonding)
        numbers.update(core.numbers)
        edges.extend(core.edges)
        if unit.mancude:
            # P-25.4.3.2.2: indicated hydrogen belongs to the fused atoms, not to the bridges.
            mancude |= set(core.atoms) - set(unit.bridge) | set(unit.open)
            apart |= {edge for edge in core.edges if len(set(edge) & set(unit.open)) == 1}
        bridge |= set(unit.bridge)
        for a, b in core.edges:
            degree[a] += 1
            degree[b] += 1
        for head in unit.filled:
            degree[head] += 1
    for node in near:
        if isinstance(node, tuple):
            continue
        atom = mol.GetAtomWithIdx(node)
        number = atom.GetAtomicNum()
        if number != 6 and number not in HETERO:
            return None
        atoms.add(node)
        # P-73.4: 'ium' is added to the phane with the neutral atom in its chain.
        numbers[node], bonding[node] = number, atom.GetTotalValence() - atom.HasProp(RING_ONIUM)
    pyrroles = cyclic and len(units) == 4 and all(
        sorted(core.numbers.values()) == [6, 6, 6, 6, 7] and len(core.edges) == 5 for _unit, core in units)
    for node, row in near.items():
        for other, i in row.items():
            j = near[other][node]
            if i > j:
                continue
            bond = mol.GetBondBetweenAtoms(i, j)
            # P-31.1.6.1: 6(7^5)-ene. A mancude ring has no such bond; hydrogenated tetrapyrroles keep other names.
            mancude_end = pyrroles or any(isinstance(end, tuple) and units[end[1]][0].mancude for end in (node, other))
            if (isinstance(node, tuple) or isinstance(other, tuple)) and bond.GetBondTypeAsDouble() not in (
                    (1,) if mancude_end else (1, 2)):
                return None
            links.append((i, j))
    skeleton = Skeleton(frozenset(atoms), frozenset(mancude), dict(degree), bonding, numbers,
                        tuple(edges + links), frozenset(links) | {(b, a) for a, b in links},
                        frozenset(bridge), apart=frozenset(apart))
    double = set()
    for a, b in edges:
        if mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() > 1 and all(
                not mol.GetAtomWithIdx(i).GetIsAromatic() or keeps_ring_pi(mol.GetAtomWithIdx(i), bonding[i])
                for i in (a, b)):
            double |= {a, b}
    return Phane(skeleton, tuple(units), tuple(near), near, cyclic,
                 rings + sum(unit.rings for unit, _ in units), frozenset(mancude - double))


def _indicated_choices(phane, unit, core):
    """Atoms of one amplificant that can hold its indicated hydrogen."""
    inside = frozenset(core.atoms)
    if not unit.mancude or unit.bridge or not inside & phane.saturated:
        return ()
    whole = phane.skeleton
    part = Skeleton(inside, inside, {i: whole.degree[i] for i in inside}, {i: whole.bonding[i] for i in inside},
                    {i: whole.numbers[i] for i in inside}, core.edges)
    return tuple({state.indicated for state in hydrogen_states(part, inside - phane.saturated, {})})


def _basis(core):
    from rdkit import Chem

    graph, position = Chem.RWMol(), {}
    for i in core.atoms:
        position[i] = graph.AddAtom(Chem.Atom(6))
    for a, b in core.edges:
        graph.AddBond(position[a], position[b], Chem.BondType.SINGLE)
    return [tuple(core.atoms[i] for i in ring) for ring in Chem.GetSSSR(graph)]


def cyclic_phanes(mol, atoms):
    """Phane readings of one ring system (P-52.2.5.1)."""
    core = core_graph(mol, atoms)
    if core is None or len(core.edges) - len(core.atoms) < 2:
        return None
    if len(core.atoms) < 10:
        return None
    rings = sorted(_basis(core), key=len)
    found = []
    for large in range(1, min(len(rings) - 1, _MAX_LARGE + 1)):
        kept, big = rings[:-large], rings[-large:]
        if len(kept) < 2 or len(big[0]) < 9:
            continue
        groups = []
        for ring in map(set, kept):
            joined = [group for group in groups if group & ring]
            groups = [group for group in groups if not group & ring] + [set().union(ring, *joined)]
        if len(groups) < 2:
            continue
        near = _contract(mol, frozenset(core.atoms), groups)
        if near is None or len(near) < 6:
            continue
        bonds = sum(map(len, near.values())) // 2
        if bonds - len(near) + 1 != large or any(len(row) < 2 for row in near.values()):
            continue
        # A unit held twice at one atom is a spiro ring.
        if any(len(set(near['u', k].values())) != len(near['u', k]) for k in range(len(groups))):
            continue
        phane = _phane(mol, near, groups, True, large)
        if phane is not None and enough_free_units(phane):
            found.append(phane)
    # Most amplificants, then most mancude ones, then the simpler skeleton.
    return min(found, default=None, key=lambda phane: (
        -len(phane.units), -sum(unit.mancude for unit, _ in phane.units), phane.rings))


_MAX_PATHS = 4000


def linear_phanes(mol, systems, counted=None, root=None):
    """The senior unbranched phanes between terminal ring systems (P-52.2.5.1 (2), P-52.2.5.3).

    P-44.1.1 comes first: most suffix groups, `counted` for a set of atoms; then the order of
    P-44.2.2.2.6. A phane that is a prefix holds the ring atom `root`. No mancude ring is asked for:
    that is a condition for cyclic phanes only (P-52.2.5.1 (1)).
    """
    cores = [frozenset(atoms) for atoms in systems]
    if len(cores) < 4:
        return ()
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    near = _contract(mol, heavy, cores)
    if near is None:
        return ()
    paths = _terminal_paths(mol, near)
    if root is not None:
        held = next((('u', k) for k, atoms in enumerate(cores) if root in atoms), None)
        paths = [path for path in paths if held in path]
    if not paths or len(paths) > _MAX_PATHS:
        return ()
    units = {}
    for k in {node[1] for path in paths for node in path if isinstance(node, tuple)}:
        core = core_graph(mol, cores[k])
        unit = _amplificant(mol, core) if core is not None else None
        units[k] = (unit, core, _amplificant_rank(unit, core)[:-1]) if unit is not None else None
    paths = [path for path in paths if all(units[node[1]] for node in path if isinstance(node, tuple))]
    if not paths:
        return ()
    if counted is not None:
        counts = []
        for path in paths:
            atoms = frozenset().union(*(cores[n[1]] if isinstance(n, tuple) else {n} for n in path))
            counts.append(counted(atoms))
        most = max(counts)
        paths = [path for path, count in zip(paths, counts) if count == most]
    keys = [_path_seniority([units[node[1]][2] if isinstance(node, tuple) else None for node in path])
            for path in paths]
    first = min(keys)
    rows = []
    for path, key in zip(paths, keys):
        if key != first:
            continue
        phane = _phane(mol, *_path_graph(near, path, cores), False, 0)
        if phane is None:
            return ()
        rows.append(phane)
    if len(rows) > 1:
        keys = [_attachment_seniority(mol, phane) for phane in rows]
        rows = [phane for phane, key in zip(rows, keys) if key == min(keys)]
    return tuple(rows)


def _terminal_paths(mol, near):
    """Node paths of four or more ring systems and seven or more nodes, each once.

    The contracted graph is a forest without the ring systems that are left out. Each ring system
    within a path is held at two different atoms, and by single bonds.
    """
    units = [node for node in near if isinstance(node, tuple)]
    found = []

    def joined(node, other):
        if not isinstance(node, tuple) and not isinstance(other, tuple):
            return True
        return mol.GetBondBetweenAtoms(near[node][other], near[other][node]).GetBondTypeAsDouble() in (1, 2)

    for start in units:
        stack = [((start,), 1)]
        while stack:
            path, count = stack.pop()
            last = path[-1]
            if count >= 4 and len(path) >= 7 and isinstance(last, tuple) and start < last:
                found.append(path)
            for node in near[last]:
                if node in path[-2:] or not joined(last, node) or len(path) > 1 and isinstance(
                        last, tuple) and near[last][node] == near[last][path[-2]]:
                    continue
                if not isinstance(node, tuple) and (mol.GetAtomWithIdx(node).GetDegree() < 2 or mol.GetAtomWithIdx(
                        node).IsInRing() or (
                        mol.GetAtomWithIdx(node).GetAtomicNum() != 6
                        and mol.GetAtomWithIdx(node).GetAtomicNum() not in HETERO)):
                    continue
                stack.append((path + (node,), count + isinstance(node, tuple)))
            if len(found) > _MAX_PATHS:
                return found
    return found


def _path_graph(near, path, cores):
    """(simplified graph, atoms of its superatoms) for one path."""
    renamed, used = {}, []
    for node in path:
        if isinstance(node, tuple):
            renamed[node] = ('u', len(used))
            used.append(cores[node[1]])
        else:
            renamed[node] = node
    inside = {renamed[node]: {} for node in path}
    for a, b in zip(path, path[1:]):
        inside[renamed[a]][renamed[b]] = near[a][b]
        inside[renamed[b]][renamed[a]] = near[b][a]
    return inside, used


def _path_seniority(ranks):
    """P-44.2.2.2.6 (a) to (f) for one path; None stands for a chain atom."""
    def places(row):
        found = {}
        for place, rank in enumerate(row):
            if rank is not None:
                found.setdefault(rank, []).append(place)
        cited = tuple(tuple(rows) for _, rows in sorted(found.items()))
        return tuple(sorted(place for rows in cited for place in rows)), cited

    whole, cited = min(places(ranks), places(ranks[::-1]))
    present = sorted(rank for rank in ranks if rank is not None)
    # A longer row of amplificants is senior to its own beginning.
    return tuple((0, rank) for rank in present) + ((1, ()),), -len(ranks), cited[0], whole, cited


def _attachment_seniority(mol, phane):
    """P-44.2.2.2.6 (g) to (j), then the number of multiple bonds (P-44.4.1.1, P-44.4.1.2)."""
    # The attachment locants are the same in all numberings of one direction.
    frames = [frame for k in range(2) for frame in phane_frames(phane, {k: [0] * len(phane.units)})]
    chain = [i for i in phane.nodes if not isinstance(i, tuple) and phane.skeleton.numbers[i] != 6]
    first = min((frame.fixed for frame in frames), default=())
    places = min((_cited_attachments(phane, dict(frame.locants)) for frame in frames if frame.fixed == first),
                 key=lambda row: (sorted(row), row), default=[])
    kinds = Counter(phane.skeleton.numbers[i] for i in chain)
    double = triple = 0
    for a, b in phane.skeleton.edges:
        bond = mol.GetBondBetweenAtoms(a, b)
        double += 0 if bond.GetIsAromatic() else bond.GetBondTypeAsDouble() == 2
        triple += bond.GetBondTypeAsDouble() == 3
    aromatic = sum(mol.GetAtomWithIdx(i).GetIsAromatic() and keeps_ring_pi(
        mol.GetAtomWithIdx(i), phane.skeleton.bonding[i]) for i in phane.skeleton.atoms)
    double += aromatic // 2
    return (tuple(sorted(places)), tuple(places), -len(chain), tuple(-kinds[z] for z in HETERO),
            -double - triple, -double)


def _cited_attachments(phane, located):
    """The attachment locants of every superatom in their order of citation."""
    rows = {}
    for k, (unit, core) in enumerate(phane.units):
        ends = sorted((int(located[other].partition('^')[0]) if not isinstance(other, tuple) else int(
            located[phane.near[other]['u', k]].partition('^')[0]), located[atom].partition('^')[2])
                      for other, atom in phane.near['u', k].items())
        number = int(located[core.atoms[0]].partition('^')[0])
        rows.setdefault((_amplificant_rank(unit, core), tuple(loc for _, loc in ends)), []).append(number)
    return [locant_key(loc) for (_, ends), numbers in sorted(
                rows.items(), key=lambda row: (row[0][0], sorted(row[1]))) for _ in numbers for loc in ends]


def _unit_seniority(unit, core):
    from .parent_selection import ring_seniority_key

    return (*ring_seniority_key(tuple(sorted(Counter(core.numbers.values()).items())), unit.rings),
            not unit.mancude)


def _amplificant_rank(unit, core):
    """P-26.5.4.2: a ring that takes 'a' prefixes ranks as the carbocycle that the phane name cites (P-26.2.2.3)."""
    if not unit.replacements:
        return _unit_seniority(unit, core)
    from .parent_selection import ring_seniority_key

    return *ring_seniority_key(((6, len(core.numbers)),), unit.rings), not unit.mancude


def _skeleton_numberings(phane):
    """(text before the numerical term, {node: number}) rows."""
    nodes = phane.nodes
    if not phane.cyclic:
        order = [next(node for node in nodes if len(phane.near[node]) == 1)]
        while len(order) < len(nodes):
            order.append(next(node for node in phane.near[order[-1]] if node not in order))
        return '', [{node: k + 1 for k, node in enumerate(row)} for row in (order, order[::-1])]
    position = {node: k for k, node in enumerate(nodes)}
    edges = tuple(sorted({tuple(sorted((position[a], position[b]))) for a in nodes for b in phane.near[a]}))
    if len(edges) == len(nodes):
        order = [nodes[0], next(iter(phane.near[nodes[0]]))]
        while len(order) < len(nodes):
            order.append(next(node for node in phane.near[order[-1]] if node != order[-2]))
        size = len(order)
        return 'cyclo', [{order[(start + step * k) % size]: k + 1 for k in range(size)}
                         for start in range(size) for step in (1, -1)]
    joined = [k for k, node in enumerate(nodes) if len(phane.near[node]) == 4]
    if joined:
        cycles = _blocks(len(nodes), edges)
        if len(cycles) < 2:
            return None
        whole = CoreGraph(tuple(range(len(nodes))), dict.fromkeys(range(len(nodes)), 6), {}, edges)
        parts = [CoreGraph(tuple(sorted({i for edge in rows for i in edge})), {}, {}, tuple(rows)) for rows in cycles]
        where = {}
        for k, part in enumerate(parts):
            for i in part.atoms:
                where.setdefault(i, []).append(k)
        if any(len(part.atoms) != len(part.edges) for part in parts):
            return None
        frames = _monocyclic(CoreGraph(whole.atoms, whole.numbers, dict.fromkeys(whole.atoms, 4), edges),
                             parts, {i: tuple(rows) for i, rows in where.items() if len(rows) > 1})
        if not frames:
            return None
        head = frames[0].name[:frames[0].name.index(']') + 1]
        return head, [{nodes[i]: int(loc) for i, loc in frame.locants} for frame in frames]
    from .von_baeyer_descriptors import ring_word, von_baeyer

    result = von_baeyer(len(nodes), edges)
    if result is None:
        return None
    return ring_word(result.rings) + result.descriptor, [
        {nodes[i]: k + 1 for k, i in enumerate(order)} for order in result.numberings]


def _blocks(count, edges):
    """Edge sets of the 2-connected parts of a small graph."""
    adjacency = {i: [] for i in range(count)}
    for a, b in edges:
        adjacency[a].append(b)
        adjacency[b].append(a)
    blocks = []
    order, low, stack = {}, {}, []

    def visit(node, parent):
        order[node] = low[node] = len(order)
        for other in adjacency[node]:
            if other == parent:
                continue
            if other in order:
                if order[other] < order[node]:
                    stack.append((node, other))
                    low[node] = min(low[node], order[other])
                continue
            stack.append((node, other))
            visit(other, node)
            low[node] = min(low[node], low[other])
            if low[other] >= order[node]:
                rows = []
                while True:
                    edge = stack.pop()
                    rows.append(edge)
                    if edge == (node, other):
                        break
                blocks.append(rows)
    visit(0, None)
    return blocks


def phane_frames(phane, picked=None):
    """The numberings of a phane between which its groups decide; `picked` holds, for each direction of
    the skeleton, one place in the list of numberings for every amplificant.
    """
    prepared = _skeleton_numberings(phane)
    if prepared is None:
        return ()
    head, numberings = prepared
    term = basic_number_term(len(phane.nodes))
    if not term:
        return ()
    ranks = [_amplificant_rank(unit, core) for unit, core in phane.units]
    texts = [_amplificant_text(unit.name) for unit, _ in phane.units]
    # Superatoms first as one set, then by seniority of their rings (P-26.4.2.1).
    def first(numbers):
        rows = {}
        for k, rank in enumerate(ranks):
            rows.setdefault(rank, []).append(numbers['u', k])
        return (tuple(sorted(number for row in rows.values() for number in row)),
                tuple(tuple(sorted(row)) for _, row in sorted(rows.items())))
    lowest = min(map(first, numberings))
    frames, best = [], None
    replaced = {i for i in phane.nodes if not isinstance(i, tuple) and phane.skeleton.numbers[i] != 6}
    chain = tuple(replaced)
    marks = []
    for unit, core in phane.units:
        if unit.replacements:
            replaced |= {i for i in core.atoms if core.numbers[i] != 6}
        else:
            marks.extend(nonstandard(core))
    hydrogen = [_indicated_choices(phane, unit, core) for unit, core in phane.units]
    for direction, numbers in enumerate(numberings):
        if first(numbers) != lowest or picked is not None and direction not in picked:
            continue
        choices, attached, unsymmetrical = [], [], {}
        for k, (unit, _) in enumerate(phane.units):
            ends = [atom for _, atom in sorted((numbers[other], atom) for other, atom in phane.near['u', k].items())]
            rows, value, low = [], None, None
            for row in unit.skeletal or unit.numberings:
                located = dict(row)
                directed = tuple(locant_key(located[i]) for i in ends)
                # P-14.7.1: indicated hydrogen before the attachments.
                cited = min((tuple(sorted(locant_key(located[i]) for i in atoms)) for atoms in hydrogen[k]), default=())
                if low is None or cited < low:
                    low, value, rows = cited, None, []
                if cited > low:
                    continue
                key = (tuple(sorted(directed)), directed)
                if value is None or key < value:
                    value, rows = key, []
                if key == value:
                    rows.append((located, tuple(located[i] for i in ends)))
            choices.append(rows)
            attached.append(value)
            if not any(tuple(locant_key(dict(row)[i]) for i in ends) == value[1][::-1]
                       for row in unit.skeletal or unit.numberings):
                unsymmetrical[k] = value[1]
        by_rank = {}
        for k, rank in enumerate(ranks):
            by_rank.setdefault(rank, []).append((numbers['u', k], attached[k][0]))
        # P-26.4.2.3: a single unsymmetrical amplificant beside identical ones.
        single = [directed for k, directed in unsymmetrical.items() if ranks.count(ranks[k]) == 1]
        fixed = (lowest, tuple(tuple(ends for _, ends in sorted(rows)) for _, rows in sorted(by_rank.items())),
                 single[0] if len(single) == 1 else (),
                 tuple(value[1] for _, value in sorted((numbers['u', k], value) for k, value in enumerate(attached))),
                 # P-26.5.4.1: heteroatoms of the phane skeleton precede those inside amplificants.
                 tuple(sorted(numbers[i] for i in chain)),
                 tuple(sorted((ORDER[phane.skeleton.numbers[i]], numbers[i]) for i in chain)))
        if best is None or fixed < best:
            best, frames = fixed, []
        if fixed != best:
            continue
        if picked is not None:
            choices = [rows[k:k + 1] for k, rows in zip(picked[direction], choices)]
        size = 1
        for rows in choices:
            size *= len(rows)
        if size > _MAX_FRAMES:
            return ()
        for combo in product(*choices):
            located = {node: str(number) for node, number in numbers.items() if not isinstance(node, tuple)}
            groups = {}
            for k, (row, ends) in enumerate(combo):
                number = numbers['u', k]
                located.update({i: f'{number}^{loc}' for i, loc in row.items()})
                groups.setdefault((ranks[k], texts[k]), {}).setdefault(ends, []).append(number)
            parts = []
            for (_, text), rows in sorted(groups.items()):
                cited = ','.join(','.join(map(str, places)) + '(' + ','.join(ends) + ')' for places, ends in sorted(
                    (sorted(places), ends) for ends, places in rows.items()))
                count = sum(map(len, rows.values()))
                parts.append(cited + '-' + _multiplied(text, count))
            name = '-'.join(parts) + head + term + 'phane'
            frames.append(Frame(name, tuple(sorted(located.items())), fixed, tuple(sorted(replaced)), tuple(marks)))
    return tuple(frames)


def narrowed_frames(phane, ranked):
    """The best numberings of a phane with too many of them, found for one amplificant after another.

    Locants are compared superatom by superatom (P-26.4.3.2), so that the choice within one amplificant
    does not depend on the others. `ranked` gives (criteria, name) for frames.
    """
    prepared = _skeleton_numberings(phane)
    if prepared is None:
        return ()
    found = []
    for direction in range(len(prepared[1])):
        picks = [0] * len(phane.units)
        if not phane_frames(phane, {direction: picks}):
            continue
        for k, (unit, _) in enumerate(phane.units):
            rows = []
            for place in range(len(unit.skeletal or unit.numberings)):
                frames = phane_frames(phane, {direction: [*picks[:k], place, *picks[k + 1:]]})
                if not frames:
                    break
                criteria, name = ranked(frames)
                if name:
                    rows.append((criteria, place))
            if not rows:
                return ()
            picks[k] = min(rows)[1]
        found.extend(phane_frames(phane, {direction: picks}))
    return tuple(found)


def _multiplied(text, count):
    if count == 1:
        return text
    if text[0] in '[0123456789' or '[' in text or _ONE_HETEROATOM.match(text):
        from .formatting import COMPLEX_MULT
        return (COMPLEX_MULT.get(count) or MULT[count] + 'kis') + f'({text})'
    return MULT[count] + text
