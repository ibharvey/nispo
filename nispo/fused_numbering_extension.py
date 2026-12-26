"""P-25.3.3 numberings of fused systems outside the drawn templates.

Orientation (P-25.3.2.3) depends on ring sizes and fusion bonds only, not on
the elements. Systems whose heteroatoms the drawing search does not admit are
therefore drawn as carbon skeletons. Three rings need no drawing: the numbering
starts in an end ring, which stands uppermost and farthest to the right, and the
distance between the two fusion bonds of the middle ring gives the direction.
"""
from __future__ import annotations

from collections import Counter

_LARGEST_DRAWN = 8
_PAIRS = ((0, 1), (0, 2), (1, 2))


def numberings(numbers, edges, faces):
    """Tied locant rows of the skeleton, or () when its orientation is not settled."""
    from rdkit import Chem
    from .catacondensed_numbering import PeripheralOrientationSeed, _number_seed
    from .fused_system_parents import _skeleton

    owners = Counter(frozenset(edge) for edge in edges for face in faces if set(edge) <= face)
    if set(owners.values()) - {1, 2} or len(owners) != len(edges):
        return ()
    outer = frozenset(edge for edge, count in owners.items() if count == 1)
    rim = _rim(outer)
    if rim is None:
        return ()
    groups = (_three_rings(rim, faces, owners) if len(faces) == 3
              else (straight_row(rim, faces) or _drawn(edges, faces, len(numbers)),))
    if not groups or not all(groups):
        return ()
    mol = _skeleton(numbers, edges, Chem)
    core = frozenset(range(len(numbers)))
    owned = {i: {k for k, face in enumerate(faces) if i in face} for i in core}
    interior = core - frozenset(rim)
    found = set()
    for group in groups:
        rows = [row for order in group for row in _number_seed(
            mol, core, owned, outer, PeripheralOrientationSeed(order, 'P-25.3.3.1.1'), interior=interior)]
        if not rows:
            return ()
        best = min(row.criterion_key for row in rows)
        found.add((best, frozenset(tuple(loc for _, loc in sorted(row.atom_locants))
                                   for row in rows if row.criterion_key == best)))
    if len({best for best, _ in found}) != 1:
        return ()
    return tuple(sorted(min((rows for _, rows in found), key=len)))


def decided(mol, drawing):
    """Whether the locants from a drawing hold for every admissible ring shape.

    A row of three rings fixes the axis through the middle one, whatever the
    outline of a large ring beside it. Three rings with a shorter row are decided
    only when the lowest locants over all starts and directions round the rim
    are those of the drawing.
    """
    from .catacondensed_numbering import PeripheralOrientationSeed, _number_seed
    from .fused_system_parents import _interior, equal_rows, settled_drawing

    if settled_drawing(drawing):
        return True
    if equal_rows(drawing.graph_frontier.ring_faces):
        return False
    if len(drawing.graph_frontier.ring_faces) > 3:
        # The heptagon that settled_drawing excludes never lies in such a row.
        return all(candidate.horizontal_row_count > 2 for candidate in drawing.candidates)
    if any(atom.GetDegree() > 3 for atom in mol.GetAtoms()):
        return False
    faces = tuple(map(frozenset, drawing.graph_frontier.ring_faces))
    edges = [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds()]
    outer = frozenset(edge for edge in map(frozenset, edges) if sum(edge <= face for face in faces) == 1)
    rim = _rim(outer)
    if rim is None:
        return False
    owned = {i: {k for k, face in enumerate(faces) if i in face} for i in range(mol.GetNumAtoms())}
    interior = _interior(edges, faces)
    ranks = tuple(mol.GetAtomWithIdx(i).GetAtomicNum() for i in owned)

    def best(orders):
        rows = [row for order in orders for row in _number_seed(
            mol, frozenset(owned), owned, outer, PeripheralOrientationSeed(order, ''), interior=interior)]
        if not rows:
            return None
        key = min(row.criterion_key for row in rows)
        located = [dict(row.atom_locants) for row in rows if row.criterion_key == key]
        return key, {(tuple(sorted((row[i], ranks[i]) for i in row)),
                      frozenset(frozenset((row[a], row[b])) for a, b in edges)) for row in located}
    fused = {i for i in rim if len(owned[i]) > 1}
    return best(tuple(_starts(rim, fused, frozenset(rim)))) == best(
        tuple(seed.clockwise_order for seed in drawing.orientation_seeds))


def _rim(outer):
    """The single cycle of peripheral atoms in order, or None."""
    near = {}
    for edge in outer:
        a, b = edge
        near.setdefault(a, []).append(b)
        near.setdefault(b, []).append(a)
    if not near or any(len(row) != 2 for row in near.values()):
        return None
    start = min(near)
    path = [start, min(near[start])]
    while True:
        following = next(i for i in near[path[-1]] if i != path[-2])
        if following == start:
            break
        path.append(following)
    return tuple(path) if len(path) == len(near) else None


def _three_rings(rim, faces, owners):
    """Groups of starting orders; every group must lead to the same numberings."""
    shared = [any(count == 2 and edge <= faces[a] & faces[b] for edge, count in owners.items())
              for a, b in _PAIRS]
    if shared.count(False) > 1:
        return ()
    fused = {i for i in rim if sum(i in face for face in faces) > 1}
    if all(shared):
        # Each ring can stand on the other two. For an octagon that takes the
        # outline with a vertex below, so the smaller rings must give the same.
        every = tuple(_starts(rim, fused, frozenset(rim)))
        if max(map(len, faces)) != 8:
            return (every,)
        small = frozenset().union(*(face for face in faces if len(face) < 8))
        return tuple(group for group in (tuple(_starts(rim, fused, small)), every) if group)
    one, two = _PAIRS[shared.index(False)]
    middle, = {0, 1, 2} - {one, two}
    ends = faces[one] | faces[two]
    either = tuple(_starts(rim, fused, ends))
    first = {order: _first_side(order, faces[middle] - ends, faces[one], faces[two]) for order in either}
    long, short = max(first.values()), min(first.values())
    size = len(faces[middle])
    steps = 1 if faces[one] & faces[two] else short + 2
    if 2 * steps >= size - 1 or size == 6 and steps == 1:
        # A row of three rings, or two that meet in an atom of a hexagon.
        return (either,)
    # An end ring lies wholly in the upper right quadrant only when the longer
    # side of the middle ring follows it clockwise.
    outward = tuple(order for order in either if first[order] == long)
    if size <= 7 and 6 * steps > size or size == 8 and steps == 3:
        return (outward,)
    if 5 * steps >= 2 * size:
        # Nearly a row, where only the side of the shorter path is open.
        return outward, either
    # Larger rings may be drawn in several ways, which leave that angle open:
    # every reading must give the same numbering.
    return outward, tuple(order for order in either if first[order] == short), either


def stands_in_a_row(edges, faces):
    owners = Counter(frozenset(edge) for edge in edges for face in faces if set(edge) <= face)
    rim = _rim(frozenset(edge for edge, count in owners.items() if count == 1))
    return bool(rim and straight_row(rim, faces))


def straight_row(rim, faces):
    """Starting orders when every ring stands in one horizontal row, or ().

    Two bonds of a ring are vertical together when the sides between them differ
    by one atom at most. Nothing exceeds a row of all rings (P-25.3.2.3.3), whose
    four positions tie, and numbering starts in the ring at the right end.
    """
    if not all(4 <= len(face) <= 7 for face in faces):
        return ()
    near = [[k for k, other in enumerate(faces) if k != i and face & other] for i, face in enumerate(faces)]
    ends = [face for face, row in zip(faces, near) if len(row) == 1]
    if len(ends) != 2 or any(len(row) > 2 for row in near):
        return ()
    for face, row in zip(faces, near):
        if any(len(face & faces[k]) != 2 for k in row):
            return ()
        if len(row) == 2:
            fused = face & (faces[row[0]] | faces[row[1]])
            sides = [0]
            around = [i for i in rim if i in face]
            # The rim visits the free atoms of one side after another.
            start = next(k for k, i in enumerate(rim) if i in fused and i in faces[row[0]])
            for i in rim[start:] + rim[:start]:
                if i in face and i not in fused:
                    sides[-1] += 1
                elif sides[-1]:
                    sides.append(0)
            if len(fused) != 4 or abs(2 * max(sides) - len(around) + 4) > 1:
                return ()
    fused = {i for i in rim if sum(i in face for face in faces) > 1}
    return tuple(_starts(rim, fused, ends[0] | ends[1]))


def _starts(rim, fused, allowed):
    """Rim orders, in both directions, from the atoms that follow a fusion atom."""
    for order in (rim, rim[::-1]):
        for k, atom in enumerate(order):
            if atom not in fused and order[k - 1] in fused and atom in allowed:
                yield order[k:] + order[:k]


def _first_side(order, side, one, two):
    """Atoms of the middle ring between the ring numbered first and the other end ring."""
    start, other = (one, two) if order[0] in one else (two, one)
    count = 0
    for atom in order:
        if atom in side:
            count += 1
        elif atom in other and atom not in start:
            return count
    return count


def _drawn(edges, faces, count):
    from rdkit import Chem
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _skeleton, settled_drawing

    if max(map(len, faces)) > _LARGEST_DRAWN:
        return ()
    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    drawing = fused_orientation_frontier(
        query, allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
        allow_larger_system=True, allow_peri_fused=True)
    if not drawing.admitted or not settled_drawing(drawing):
        return ()
    return tuple(seed.clockwise_order for seed in drawing.orientation_seeds)
