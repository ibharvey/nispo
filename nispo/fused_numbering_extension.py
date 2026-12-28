"""P-25.3.3 numberings of fused systems outside the drawn templates.

Orientation (P-25.3.2.3) depends on ring sizes and fusion bonds only, not on
the elements. Systems whose heteroatoms the drawing search does not admit are
therefore drawn as carbon skeletons. Three rings need no drawing: the numbering
starts in an end ring, which stands uppermost and farthest to the right, and the
distance between the two fusion bonds of the middle ring gives the direction.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache

_LARGEST_DRAWN = 8
_LARGEST_ILLUSTRATED = 9   # P-25.3.2.3.1 shows the shapes of rings up to this size
_PAIRS = ((0, 1), (0, 2), (1, 2))


def numberings(numbers, edges, faces):
    """Tied locant rows of the skeleton, or () when its orientation is not settled."""
    from .large_ring_orientation import reading_groups

    owners = Counter(frozenset(edge) for edge in edges for face in faces if set(edge) <= face)
    if set(owners.values()) - {1, 2} or len(owners) != len(edges):
        return ()
    outer = frozenset(edge for edge, count in owners.items() if count == 1)
    rim = _rim(outer)
    if rim is None:
        return ()
    count = len(numbers)
    if len(faces) == 3:
        groups = _three_rings(rim, faces, owners)
    else:
        groups = straight_row(rim, faces) or _around_heptagon(rim, faces, numbers),
        # A drawing with a larger ring is slow, and settled only where the readings agree.
        readings = () if all(groups) or max(map(len, faces)) < 8 else reading_groups(rim, edges, faces)
        rows = _agreed(numbers, edges, faces, rim, outer, readings) if readings else ()
        if rows:
            return rows
        if not all(groups):
            groups = (_roomy(edges, faces, count) or len(rim) == count and _crowded(edges, faces, count)
                      or _drawn(edges, faces, count) or _wide_octagon(edges, faces, count)
                      or _between_two_indoles(rim, faces) or _filled_corners(edges, faces, outer, count)),
        if not all(groups):
            groups = readings or reading_groups(rim, edges, faces)
            if len(groups) > 1 and sum(len(face) > 6 for face in faces) == 1:
                rows = _agreed(numbers, edges, faces, rim, outer, groups)
                rows = rows or _on_outlines(numbers, edges, faces, rim, outer, groups)
                if not rows and max(map(len, faces)) > _LARGEST_ILLUSTRATED:
                    # No outline is illustrated for such a ring, so every reading is a permitted drawing,
                    # and among permitted orientations the low locants decide (P-25.3.1.3, P-25.3.3.1.2).
                    rows = _agreed(numbers, edges, faces, rim, outer, (tuple(sorted(set().union(*groups))),))
                return rows
    return _agreed(numbers, edges, faces, rim, outer, groups) if groups and all(groups) else ()


def _on_outlines(numbers, edges, faces, rim, outer, groups):
    """The one of several readings that the wide outline of the largest ring draws, or ().

    Smaller rings may stand on its horizontal bonds or not: both must lead to one numbering. For seven to
    nine members, whose outlines are illustrated, the second drawing decides when the first fails.
    """
    drawn = tuple(_outlined(edges, faces, len(numbers), outlines) for outlines in ('wide', 'turned'))
    if not drawn[1] or not drawn[0] and max(map(len, faces)) > 9:
        return ()
    rows = _agreed(numbers, edges, faces, rim, outer, tuple(filter(None, drawn)))
    return rows if any(set(rows) & set(_agreed(numbers, edges, faces, rim, outer, (group,)))
                       for group in groups) else ()


def _agreed(numbers, edges, faces, rim, outer, groups):
    """The locant rows to which every group of starting orders leads, or ()."""
    from rdkit import Chem
    from .catacondensed_numbering import PeripheralOrientationSeed, _number_seed
    from .fused_system_parents import _skeleton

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
    # A reading may admit more than another; readings that admit different locants are equal choices.
    least = min(len(rows) for _, rows in found)
    return tuple(sorted(frozenset().union(*(rows for _, rows in found if len(rows) == least))))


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
    met = bool(faces[one] & faces[two])
    if not met and long - short <= 1 or met and size in (3, 6, 7):
        # A row of three rings, or two that meet in an atom of a hexagon. Two that meet in an atom of a
        # heptagon fit only on its vertical bond and the bond beside its lower vertex, as on a hexagon.
        return (either,)
    # An end ring lies wholly in the upper right quadrant only when the longer
    # side of the middle ring follows it clockwise.
    outward = tuple(order for order in either if first[order] == long)
    # The outlines of P-25.3.2.3.1 have both vertical bonds of an even ring opposite each other, and
    # of an odd ring with one atom more on one side. Other bonds make no row of three rings, and the
    # end ring that is not in the row of two lies above it, nearer to the first ring over the top.
    if not met or size < 6:
        return (outward,)
    # Two rings that meet in an atom of a larger ring leave the angle open: every reading
    # must give the same numbering.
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


def _filled_corners(edges, faces, outer, count):
    """Orders for a system with three- or four-membered rings peri-fused between larger ones, or ().

    Such a ring, as in cyclobuta[def]phenanthrene, is a hexagon that lacks the atoms on its free side: the
    smallest distortion of it (P-25.3.2.3.2) leaves the other rings, the row and the quadrants as they
    are with that hexagon. A ring without a nonfusion atom passes the start on (P-25.3.3.1.1).
    """
    corners = [k for k, face in enumerate(faces)
               if len(face) < 5 and any(sum(i in other for other in faces) > 2 for i in face)]
    if not corners or len(faces) > 7:
        return ()
    bonds, rings, size = [tuple(edge) for edge in edges], list(map(set, faces)), count
    for k in corners:
        free = sorted(tuple(sorted(edge)) for edge in outer if edge <= faces[k])
        if not free or len(faces[k]) - len(free) < 2:
            return ()
        a, b = free[0]
        added = range(size, size + 6 - len(faces[k]))
        size += len(added)
        bonds = [edge for edge in bonds if set(edge) != {a, b}]
        path = (a, *added, b)
        bonds += zip(path, path[1:])
        rings[k].update(added)
    fused = {i for i in range(count) if sum(i in face for face in faces) > 1}
    rows = set()
    for order in _drawn(tuple(bonds), tuple(map(frozenset, rings)), size):
        order = tuple(i for i in order if i < count)
        start = next(p for p, i in enumerate(order) if i not in fused and order[p - 1] in fused)
        rows.add(order[start:] + order[:start])
    return tuple(sorted(rows))


def _crowded(edges, faces, count):
    """The orders of _crowded_orders for one skeleton however its atoms are numbered; the drawing is slow."""
    from rdkit import Chem
    from .fused_system_parents import _skeleton

    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    place = list(Chem.CanonicalRankAtoms(query, breakTies=True))
    back = {rank: i for i, rank in enumerate(place)}
    orders = _crowded_orders(tuple(sorted(tuple(sorted(place[i] for i in edge)) for edge in edges)),
                             tuple(sorted(tuple(sorted(place[i] for i in face)) for face in faces)), count)
    return tuple(tuple(back[i] for i in order) for order in orders)


@lru_cache(maxsize=256)
def _crowded_orders(edges, rings, count):
    """Orders for a system in which three rings meet in an atom of four ring bonds.

    One of the three has to be distorted (P-25.3.2.3.2), in a shape that the book
    leaves open. The drawing therefore counts only when no other could be better:
    the longest row there can be, every other ring in the upper right quadrant and
    nothing but half of the first ring in the lower left (P-25.3.2.3.3).
    Where no more than two rings make a row, several rows compete and the shape
    of the distorted ring decides between them; those systems stay open unless
    every way to distort a ring or to part two of them leads to the same orders,
    as for indolo[7a,1-a]isoquinoline. So do systems with interior atoms.
    """
    from rdkit import Chem
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _skeleton, equal_rows

    faces = tuple(map(frozenset, rings))
    degree = Counter(i for edge in edges for i in edge)
    if max(map(len, faces)) > _LARGEST_DRAWN - 1 or max(degree.values()) != 4 or len(faces) > 6:
        return ()
    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)

    def drawn(**ways):
        drawing = fused_orientation_frontier(
            query, allow_three_face_n_junction=True, allow_multi_face_n_junction=True, allow_larger_system=True,
            allow_peri_fused=True, allow_shared_carbon_junctions=True, **ways)
        return drawing if drawing.admitted and not equal_rows(drawing.graph_frontier.ring_faces) else None

    def orders(drawing):
        return tuple(seed.clockwise_order for seed in drawing.orientation_seeds) if drawing is not None else ()

    if _longest_row(edges, faces) > 2:
        drawing = drawn(crowded=True)
        return orders(drawing) if drawing is not None and best_possible(drawing, edges, faces) else ()
    found = {frozenset(orders(drawn(**dict.fromkeys(ways, True)))) for ways in (
        ('crowded',), ('parted',), ('crowded', 'parted'), ())}
    return tuple(sorted(found.pop())) if len(found) == 1 else ()


def _roomy(edges, faces, count):
    """Orders for a system with atoms of four ring bonds that the permitted ring shapes draw as they are.

    P-25.3.2.3.2 calls for no distorted ring here, and rings that share only such an atom may lie side by
    side. The shapes of P-25.3.2.3.1 therefore come before the length of the row: in the first example of
    P-25.3.2.3.2 a row of two rings is right although a distorted ring would permit three. Where they do
    not suffice, a leaning five-membered ring is the smallest distortion.
    """
    from rdkit import Chem
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _skeleton, equal_rows

    degree = Counter(i for edge in edges for i in edge)
    if max(degree.values()) != 4 or max(map(len, faces)) >= _LARGEST_DRAWN or len(faces) > 6:
        return ()
    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    drawing = fused_orientation_frontier(
        query, allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
        allow_larger_system=True, allow_peri_fused=True, allow_shared_carbon_junctions=True, parted=True)
    if not _permitted_shapes(drawing, ('distorted_', 'free_')) or equal_rows(drawing.graph_frontier.ring_faces):
        return ()
    return tuple(seed.clockwise_order for seed in drawing.orientation_seeds)


def _permitted_shapes(drawing, others=('distorted_', 'free_', 'pentagon_side_')):
    """Whether the best drawings have only the ring shapes of P-25.3.2.3.1."""
    return drawing.admitted and not any(
        variant.startswith(others) for candidate in drawing.candidates
        for _, variant in candidate.face_shapes)


def _wide_octagon(edges, faces, count):
    """Orders for a system of hexagons and one octagon that the outlines of P-25.3.2.3.1 draw as they are.

    The octagon of that rule is a hexagon with two more horizontal bonds. Between two hexagons it fits
    on its vertical bonds only, which decides the row before the number of rings in it (P-25.3.2.3.2).
    """
    from rdkit import Chem
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _longest_shared_run, _skeleton

    if sorted(map(len, faces)) != [6] * (len(faces) - 1) + [8] or not 4 <= len(faces) <= 6:
        return ()
    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    drawing = fused_orientation_frontier(
        query, allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
        allow_larger_system=True, allow_peri_fused=True, stretched_octagon='wide')
    if not _permitted_shapes(drawing) or _longest_shared_run(drawing.graph_frontier.ring_faces) != 3:
        return ()
    return tuple(seed.clockwise_order for seed in drawing.orientation_seeds)


def _between_two_indoles(rim, faces):
    """Starting orders for a ring of eight or nine members between two indoles with one benzene ring, or ().

    This is the ring system of K-252a and staurosporine, with a third five-membered ring on the
    benzene ring. It needs distorted five-membered rings, whose shape P-25.3.2.3.2 leaves open; the
    drawing with that third ring uppermost is the one behind the published numbering,
    9,12-epoxy-1H-diindolo[1,2,3-fg:3',2',1'-kl]pyrrolo[3,4-i][1,6]benzodiazocine.
    """
    if sorted(map(len, faces)) not in ([5, 5, 5, 6, 6, 6, 8], [5, 5, 5, 6, 6, 6, 9]):
        return ()
    near = {face: {other for other in faces if len(face & other) == 2} for face in faces}
    large = max(faces, key=len)
    middle = [face for face in near[large] if len(face) == 6]
    if len(middle) != 1 or len(near[large]) != 3 or len(near[middle[0]]) != 4:
        return ()
    middle, = middle
    pairs = near[large] & near[middle]
    top, = near[middle] - pairs - {large} if len(pairs) == 2 else (None,)
    if (top is None or len(top) != 5 or near[top] != {middle} or any(
            len(face) != 5 or len(near[face]) != 3 or sorted(map(len, near[face])) != [6, 6, len(large)] for face in pairs)):
        return ()
    fused = {i for i in rim if sum(i in face for face in faces) > 1}
    return tuple(_starts(rim, fused, top))


def _outlined(edges, faces, count, outlines):
    """Orders for a system with rings of eight and more members that the wide outlines draw as they are."""
    from rdkit import Chem
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _skeleton

    query = _skeleton((6,) * count, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    drawing = fused_orientation_frontier(
        query, allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
        allow_larger_system=True, allow_peri_fused=True, stretched_octagon=outlines)
    settled = drawing.admitted if outlines == 'turned' else _permitted_shapes(drawing, ('distorted_', 'free_'))
    longest = _longest_row(edges, faces) if settled else 0
    if not settled or any(candidate.horizontal_row_count != longest for candidate in drawing.candidates):
        return ()
    return tuple(seed.clockwise_order for seed in drawing.orientation_seeds)


def best_possible(drawing, edges, faces):
    """Whether no other drawing could rank higher by P-25.3.2.3.3 (a) to (c)."""
    row = _longest_row(edges, faces)
    return all((candidate.horizontal_row_count, candidate.lower_left_ring_fraction, candidate.upper_right_ring_fraction)
               == (row, row / 4, row / 4 + len(faces) - row) for candidate in drawing.candidates)


def _around_heptagon(rim, faces, numbers):
    """Starting orders for three rings on alternate bonds of a heptagon, or ().

    The two bonds with one atom between them are vertical in a row of three rings.
    The third ring stands above the heptagon, and numbering starts there:
    9H-tribenzo[a,c,e][7]annulene. A system that differs from its mirror
    image in ring sizes or heteroatoms stays open.
    """
    if len(faces) != 4:
        return ()
    middle = next((face for face in faces if len(face) == 7 and all(
        len(face & other) == 2 for other in faces if other is not face)), None)
    if middle is None or any(one & two for k, one in enumerate(faces) for two in faces[:k]
                             if middle not in (one, two)):
        return ()
    free, = middle - frozenset().union(*(face for face in faces if face is not middle))
    place = rim.index(free)
    beside = {rim[place - 1], rim[(place + 1) % len(rim)]}
    if len({len(face) for face in faces if face & beside and face is not middle}) > 1 or any(
            numbers[rim[place - k]] != numbers[rim[(place + k) % len(rim)]] for k in range(len(rim))):
        return ()
    above, = (face for face in faces if not face & beside)
    fused = {i for i in rim if sum(i in face for face in faces) > 1}
    return tuple(_starts(rim, fused, above))


def _longest_row(edges, faces):
    """The most rings that can follow each other through opposite bonds (P-25.3.2.3.3 (a))."""
    bonds = {}
    for edge in map(frozenset, edges):
        owners = [k for k, face in enumerate(faces) if edge <= face]
        if len(owners) == 2:
            bonds[owners[0], owners[1]] = bonds[owners[1], owners[0]] = edge
    near = {}
    for a, b in edges:
        near.setdefault(a, set()).add(b)
        near.setdefault(b, set()).add(a)

    def opposite(face, one, two):
        """Whether the sides of a ring between two of its bonds differ by one atom at most."""
        if one & two:
            return False
        side, sizes = {i for i in face if i not in one | two}, []
        while side:
            part, stack = set(), [min(side)]
            while stack:
                atom = stack.pop()
                part.add(atom)
                stack.extend((near[atom] & side) - part)
            side -= part
            sizes.append(len(part))
        return abs(2 * max(sizes, default=0) - len(face) + 4) <= 1

    def grow(path):
        return max([len(path)] + [grow((*path, b)) for a, b in bonds if a == path[-1] and b not in path and (
            len(path) < 2 or opposite(faces[a], bonds[path[-2], a], bonds[a, b]))])

    return max(grow((k,)) for k in range(len(faces)))
