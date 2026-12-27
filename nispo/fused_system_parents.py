"""Preferred fused parents and their numbering for one bare ring skeleton.

The established retained and component routes each admit a bounded family of
ring systems and leave the rest to von Baeyer nomenclature. P-52.2.4 prefers a
fusion name whenever two rings of five or more members are ortho- or peri-fused,
so this module supplies that remainder: retained and homologous hydrocarbon
parents (P-25.1), benzo-annulenes (P-25.2.2.4), polyalenes (P-25.1.2.3) and
component fusion names (P-25.3), each with every numbering that P-25.3.1.3 and
P-25.3.3 leave tied.

Only elements and connectivity enter. Hydrogen state, substituents, suffixes
and annotations belong to the ring-state renderer that consumes these rows.
"""
from functools import lru_cache
from itertools import product

METHOD = 'component-fused-system'
_ELEMENTS = frozenset({6, 7, 8, 16, 34, 52})
_MAX_ATOMS = 40
_MAX_RINGS = 9
_MAX_SYMMETRY = 512
_TWO_RING_SIZES = range(5, 25)
_HETERO_ORDER = (8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13)


def _skeleton(numbers, edges, Chem):
    graph = Chem.RWMol()
    for number in numbers:
        atom = Chem.Atom(number)
        atom.SetNoImplicit(True)
        graph.AddAtom(atom)
    for left, right in edges:
        graph.AddBond(left, right, Chem.BondType.SINGLE)
    mol = graph.GetMol()
    Chem.FastFindRings(mol)
    return mol


def _mancude(numbers, edges, Chem):
    """One maximum noncumulative state; numbering reads its topology only."""
    from .ring_state_parent import _reference_states

    states = _reference_states(numbers, edges)
    if not states:
        return None
    hydrogens, _indicated, bonds = states[0]
    graph = Chem.RWMol()
    for number, count in zip(numbers, hydrogens, strict=True):
        atom = Chem.Atom(number)
        atom.SetNumExplicitHs(count)
        atom.SetNoImplicit(True)
        graph.AddAtom(atom)
    for left, right, aromatic, order in bonds:
        graph.AddBond(left, right, Chem.BondType.AROMATIC if aromatic else
                      Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
    mol = graph.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except (ValueError, RuntimeError):
        return None
    return mol


def _two_ring_numberings(numbers, edges, faces):
    """P-25.3.3.1 on an ortho-fused pair: every perimeter start and direction.

    Two rings share one horizontal row in either drawing order, so numbering
    may begin at the atom after a fusion atom in either ring and direction.
    """
    adjacency = {i: set() for i in range(len(numbers))}
    for left, right in edges:
        adjacency[left].add(right)
        adjacency[right].add(left)
    junctions = faces[0] & faces[1]
    if len(junctions) != 2 or frozenset(junctions) not in {frozenset(edge) for edge in edges}:
        return ()
    rows = []
    for junction in junctions:
        for start in adjacency[junction] - junctions:
            perimeter, previous, current = [start], junction, start
            while len(perimeter) < len(numbers):
                following = [i for i in adjacency[current] if i != previous
                             and not {i, current} <= junctions]
                if len(following) != 1:
                    return ()
                previous, current = current, following[0]
                perimeter.append(current)
            rows.append(_peripheral_locants(numbers, perimeter, junctions))
    best = min(key for key, _locants in rows)
    return tuple(locants for key, locants in rows if key == best)


def _peripheral_locants(numbers, perimeter, junctions):
    from .parent_selection import locant_key

    locants, count, letter = {}, 0, 0
    for atom in perimeter:
        if atom in junctions and numbers[atom] == 6:
            locants[atom] = str(count) + chr(ord('a') + letter)
            letter += 1
        else:
            count, letter = count + 1, 0
            locants[atom] = str(count)
    def cited(test):
        return tuple(sorted(locant_key(locants[i]) for i in perimeter if test(i)))
    key = (cited(lambda i: numbers[i] != 6),
           tuple(cited(lambda i, e=element: numbers[i] == e) for element in _HETERO_ORDER),
           cited(lambda i: i in junctions and numbers[i] == 6))
    return key, tuple(locants[i] for i in range(len(numbers)))


def _drawn_numberings(mol, stretched_octagon=False):
    """P-25.3.2.3/P-25.3.3 on a drawing that satisfies the orientation rules."""
    from .catacondensed_numbering import peripheral_numbering_frontier
    from .fused_orientation import fused_orientation_frontier

    scope = dict(allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
                 allow_larger_system=True, allow_peri_fused=True)
    drawing = fused_orientation_frontier(mol, stretched_octagon=stretched_octagon, **scope)
    if not settled_drawing(drawing, stretched_octagon):
        return ()
    numbering = peripheral_numbering_frontier(
        mol, orientation_seeds=drawing.orientation_seeds, **scope)
    if not numbering.admitted:
        return ()
    rows = []
    for candidate in numbering.candidates:
        locants = dict(candidate.atom_locants)
        if set(locants) == set(range(mol.GetNumAtoms())):
            rows.append(tuple(locants[i] for i in range(mol.GetNumAtoms())))
    return tuple(rows)


def _longest_shared_run(faces):
    """Neighbouring fusion bonds of the largest ring."""
    ring = max(faces, key=len)
    others = [set(face) for face in faces if face is not ring]
    shared = [any(a in face and b in face for face in others) for a, b in zip(ring, (*ring[1:], ring[0]))]
    return max(len(run) for run in ''.join('x' if one else ' ' for one in shared * 2).split(' '))


def settled_drawing(drawing, stretched_octagon=False):
    """Whether the ring shapes used here decide the orientation.

    An octagon as a hexagon with two more bonds is accepted where the whole
    system lies undistorted on the hexagonal grid and three rings share a row,
    unless other rings hold three neighbouring bonds of the octagon.
    """
    if not drawing.admitted:
        return False
    faces = drawing.graph_frontier.ring_faces
    if stretched_octagon and (sorted(map(len, faces))[-2:] not in ([5, 8], [6, 8]) or any(
            candidate.horizontal_row_count < 3 or variant.startswith(('distorted_', 'free_'))
            for candidate in drawing.candidates for _, variant in candidate.face_shapes)
            or _longest_shared_run(faces) > 2):
        return False
    leaning = {variant for candidate in drawing.candidates for _, variant in candidate.face_shapes
               if variant.startswith('free_')}
    if leaning:
        # A three-membered ring has no place in the grid: it may lean, with the hexagon it is on.
        # Two pentagons leave no other ring that could lean instead.
        small = [set(face) for face in faces if len(face) == 3]
        if leaning != {'free_3', 'free_6'} or sorted(map(len, faces)) != [3, 5, 5, 6, 7] or not any(
                len(face) == 6 and len(small[0] & set(face)) == 2 for face in faces):
            return False
    if equal_rows(faces):
        return False
    if not stretched_octagon and max(map(len, faces)) > 7 and any(
            candidate.horizontal_row_count != len(faces) for candidate in drawing.candidates):
        return False  # Which fusion bonds of a larger ring may slant is not settled here.
    # Another heptagon shape could put an inner ring in a longer row.
    from .fused_numbering_extension import best_possible
    sets, bonds = tuple(map(frozenset, faces)), {frozenset(pair) for face in faces for pair in zip(face, (*face[1:], face[0]))}
    if not any(variant.startswith(('distorted_', 'free_')) for candidate in drawing.candidates
               for _, variant in candidate.face_shapes) and best_possible(drawing, tuple(map(tuple, bonds)), sets):
        return True
    return not (len(faces) > 3 and any(candidate.horizontal_row_count < 3 for candidate in drawing.candidates) and any(
        len(face) == 7 and sum(bool(set(face) & set(other)) for other in faces) > 2 for face in faces))


def equal_rows(faces):
    """Whether a heptagon can continue a row through either of two rings.

    The side opposite a bond of a heptagon is an atom. Rings on both bonds at
    that atom are equally entitled to the row, but one drawing shows only one.
    """
    for face in faces:
        if len(face) != 7 or len(faces) < 4:
            continue
        shared = {k for k in range(7) for other in faces
                  if set(other) != set(face) and {face[k], face[(k + 1) % 7]} <= set(other)}
        if any({(k + 3) % 7, (k + 4) % 7} <= shared for k in shared):
            return True
    return False


def _component_numberings(component, numbers, edges, faces, Chem):
    """Carry a catalogued parent's own locants to the matching atoms."""
    from .general_fusion_components import _retained_mappings

    target = _skeleton(numbers, edges, Chem)
    interior = _interior(edges, faces)
    rows = set()
    for mapping in _retained_mappings(target, frozenset(range(len(numbers))), component, Chem):
        locants = tuple(mapping[i] for i in range(len(numbers)))
        if interior:
            locants = _interior_locants(target, locants, interior)
        if locants:
            rows.add(locants)
    return tuple(sorted(rows))


def _interior(edges, faces):
    shared = {}
    for face in faces:
        for edge in edges:
            if set(edge) <= face:
                shared[edge] = shared.get(edge, 0) + 1
    outer = {i for edge, count in shared.items() if count == 1 for i in edge}
    return frozenset(i for edge in edges for i in edge) - outer


def _interior_locants(mol, locants, interior):
    """P-25.3.3.3: superscripted locants replace the older lettered interior."""
    from .catacondensed_numbering import _interior_carbon_mappings

    if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in interior):
        return ()
    peripheral = {i: locant for i, locant in enumerate(locants) if i not in interior}
    maps = _interior_carbon_mappings(mol, frozenset(range(len(locants))), interior, peripheral)
    if not maps:
        return ()
    row = dict(peripheral)
    row.update(maps[0])
    return tuple(row[i] for i in range(len(locants)))


def _helicene(numbers, edges, faces):
    """P-25.1.2.6: six or more ortho-fused benzene rings in one helix."""
    from .constants import MULT

    count = len(faces)
    if count < 6 or count not in MULT or any(len(face) != 6 for face in faces) or set(numbers) != {6}:
        return '', ()
    neighbors = {i: [j for j in range(count) if j != i and len(faces[i] & faces[j]) == 2]
                 for i in range(count)}
    ends = [i for i, row in neighbors.items() if len(row) == 1]
    if len(ends) != 2 or any(len(row) != 2 for i, row in neighbors.items() if i not in ends):
        return '', ()
    path, previous = [ends[0]], None
    while len(path) < count:
        following = [j for j in neighbors[path[-1]] if j != previous]
        if len(following) != 1 or following[0] in path:
            return '', ()
        previous = path[-1]
        path.append(following[0])
    adjacency = {i: set() for i in range(len(numbers))}
    for left, right in edges:
        adjacency[left].add(right)
        adjacency[right].add(left)
    junctions = [faces[a] & faces[b] for a, b in zip(path, path[1:])]
    # All inner bays lie on one side: within each interior ring the two fusion
    # bonds are joined by one inner bond, and those bonds form a single path.
    inner = set()
    for left, right in zip(junctions, junctions[1:]):
        joined = [(a, b) for a in left for b in right if b in adjacency[a]]
        if len(joined) != 1:
            return '', ()
        inner.update(joined[0])
    if len(inner) != count - 1:
        return '', ()
    # P-25.3.3: numbering starts in a terminal ring at the atom next to the
    # outer fusion atom's ring perimeter and runs over the convex side.
    rows = []
    fused = frozenset().union(*junctions)
    for order in (path, path[::-1]):
        first = faces[order[0]]
        junction = faces[order[0]] & faces[order[1]]
        inner_atom = next(iter(junction & inner))
        start = next(iter((adjacency[inner_atom] & first) - junction))
        perimeter, previous, current = [start], inner_atom, start
        while len(perimeter) < len(numbers):
            options = [i for i in adjacency[current] if i != previous
                       and sum({i, current} <= face for face in faces) == 1]
            if len(options) != 1:
                return '', ()
            previous, current = current, options[0]
            perimeter.append(current)
        rows.append(_peripheral_locants(numbers, perimeter, fused))
    best = min(key for key, _locants in rows)
    return MULT[count] + 'helicene', tuple(locants for key, locants in rows if key == best)


def _polyphenylene(numbers, edges, faces):
    """P-25.1.2.4: benzene rings on alternate bonds of one central ring."""
    from .constants import MULT

    count = len(faces) - 1
    if count < 4 or count not in MULT or set(numbers) != {6}:
        return '', ()
    centers = [face for face in faces if len(face) == 2 * count
               and all(len(other & face) == 2 for other in faces if other is not face)]
    outer = [face for face in faces if face not in centers]
    if (len(centers) != 1 or any(len(face) != 6 for face in outer)
            or frozenset().union(*(face & centers[0] for face in outer)) != centers[0]):
        return '', ()
    adjacency = {i: set() for i in range(len(numbers))}
    for left, right in edges:
        if sum({left, right} <= face for face in faces) == 1:
            adjacency[left].add(right)
            adjacency[right].add(left)
    if any(len(row) != 2 for row in adjacency.values()):
        return '', ()
    rows = []
    for start in range(len(numbers)):
        for following in adjacency[start]:
            perimeter = [start, following]
            while len(perimeter) < len(numbers):
                perimeter.append(next(iter(adjacency[perimeter[-1]] - {perimeter[-2]})))
            if perimeter[-1] in centers[0] and start not in centers[0]:
                rows.append(_peripheral_locants(numbers, perimeter, centers[0]))
    best = min(key for key, _locants in rows)
    return MULT[count] + 'phenylene', tuple(sorted({locants for key, locants in rows if key == best}))


def names_whole_system(mol, faces):
    """Whether a homologous parent of P-25.1.2 already covers all these faces."""
    if len(faces) < 5:
        return False
    graph = (tuple(atom.GetAtomicNum() for atom in mol.GetAtoms()),
             tuple((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds()),
             tuple(map(frozenset, faces)))
    return bool(_helicene(*graph)[0] or _polyphenylene(*graph)[0])


def _annulene_name(faces, numbers):
    """P-25.1.2.3 polyalenes and P-25.2.2.4 benzo-annulenes."""
    from .constants import MULT

    if len(faces) != 2 or set(numbers) != {6}:
        return ''
    small, large = sorted(map(len, faces))
    if small not in _TWO_RING_SIZES or large not in _TWO_RING_SIZES:
        return ''
    if small == large and small != 6:
        prefix = MULT.get(small, '')
        return prefix.removesuffix('a') + 'alene' if prefix else ''
    if 6 in (small, large):
        other = large if small == 6 else small
        if other >= 7:
            return f'benzo[{other}]annulene'
    return ''


def _parent(mol, numbers, edges, faces, Chem):
    """The preferred parent name with its tied numberings."""
    from .general_fusion_components import _component_index, candidate_networks
    from .primitive_three_face_fusion import _topology

    for homologue in (_helicene, _polyphenylene):
        name, rows = homologue(numbers, edges, faces)
        if name:
            return name, rows
    retained, _known = _component_index()
    options = retained.get((len(faces), _topology(mol, range(len(numbers)))), ())
    if options:
        name, component = options[0]
        return name, _component_numberings(component, numbers, edges, faces, Chem)
    if len(faces) == 2:
        name = _annulene_name(faces, numbers)
        if name or set(numbers) == {6}:
            return name, _two_ring_numberings(numbers, edges, faces) if name else ()
        if any(len(face) == 6 and all(numbers[i] == 6 for i in face) for face in faces):
            return '', ()  # P-25.2.2.4: benzo heterocycles have their own writer.
    winners = candidate_networks(mol, tuple(tuple(face) for face in faces), Chem, allow_peri_fused=True)
    if len(winners) != 1 or winners[0][0].endswith('cyclopenta'):
        return '', ()  # P-25.3.2.1.1: no monocyclic parent component has fewer than six carbon atoms.
    if len(faces) > 2:
        # P-25.3.2.4 compares every parent component there, not the constructed names only.
        from .fusion_names import _open, fused_parent
        complete = fused_parent(numbers, edges, faces)
        if complete and complete[0] != _open(winners[0][0]):
            return complete[0], tuple(tuple(loc for _, loc in sorted(row)) for row in complete[1])
    return winners[0][0], (_two_ring_numberings(numbers, edges, faces) if len(faces) == 2
                           else _drawn_numberings(mol))


@lru_cache(maxsize=2048)
def _canonical_rows(smiles):
    """All tied numberings of one canonical element skeleton."""
    from rdkit import Chem
    from .catacondensed_numbering import peripheral_numbering_frontier

    query = Chem.MolFromSmiles(smiles, sanitize=False)
    numbers = tuple(atom.GetAtomicNum() for atom in query.GetAtoms())
    edges = tuple(sorted(tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
                         for bond in query.GetBonds()))
    mol = _mancude(numbers, edges, Chem)
    if mol is None:
        return None
    graph = peripheral_numbering_frontier(mol, allow_three_face_n_junction=True,
                                          allow_multi_face_n_junction=True,
                                          allow_larger_system=True, allow_peri_fused=True)
    if not graph.admitted:
        return None
    faces = tuple(map(frozenset, graph.ring_faces))
    if sum(len(face) >= 5 for face in faces) < 2:
        return None  # P-52.2.4.1: fusion names need two rings of five or more.
    name, rows = _parent(mol, numbers, edges, faces, Chem)
    if not name or not rows:
        return None
    # Equivalent numberings follow from the skeleton's own symmetry.
    symmetry = query.GetSubstructMatches(query, uniquify=False, maxMatches=_MAX_SYMMETRY)
    complete = {tuple(row[match[i]] for i in range(len(row)))
                for row, match in product(rows, symmetry)}
    interior = _interior(edges, faces)
    return (name, query, numbers, edges, tuple(sorted(complete)),
            frozenset(range(len(numbers))) - interior)


@lru_cache(maxsize=2048)
def _perimeter_of(parent, edges, numbers):
    from rdkit import Chem

    smiles = Chem.MolToSmiles(_skeleton(numbers, edges, Chem))
    row = _canonical_rows(smiles)
    if row is None or row[0] != parent:
        return None
    match = _skeleton(numbers, edges, Chem).GetSubstructMatch(row[1])
    return frozenset(match[i] for i in row[5]) if len(match) == len(numbers) else None


def perimeter(parent, edges, size, numbers):
    """The atoms that P-14.7.1 and P-58.2 may cite as peripheral."""
    return _perimeter_of(parent, tuple(edges), tuple(numbers)) if len(numbers) == size else None


def _in_scope(mol):
    atoms, bonds = mol.GetNumAtoms(), mol.GetNumBonds()
    return (9 <= atoms <= _MAX_ATOMS or atoms == 8) and 2 <= bonds - atoms + 1 <= _MAX_RINGS and all(
        atom.GetAtomicNum() in _ELEMENTS and 2 <= atom.GetDegree() <= 3
        and not atom.GetFormalCharge() and not atom.GetNumRadicalElectrons()
        for atom in mol.GetAtoms())


def skeletons(mol, Chem):
    """Ring-state skeleton rows for a bare core carrying its capped hydrogens."""
    if not _in_scope(mol):
        return ()
    numbers = tuple(atom.GetAtomicNum() for atom in mol.GetAtoms())
    edges = tuple((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds())
    skeleton = _skeleton(numbers, edges, Chem)
    row = _canonical_rows(Chem.MolToSmiles(skeleton))
    if row is None:
        return ()
    from .hydrogen_accommodation import conventional_pi_graph, unique_capped_pi_graph
    hydrogens = tuple(atom.GetTotalNumHs() for atom in mol.GetAtoms())
    if not unique_capped_pi_graph(numbers, edges, hydrogens) and not conventional_pi_graph(
            numbers, edges, hydrogens,
            tuple((bond.GetBondTypeAsDouble(), bond.GetIsAromatic()) for bond in mol.GetBonds())):
        # Hydro locants alone cannot identify a localized bond arrangement.
        return ()
    name, query, query_numbers, query_edges, numberings, _perimeter = row
    match = skeleton.GetSubstructMatch(query)
    if len(match) != len(numbers):
        return ()
    return tuple((name, tuple(match), locants, query_numbers, query_edges, False, (), METHOD)
                 for locants in numberings)


def _whole_skeletons(mol, Chem):
    from .bridged_fused_parents import skeletons as bridged_skeletons
    from .spiro_component_hydrides import skeletons as spiro_skeletons

    return skeletons(mol, Chem) or spiro_skeletons(mol, Chem) or bridged_skeletons(mol, Chem)


def molecule_skeletons(mol, Chem):
    """Rows in the source atom order when one fused, spiro or bridged system holds every ring."""
    from .mapped_ring_parents import _core_graph, ring_systems

    rings = mol.GetRingInfo()
    if rings.NumRings() < 2:
        return ()
    systems = tuple(ring_systems(mol))
    if len(systems) != 1:
        return ()
    if len(systems[0]) == mol.GetNumAtoms():
        return _whole_skeletons(mol, Chem)
    prepared = _core_graph(mol, Chem, systems[0])
    if prepared is None:
        return ()
    graph, original = prepared
    return tuple((row[0], tuple(original[i] for i in row[1]), *row[2:])
                 for row in _whole_skeletons(graph, Chem))
