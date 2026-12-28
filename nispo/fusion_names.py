"""Fusion names (P-25) built from an element-labelled ring skeleton.

Every connected set of ring faces is matched with the components that P-25.1
and P-25.2 name: monocycles of any size and element, retained parents, their
phosphorus and arsenic analogues, and benzo heterocycles. A construction is a
tree of components around one parent component or several identical ones
(P-25.3.7). The parent, the arrangement and the fusion locants are chosen by
one ordered key; the finished system is numbered by the orientation rules.
Only elements and connectivity enter; hydrogen and lambda marks do not.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
import re

# P-25.3.2.4(b) and P-25.3.1.3: the order in which heteroatoms are compared.
_FIRST = (7, 9, 17, 35, 53, 8, 16, 34, 52, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81)
_CITED = (9, 17, 35, 53, 8, 16, 34, 52, 7, *_FIRST[9:])
_MAX_FACES = 12
_MAX_CHOICES = 60_000
_STRICT = 2
_MULTIPLE = {1: ('', ''), 2: ('di', 'bis'), 3: ('tri', 'tris'), 4: ('tetra', 'tetrakis'),
             5: ('penta', 'pentakis'), 6: ('hexa', 'hexakis')}
_PREFIXES = {'anthracene': 'anthra', 'naphthalene': 'naphtho', 'benzene': 'benzo',
             'phenanthrene': 'phenanthro', 'furan': 'furo', 'imidazole': 'imidazo',
             'pyridine': 'pyrido', 'pyrimidine': 'pyrimido', 'thiophene': 'thieno'}
# P-25.2.1 Table 2.8: analogues with phosphorus or arsenic for nitrogen.
_ANALOGUES = {
    'quinoline': ('phosphinoline', 'arsinoline'), 'isoquinoline': ('isophosphinoline', 'isoarsinoline'),
    'indole': ('phosphindole', 'arsindole'), 'isoindole': ('isophosphindole', 'isoarsindole'),
    'indolizine': ('phosphindolizine', 'arsindolizine'),
    'quinolizine': ('phosphinolizine', 'arsinolizine'),
    'acridine': ('acridophosphine', 'acridarsine'),
    'phenanthridine': ('phosphanthridine', 'arsanthridine'),
}
# P-25.2.2.2: one element in both bridging positions of dibenzo rings.
_ANTHRENES = {14: 'silanthrene', 15: 'phosphanthrene', 33: 'arsanthrene', 5: 'boranthrene',
              34: 'selenanthrene', 52: 'telluranthrene'}
_PHENO = {(8, 15): 'phenoxaphosphinine', (8, 33): 'phenoxarsinine', (8, 51): 'phenoxastibinine',
          (8, 34): 'phenoxaselenine', (8, 52): 'phenoxatellurine',
          (34, 7): 'phenoselenazine', (52, 7): 'phenotellurazine',
          (16, 15): 'phenothiaphosphinine', (16, 33): 'phenothiarsinine', (7, 15): 'phenazaphosphinine',
          (7, 33): 'phenazarsinine', (7, 51): 'phenazastibinine'}


_MESO_NUMBERED = frozenset({'anthracene', 'acridine', 'acridophosphine', 'acridarsine'})


@dataclass(frozen=True)
class Component:
    name: str
    key: tuple                # P-25.3.2.4, lower is senior
    numberings: tuple         # rows of (atom, locant)
    benzo: int = 0            # the heteromonocycle's face + 1 for a benzo heterocycle

    @property
    def prefix(self):
        name = self.name
        if name in _PREFIXES:
            return _PREFIXES[name]
        if name.endswith(']annulene'):
            from .constants import ROOTS
            return 'cyclo' + ROOTS[int(name[1:-9])] + 'a'
        if name.startswith('cyclo') and name.endswith('a'):
            return name
        for parent, prefix in (('benzofuran', 'benzofuro'), ('benzothiophene', 'benzothieno')):
            if name.endswith(parent):
                return name[:-len(parent)] + prefix
        return name[:-1] + 'o' if name.endswith('e') else name + 'o'


def _locant_key(text):
    digits = len(text) - len(text.lstrip('0123456789'))
    return int(text[:digits] or 0), text[digits:]


def _set_key(locants):
    """The locants in the form that the criteria of the retained components have."""
    return tuple(sorted((1, *_locant_key(text), 0) for text in locants))


class _System:
    """The skeleton, its faces and the named components on them."""

    def __init__(self, numbers, edges, faces):
        from rdkit import Chem
        from .fused_system_parents import _skeleton

        self.numbers, self.edges, self.faces = numbers, edges, faces
        self.mol = _skeleton(numbers, edges, Chem)
        self.mol.UpdatePropertyCache(strict=False)
        self.neighbors = {i: set() for i in range(len(numbers))}
        for a, b in edges:
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        count = len(faces)
        self.rims = tuple(self._face_edges(face) for face in range(count))
        self.touching = {i: {j for j in range(count) if j != i and self.rims[i] & self.rims[j]}
                         for i in range(count)}
        self.atoms, self.bonds = {}, {}
        self.components, self.owners = {}, {}
        self._find()

    def region(self, subset):
        if subset not in self.atoms:
            self.atoms[subset] = frozenset().union(*(self.faces[i] for i in subset))
        return self.atoms[subset]

    def region_bonds(self, subset):
        if subset not in self.bonds:
            self.bonds[subset] = frozenset().union(*(self.rims[i] for i in subset))
        return self.bonds[subset]

    def _face_edges(self, face):
        cycle = self.cycle(face)
        return frozenset(frozenset((cycle[k - 1], cycle[k])) for k in range(len(cycle)))

    def carbocyclic(self, face):
        return all(self.numbers[i] == 6 for i in self.faces[face])

    def _connected_sets(self, largest):
        layer = {frozenset({i}) for i in range(len(self.faces))}
        while layer:
            yield from layer
            layer = {subset | {j} for subset in layer if len(subset) < largest
                     for i in subset for j in self.touching[i] - subset}

    def _find(self):
        index = _retained_index()
        largest = min(len(self.faces), max(size for size, _ in index))
        whole = frozenset(range(len(self.faces)))
        for subset in self._connected_sets(largest):
            if subset == whole and len(whole) > 1:
                continue
            component = (self._monocycle(next(iter(subset))) if len(subset) == 1
                         else self._retained(subset, index))
            if component is not None:
                self.components[subset] = component
        # P-25.2.2.4: benzene with one heteromonocycle of five or more members.
        retained = [subset for subset in self.components if len(subset) > 1]
        for ring in whole:
            if not self.carbocyclic(ring) or len(self.faces[ring]) != 6:
                continue
            for hetero in self.touching[ring]:
                pair = frozenset((ring, hetero))
                if (pair in self.components or pair == whole or self.carbocyclic(hetero)
                        or len(self.faces[hetero]) < 5
                        or any(self.numbers[i] != 6 for i in self.faces[ring] & self.faces[hetero])):
                    continue
                # P-25.3.6.1: two terminal benzene rings are multiplied instead.
                if sum(self.touching[r] == {hetero} and self.carbocyclic(r) and len(self.faces[r]) == 6
                       for r in self.touching[hetero]) > 1:
                    continue
                row = benzo_heterocycle(self, ring, hetero)
                if row is not None:
                    name, rows = row
                    self.components[pair] = Component(name, self._key(pair, rows[0], 2), rows, hetero + 1)
                    # P-25.3.5.4: a retained name that needs the benzene ring is senior. The
                    # benzopyrans and their S, Se and Te analogues are parent components
                    # of Table 2.8 themselves (P-25.2.1).
                    self.owners[pair] = [] if self._benzopyran(hetero) else [
                        subset for subset in retained if ring in subset]

    def _benzopyran(self, hetero):
        other = [self.numbers[i] for i in self.faces[hetero] if self.numbers[i] != 6]
        return len(self.faces[hetero]) == 6 and len(other) == 1 and other[0] in (8, 16, 34, 52)

    def _key(self, subset, row, horizontal):
        """P-25.3.2.4(a-j) for a numbered component."""
        atoms, locants, numbers = self.region(subset), dict(row), self.numbers
        counts = Counter(numbers[i] for i in atoms)
        hetero = [i for i in atoms if numbers[i] != 6]
        fused = [i for i in atoms if numbers[i] == 6 and sum(i in self.faces[f] for f in subset) > 1]
        return (next((k for k, z in enumerate(_FIRST) if counts[z]), len(_FIRST)), -len(subset),
                tuple(sorted((-len(self.faces[f]) for f in subset))), -len(hetero),
                -len({numbers[i] for i in hetero}), tuple(-counts[z] for z in _CITED), -horizontal,
                _set_key(locants[i] for i in hetero),
                tuple(_set_key(locants[i] for i in hetero if numbers[i] == z) for z in _CITED),
                _set_key(locants[i] for i in fused))

    def cycle(self, face):
        atoms = self.faces[face]
        path = [min(atoms)]
        while len(path) < len(atoms):
            path.append(min(i for i in self.neighbors[path[-1]] if i in atoms and i not in path
                            and (len(path) + 1 < len(atoms) or path[0] in self.neighbors[i])))
        return tuple(path)

    def _monocycle(self, face):
        from .constants import ROOTS

        atoms = self.faces[face]
        size = len(atoms)
        if size not in ROOTS:
            return None
        if self.carbocyclic(face):
            name = ('benzene' if size == 6 else f'[{size}]annulene' if size > 6
                    else 'cyclo' + ROOTS[size] + 'a')
            cycle = self.cycle(face)
            rows = tuple(tuple((cycle[(start + step * k) % size], str(k + 1)) for k in range(size))
                         for start in range(size) for step in (1, -1))
        else:
            named = heteromonocycle(tuple((i, self.numbers[i]) for i in self.cycle(face)))
            if named is None:
                return None
            name, rows = named
        return Component(name, self._key(frozenset({face}), rows[0], 1), rows)

    def _retained(self, subset, index):
        atoms = self.region(subset)
        numbers = {i: self.numbers[i] for i in atoms}
        exotic = {z for z in numbers.values() if z in (15, 33)}
        # A cyclopropa ring may close over two atoms of the component.
        edges = tuple(map(tuple, self.region_bonds(subset)))
        for heavy in (0, *exotic):
            key = (len(subset), _shape(numbers, edges, heavy))
            if key not in index:
                continue
            if heavy and (7 in numbers.values() or len(set(numbers.values())) != 2):
                continue
            for name, component in index[key]:
                if heavy:
                    if name not in _ANALOGUES:
                        continue
                    name = _ANALOGUES[name][heavy == 33]
                rows = self._mapped(atoms, component, heavy)
                if heavy and name.startswith('acrid'):
                    # Only acridine keeps its traditional numbering.
                    rows = tuple(_meso(row) for row in rows)
                if rows:
                    key = component.criteria
                    if heavy or None in key:
                        key = self._key(subset, rows[0], -key[6] if key[6] else 0)
                    return Component(name, key, rows)
        return self._diaza(subset) or self._dibenzo(subset)

    def _mapped(self, atoms, component, heavy):
        from rdkit import Chem

        labels = tuple(label for label, _ in component.label_elements)
        query = Chem.RWMol()
        position = {}
        for label, number in component.label_elements:
            atom = Chem.Atom(heavy if heavy and number == 7 else number)
            atom.SetNoImplicit(True)
            position[label] = query.AddAtom(atom)
        for a, b in component.bonds:
            query.AddBond(position[a], position[b], Chem.BondType.SINGLE)
        matches = self.mol.GetSubstructMatches(query.GetMol(), uniquify=False, maxMatches=20000)
        return tuple(tuple(zip(match, labels)) for match in matches if frozenset(match) == atoms)

    def _diaza(self, subset):
        """P-25.2.1: naphthyridines and phenanthrolines, one nitrogen in each end ring."""
        from .fused_system_parents import _peripheral_locants

        nitrogen = [i for i in self.region(subset) if self.numbers[i] != 6]
        if (len(subset) not in (2, 3) or len(nitrogen) != 2 or any(self.numbers[i] != 7 for i in nitrogen)
                or any(len(self.faces[f]) != 6 for f in subset)):
            return None
        ends = [f for f in subset if len(self.touching[f] & subset) == 1]
        if len(ends) != 2 or any(sum(i in self.faces[f] for i in nitrogen) != 1 for f in ends):
            return None
        fused = {i for i in self.region(subset) if sum(i in self.faces[f] for f in subset) > 1}
        if fused & set(nitrogen) or len(fused) != 2 * len(subset) - 2:
            return None  # Rings with a common path of three atoms are bridged, not fused (P-25.4.1.1).
        near = {i: self.neighbors[i] & self.region(subset) for i in self.region(subset)}
        inner = {i for i in fused if len(near[i] & fused) > 1}
        if len(subset) == 3 and len(inner) != 2:
            return None  # benzo-fused in a line
        atoms = tuple(sorted(self.region(subset)))
        place = {i: k for k, i in enumerate(atoms)}
        count = Counter(edge for f in subset for edge in self.rims[f])
        rows = []
        for junction in inner or fused:
            for start in near[junction] - fused:
                order, previous = [start], junction
                while len(order) < len(atoms):
                    following = [i for i in near[order[-1]] if i != previous
                                 and count[frozenset((i, order[-1]))] == 1]
                    previous = order[-1]
                    order.append(following[0])
                rows.append(_peripheral_locants([self.numbers[i] for i in atoms], [place[i] for i in order],
                                                {place[i] for i in fused}))
        best = min(key for key, _ in rows)
        rows = tuple(sorted({tuple(zip(atoms, row)) for key, row in rows if key == best}))
        locants = dict(rows[0])
        name = (','.join(sorted((locants[i] for i in nitrogen), key=_locant_key))
                + ('-naphthyridine' if len(subset) == 2 else '-phenanthroline'))
        return Component(_bracketed(name), self._key(subset, rows[0], 2), rows)     # P-25.3.2.4 (h): a bent row

    def _dibenzo(self, subset):
        """P-25.2.2.2 and .3: silanthrene, phenoxaphosphinine and others."""
        if len(subset) != 3 or any(len(self.faces[f]) != 6 for f in subset):
            return None
        middle = [f for f in subset if not self.carbocyclic(f)]
        if len(middle) != 1 or any(f not in self.touching[middle[0]] for f in subset if f != middle[0]):
            return None
        hetero = [i for i in self.faces[middle[0]] if self.numbers[i] != 6]
        if len(hetero) != 2 or any(self.neighbors[i] & set(hetero) for i in hetero) or any(
                sum(i in self.faces[f] for f in subset) > 1 for i in hetero):
            return None
        pair = tuple(sorted((self.numbers[i] for i in hetero), key=_CITED.index))
        name = _ANTHRENES.get(pair[0]) if pair[0] == pair[1] else _PHENO.get(pair)
        if not name:
            return None
        outer = [f for f in subset if f != middle[0]]
        fused = {i for f in outer for i in self.faces[f] & self.faces[middle[0]]}
        rows = []
        for first in hetero:
            for start in self.neighbors[first] & fused:
                # The hetero atoms take 5 and 10; 10 is the later one round the rim.
                order, previous, here = [], first, start
                while len(order) < len(self.region(subset)) - 1:
                    order.append(here)
                    following = [i for i in self.neighbors[here] & self.region(subset)
                                 if i != previous and not {here, i} <= fused]
                    previous, here = here, following[0]
                rows.append((first, start, tuple(order)))
        labels = ('1', '2', '3', '4', '4a', '5', '5a', '6', '7', '8', '9', '9a', '10', '10a')
        found = []
        for first, start, order in rows:
            sequence = order[1:] + (first, start)
            if len(sequence) == len(labels):
                found.append(tuple(zip(sequence, labels)))

        def order_of_hetero(row):
            by = {loc: self.numbers[i] for i, loc in row}
            return _CITED.index(by['5']), _CITED.index(by['10'])
        best = min(map(order_of_hetero, found), default=None)
        rows = tuple(sorted({row for row in found if order_of_hetero(row) == best}))
        return Component(name, self._key(subset, rows[0], 3), rows) if rows else None


def _meso(row):
    """Systematic locants of an anthracene-shaped ring with its heteroatom at 5."""
    atoms = {loc: i for i, loc in row}
    order = ('1', '2', '3', '4', '4a', '10', '10a', '5', '6', '7', '8', '8a', '9', '9a')
    # The traditional rim runs C1..C4, X10, C5..C8, C9.
    return tuple(zip((atoms[loc] for loc in order),
                     ('1', '2', '3', '4', '4a', '5', '5a', '6', '7', '8', '9', '9a', '10', '10a')))


def _shape(numbers, edges, heavy=0):
    from .fusion_networks import skeleton_key

    order = tuple(sorted(numbers))
    place = {i: k for k, i in enumerate(order)}
    return skeleton_key([7 if heavy and numbers[i] == heavy else numbers[i] for i in order],
                        [(place[a], place[b]) for a, b in edges if a in place and b in place])


@lru_cache(maxsize=1)
def _retained_index():
    from .general_fusion_components import _component_index

    return _component_index()[0]


@lru_cache(maxsize=4096)
def heteromonocycle(cycle):
    """Bracketed mancude name of one heteromonocycle with its numberings."""
    from .ring_units import HETERO, CoreGraph, _monocycle

    numbers = dict(cycle)
    if any(z != 6 and z not in HETERO for z in numbers.values()):
        return None
    order = tuple(numbers)
    edges = tuple((order[k - 1], order[k]) for k in range(len(order)))
    atoms = tuple(sorted(order))
    core = CoreGraph(atoms, numbers, {i: HETERO[z][1] if z != 6 else 4 for i, z in numbers.items()}, edges)
    if len(order) > 10:
        return _large_heteromonocycle(core)
    unit = _monocycle(core, True)
    if unit is None:
        return None
    return _bracketed(unit.name), unit.numberings


def _large_heteromonocycle(core):
    """P-22.2.3 and P-25.2.2.1: [1,4]dioxacyclododecine and its kin."""
    from .constants import ROOTS
    from .ring_units import HETERO, ORDER, _cycle, _orientations, lowest

    cycle, numbers = _cycle(core), core.numbers
    senior = min(ORDER[z] for z in numbers.values() if z != 6)

    def key(order):
        places = [(ORDER[numbers[i]], k + 1) for k, i in enumerate(order) if numbers[i] != 6]
        return tuple(sorted(k for _, k in places)), tuple(sorted(places))
    rows = lowest((order for order in _orientations(cycle)
                   if numbers[order[0]] != 6 and ORDER[numbers[order[0]]] == senior), key)
    places = defaultdict(list)
    for k, i in enumerate(rows[0]):
        if numbers[i] != 6:
            places[numbers[i]].append(str(k + 1))
    word, locants = '', []
    for z in sorted(places, key=ORDER.get):
        if len(places[z]) > 6:
            from .number_terms import basic_number_term
            multiplier = basic_number_term(len(places[z]))
        else:
            multiplier = _MULTIPLE[len(places[z])][0]
        word += multiplier + HETERO[z][0]
        locants += places[z]
    head = f"[{','.join(locants)}]"  # Also for one heteroatom: benzo[h][1]azacycloundecine (P-25.2.2.4).
    return (f'{head}{word}cyclo{ROOTS[len(cycle)]}ine',
            tuple(tuple((i, str(k + 1)) for k, i in enumerate(row)) for row in rows))


def _bracketed(name):
    """1,3-thiazole -> [1,3]thiazole; citations 1,4-dioxa-2-aza merge."""
    head, dash, tail = name.partition('-')
    return f'[{head}]{tail}' if dash and head[:1].isdigit() else name


def benzo_heterocycle(system, ring, hetero):
    """P-25.2.2.4: locants of the heteroatoms, benzo, then the monocycle's name."""
    from .fused_system_parents import _two_ring_numberings

    region = tuple(sorted(system.faces[ring] | system.faces[hetero]))
    place = {i: k for k, i in enumerate(region)}
    edges = tuple((place[a], place[b]) for a, b in system.edges if a in place and b in place)
    numbers = tuple(system.numbers[i] for i in region)
    faces = tuple(frozenset(place[i] for i in system.faces[f]) for f in (ring, hetero))
    rows = _two_ring_numberings(numbers, edges, faces)
    named = system.components.get(frozenset({hetero}))
    if not rows or named is None:
        return None
    word = named.name
    if word.startswith('['):
        word = word[word.index(']') + 1:]
    complete = tuple(tuple(zip(region, row)) for row in rows)
    by = dict(complete[0])
    cited = sorted((i for i in system.faces[hetero] if system.numbers[i] != 6),
                   key=lambda i: (_CITED.index(system.numbers[i]), _locant_key(by[i])))
    stem = 'benz' if word[0] in 'aeiou' else 'benzo'
    word = word.replace('oxaaza', 'oxaza')
    return f"[{','.join(by[i] for i in cited)}]{stem}{word}", complete


def _peripheral(system, subset, row):
    """The numbered rim of a component from locant 1 on."""
    locants = dict(row)
    count = Counter()
    for f in subset:
        cycle = system.cycle(f)
        count.update(frozenset((cycle[k - 1], cycle[k])) for k in range(len(cycle)))
    rim = defaultdict(set)
    for edge, times in count.items():
        if times == 1:
            a, b = edge
            rim[a].add(b)
            rim[b].add(a)
    start = next(i for i, loc in locants.items() if loc == '1')
    order = [start]
    ahead = min(rim[start], key=lambda i: (_locant_key(locants[i]) == (1, ''), _rim_key(locants[i])))
    while ahead != start:
        order.append(ahead)
        ahead = next((i for i in rim[ahead] if i != order[-2]), start)
        if len(order) > len(locants):
            return ()
    return tuple(order)


def _rim_key(text):
    return _locant_key(text)


@dataclass(frozen=True)
class _Tree:
    """Parts with their order from the parents (0) outwards."""
    parts: tuple
    parents: tuple
    order: tuple
    above: tuple      # the part that each part is attached to, -1 for parents
    center: int = -1  # the interparent component


def _partitions(system, base):
    """Complete the parent component(s) by named components."""
    whole = frozenset(range(len(system.faces)))
    named = sorted(system.components, key=lambda s: (-len(s), sorted(s)))
    found = []

    def extend(left, chosen):
        if len(found) > 400:
            return
        if not left:
            found.append(tuple(chosen))
            return
        first = min(left)
        for subset in named:
            if first in subset and subset <= left:
                extend(left - subset, [*chosen, subset])
    extend(whole - frozenset().union(*base), list(base))
    return found


def _joined(system, one, two):
    """The fusion path of two parts, or None if they do not touch by a bond."""
    shared = system.region_bonds(one) & system.region_bonds(two)
    if not shared:
        return None
    near = defaultdict(list)
    for a, b in map(tuple, shared):
        near[a].append(b)
        near[b].append(a)
    ends = sorted(i for i, row in near.items() if len(row) == 1)
    if len(ends) != 2:
        return None
    path = [ends[0]]
    while path[-1] != ends[1]:
        following = [i for i in near[path[-1]] if i not in path]
        if len(following) != 1:
            return None
        path.append(following[0])
    common = system.region(one) & system.region(two)
    return tuple(path) if len(path) == len(common) else None


def _ortho_fused(system):
    """Whether two faces share at most one bond, and no two atoms apart from it."""
    for a, b in combinations(range(len(system.faces)), 2):
        shared = system.rims[a] & system.rims[b]
        if len(shared) > 1 or len(system.faces[a] & system.faces[b]) > (2 if shared else 1):
            return False
    return True


def _trees(system, parts, count):
    """Arrange the parts in a tree around the first ``count`` parts."""
    paths = {}
    for a, b in combinations(range(len(parts)), 2):
        path = _joined(system, parts[a], parts[b])
        if path is None:
            shared = system.region(parts[a]) & system.region(parts[b])
            if len(shared) > 1:
                return None
            continue
        if path:
            paths[a, b] = paths[b, a] = path
    if len(paths) != 2 * (len(parts) - 1):
        return None
    near = {i: {j for j in range(len(parts)) if (i, j) in paths} for i in range(len(parts))}
    order, above = {i: 0 for i in range(count)}, {i: -1 for i in range(count)}
    queue = list(range(count))
    for i in queue:
        for j in sorted(near[i]):
            if j not in order:
                order[j], above[j] = order[i] + 1, i
                queue.append(j)
    if len(order) != len(parts):
        return None
    center = -1
    if count > 1:
        if any(j in near[i] for i in range(count) for j in range(count)):
            return None
        centers = set.intersection(*(near[i] for i in range(count)))
        if len(centers) == 1:
            center, = centers
        elif count == 2:
            center = -2
        else:
            return None
    return _Tree(tuple(parts), tuple(range(count)), tuple(order[i] for i in range(len(parts))),
                 tuple(above[i] for i in range(len(parts))), center), near, paths


def _whole_units(system, parts, parents, chain=frozenset(), whole=False, held=False):
    """Components are as large as their names allow (P-25.3.4.1.1, P-25.3.5).

    The mirrored chain between two parent components (P-25.3.7.3) keeps a benzo
    ring apart from the heterocycles on both sides.
    """
    attached = frozenset().union(*(p for p in parts if p not in parents))
    for part in parts:
        if held and part in parents:
            continue
        if part in system.owners and any(
                owner <= (attached if part not in parents else part | attached)
                and not (whole and _held(system, owner, part, parts))
                for owner in system.owners[part]):
            return False
        if whole == _STRICT and part not in parents and any(
                parent <= owner <= part | parent for owner in system.owners.get(part, ()) for parent in parents):
            # P-25.3.5: a benzene ring that makes quinoline with a parent component is no part of a
            # benzo heterocycle.
            return False
    for subset, component in system.components.items():
        if len(subset) < 2:
            continue
        inside = [p for p in parts if p <= subset]
        if len(inside) < 2 or frozenset().union(*inside) != subset:
            continue
        if component.benzo:
            if len(chain) > 2 and chain.issuperset(inside):
                continue
            if any(p in parents for p in inside) and len(parents) > 1:
                continue
            if any(owner <= attached for owner in system.owners[subset]):
                continue
            if any(p in parents for p in inside) and system.owners[subset]:
                continue
        elif held and any(p in parents for p in inside):
            continue
        elif any(p not in parents and sum(q in parents for q in inside) == 1
                 and _parents_on_benzene(system, p, parents) for p in inside):
            continue
        return False
    return True


def _held(system, owner, benzo, parts):
    """Whether a component senior to ``owner`` keeps some of its rings, so that the
    benzene ring is free for a benzo heterocycle (P-52.2.4.4.1.2)."""
    return any(part != benzo and part & owner and not part <= owner
               and system.components[part].key < system.components[owner].key for part in parts)


def _parents_on_benzene(system, part, parents):
    """Whether several parent components are ortho-fused to this benzene ring."""
    if len(part) != 1:
        return False
    ring, = part
    return (len(system.faces[ring]) == 6 and system.carbocyclic(ring)
            and sum(len(p) == 1 and p <= system.touching[ring] for p in parents) > 1)


def _primes(count):
    return "'" * count


class _Writer:
    """Locant choice (P-25.3.4.2) and spelling (P-25.3.4 to P-25.3.8)."""

    def __init__(self, system, tree, near, paths):
        self.system, self.tree, self.near, self.paths = system, tree, near, paths
        self.named = [system.components[p] for p in tree.parts]
        self.rims = {}

    def ports(self, i):
        """Distinct numberings of a part, as seen by its fusion atoms."""
        atoms = sorted({a for j in self.near[i] for a in self.paths[i, j]})
        rows = {}
        for row in self.named[i].numberings:
            locants = dict(row)
            rows.setdefault(tuple(locants[a] for a in atoms), row)
        return tuple(rows.values())

    def rim(self, i, row):
        key = i, row
        if key not in self.rims:
            self.rims[key] = _peripheral(self.system, self.tree.parts[i], row)
        return self.rims[key]

    def binding(self, child, target, rows):
        """(child atoms, letters) of a first-order fusion in rim direction."""
        path, rim = self.paths[child, target], self.rim(target, rows[target])
        size = len(rim)
        for order in (path, path[::-1]):
            if order[0] in rim:
                start = rim.index(order[0])
                if all(rim[(start + k) % size] == a for k, a in enumerate(order)):
                    return order, tuple((start + k) % size for k in range(len(order) - 1))
        return None

    def cited(self, i, row, path):
        """P-25.3.8.4: inner fusion carbon atoms of a path are not cited."""
        locants, part = dict(row), self.tree.parts[i]
        return tuple(locants[a] for k, a in enumerate(path)
                     if k in (0, len(path) - 1) or self.system.numbers[a] != 6
                     or sum(a in self.system.faces[f] for f in part) < 2)

    def silent(self, i):
        """Terminal carbocycles that are ortho-fused need no own locants."""
        return i not in self.tree.parents and len(self.near[i]) == 1 and len(self.tree.parts[i]) == 1 and self.system.carbocyclic(
            next(iter(self.tree.parts[i])))

    def assignments(self):
        """All numberings that survive the locant rules, stage by stage."""
        tree = self.tree
        ports = [self.ports(i) for i in range(len(tree.parts))]
        for i in range(len(tree.parts)):
            if self.silent(i):
                target = tree.above[i]
                path = self.paths[i, target]
                ports[i] = tuple(row for row in ports[i] if [dict(row)[a] for a in path]
                                 in (list(map(str, range(1, len(path) + 1))),
                                     list(map(str, range(len(path), 0, -1)))))
        states = [{}]
        for depth in range(0, max(tree.order) + 1):
            if depth == 0:
                continue
            level = [i for i in range(len(tree.parts))
                     if tree.order[i] == depth or depth == 1 and tree.order[i] == 0]
            total = len(states)
            for i in level:
                total *= len(ports[i])
            if total > _MAX_CHOICES:
                return []
            best, kept = None, []
            for state in states:
                for rows in product(*(ports[i] for i in level)):
                    trial = {**state, **dict(zip(level, rows))}
                    key = self.stage(depth, trial)
                    if key is None:
                        continue
                    if best is None or key < best:
                        best, kept = key, [trial]
                    elif key == best:
                        kept.append(trial)
            states = kept
        return states

    def links(self, depth):
        tree = self.tree
        rows = []
        for i in range(len(tree.parts)):
            if tree.order[i] != depth:
                continue
            for j in self.near[i]:
                if tree.order[j] == depth - 1:
                    rows.append((i, j))
        return rows

    def stage(self, depth, rows):
        """P-25.3.4.2.2(b,c) and P-25.3.4.2.4 for one order of prefixes."""
        links = self.links(depth)
        if depth == 1:
            numbers, letters = [], []
            for i, j in links:
                bound = self.binding(i, j, rows)
                if bound is None:
                    return None
                locants = dict(rows[i])
                numbers.append((self.named[i].prefix, i, j, tuple(locants[a] for a in bound[0])))
                letters.append((i, j, bound[1]))
            every = [loc for row in numbers for loc in row[3]]
            flat = tuple(sorted(letter for row in letters for letter in row[2]))
            # Equal prefixes have one rank, so that their letters and not the order of the atoms decide.
            order = {i: (self.identity(i, None), self.inner_sites(i, rows)) for i in self.siblings(None, rows)}
            # P-25.3.7.2: the component that connects several parents takes the lower letters.
            cited = tuple(row[2] for row in sorted(
                letters, key=lambda r: (r[0] != self.tree.center, order[r[0]], r[2])))
            # P-25.3.4.2.4 (d): the locants as cited, those of the interparent component last.
            where = {row[:2]: row[2] for row in letters}
            single = tuple(tuple(map(_locant_key, row[3])) for row in sorted(
                numbers, key=lambda r: (r[1] == self.tree.center, order[r[1]], where[r[1:3]],
                                        tuple(map(_locant_key, r[3])))))
            return flat, cited, _set_key(every), single
        lower, upper = [], []
        for i, j in links:
            a, b = dict(rows[i]), dict(rows[j])
            path = min((self.paths[i, j], self.paths[i, j][::-1]),
                       key=lambda p: (self.around(j, b, p), [_locant_key(a[x]) for x in p]))
            lower.append(tuple(_locant_key(b[x]) for x in path))
            upper.append(tuple(_locant_key(a[x]) for x in path))
        pairs = sorted(zip(lower, upper))
        return (tuple(sorted(x for row in lower for x in row)), tuple(p[0] for p in pairs),
                tuple(sorted(x for row in upper for x in row)), tuple(p[1] for p in pairs))

    def siblings(self, target, rows):
        tree = self.tree
        if target is None:
            children = [i for i in range(len(tree.parts)) if tree.order[i] == 1]
        else:
            children = [i for i in self.near[target] if tree.order[i] == tree.order[target] + 1]
        return sorted(children, key=lambda i: self.identity(i, target))

    def inner_sites(self, i, rows):
        """P-25.3.4.2.3.3: the locants of part i at which the prefixes of the next order are fused to it."""
        locants = dict(rows[i])
        return sorted(_locant_key(locants[a]) for j in self.near[i] if self.tree.order[j] == self.tree.order[i] + 1
                      for a in self.paths[j, i])

    def identity(self, i, target):
        """P-25.3.4.2.3: alphabetical order of complete prefixes, then hetero locants."""
        inner = defaultdict(int)
        for j in self.near[i]:
            if self.tree.order[j] == self.tree.order[i] + 1:
                inner[self.identity(j, i)] += 1
        word = ''.join((_MULTIPLE[count][0] if count > 1 else '') + key[0] for key, count in sorted(inner.items()))
        prefix = self.named[i].prefix
        return word + re.sub(r'[^a-z]', '', re.sub(r'\[[^\]]*\]', '', prefix)), prefix

    def around(self, j, row, path):
        """Locants in the direction of the numbering; round anthracene 10 comes between 4 and 5."""
        keys = [_locant_key(row[x]) for x in path]
        if self.named[j].name in _MESO_NUMBERED:
            keys = [(4, 'b' + text) if number == 10 else key for key in keys for number, text in (key,)]
        return keys

    def descriptor(self, i, j, rows, own, other):
        """One fusion descriptor text with the given primes."""
        depth = self.tree.order[i]
        if depth == 1:
            path, letters = self.binding(i, j, rows)
            target = ''.join(_letter(k) + _primes(other) for k in letters)
            if self.silent(i):
                return target, ''
            numbers = ','.join(loc + _primes(own) for loc in self.cited(i, rows[i], path))
            return numbers + '-' + target, '-'
        a, b = dict(rows[i]), dict(rows[j])
        path = min((self.paths[i, j], self.paths[i, j][::-1]),
                   key=lambda p: (self.around(j, b, p), [_locant_key(a[x]) for x in p]))
        target = ','.join(loc + _primes(other) for loc in self.cited(j, rows[j], path))
        if self.silent(i):
            return target, ''
        return ','.join(loc + _primes(own) for loc in self.cited(i, rows[i], path)) + ':' + target, ':'

    def children_text(self, target, rows, prime, depth):
        """Prefixes attached to one part; equal ones are multiplied (P-25.3.6)."""
        tree = self.tree
        children = [i for i in self.near[target] if tree.order[i] == tree.order[target] + 1 and i != tree.center]
        groups = defaultdict(list)
        for i in children:
            groups[self.shape(i, target, rows)].append(i)
        # P-25.3.4.2.3.3: equal letters are ordered by the locants inside the prefixes.
        ranked = sorted((self.identity(group[0], target), _set_key(re.findall(r'\d+', repr(shape[1]))), group)
                        for shape, group in groups.items())
        texts, used = [], Counter()
        for (letters, _), _, group in ranked:
            order = self.occurrences(group, target, rows)
            own = [depth - 1 + used[letters] + k for k in range(len(order))]
            if self.shape(order[0], target, rows)[1]:
                used[letters] += len(order)
            if len(order) == 1:
                i, = order
                text = self.children_text(i, rows, own[0], depth + 1) + self.named[i].prefix
                text += '[' + self.descriptor(i, target, rows, own[0], prime)[0] + ']'
            else:
                inner = self.children_text(order[0], rows, depth - 1, depth + 1)
                rows_text = [self.descriptor(i, target, rows, p, prime) for i, p in zip(order, own)]
                separator = _separator(rows_text, depth)
                prefix = self.named[order[0]].prefix
                if inner:
                    text = _MULTIPLE[len(order)][1] + '(' + inner + prefix + ')'
                else:
                    text = _multiplied(prefix, len(order))
                text += '[' + separator.join(row[0] for row in rows_text) + ']'
            texts.append(text)
        return _concatenate(texts)

    def shape(self, i, target, rows):
        """Complete identity of a branch, with its inner fusion sites."""
        inner = []
        for j in self.near[i]:
            if self.tree.order[j] == self.tree.order[i] + 1:
                inner.append((self.shape(j, i, rows), self.descriptor(j, i, rows, 0, 0)[0]))
        return self.named[i].name, tuple(sorted(inner))

    def occurrences(self, group, target, rows):
        """P-25.3.6: the unprimed unit takes the first letters or lowest locants."""
        def key(i):
            if self.tree.order[i] == 1:
                return self.binding(i, target, rows)[1], ()
            text = self.descriptor(i, target, rows, 0, 0)[0]
            return tuple(_locant_key(x) for x in text.split(':')[-1].split(',')), text
        return sorted(group, key=key)

    def text(self, rows):
        tree, named = self.tree, self.named
        if len(tree.parents) == 1:
            return _concatenate((self.children_text(0, rows, 0, 1), named[0].name))
        if tree.center < 0:
            return self.chained(rows)
        best = None
        for roots in permutations(tree.parents):
            center = tree.center
            bound = [self.binding(center, root, rows) for root in roots]
            key = [(row[1], tuple(_locant_key(dict(rows[center])[a]) for a in row[0])) for row in bound]
            key = ([k for k, _ in key], [k for _, k in key])
            if best is None or key < best[0]:
                best = key, roots
        roots = best[1]
        head = _concatenate(
            text for _, text in sorted(
                (text, text) for p, root in enumerate(roots)
                for text in [self.children_text(root, rows, p, 1)] if text))
        if head and len(roots) > 1 and sum(bool(self.children_text(root, rows, p, 1))
                                           for p, root in enumerate(roots)) > 1:
            head = self.merged(roots, rows)
        inner = self.children_text(tree.center, rows, 0, 2)
        joins = ':'.join(self.descriptor(tree.center, root, rows, 0, p)[0] for p, root in enumerate(roots))
        return _concatenate((head, inner, named[tree.center].prefix + '[' + joins + ']'
                             + _multiplied(named[0].name, len(roots))))

    def chained(self, rows):
        """P-25.3.7.3: benzo[1'',2'':4,5;4'',5'':4',5']dithieno[2,3-b:2',3'-b']difuran."""
        path = _chain(self.tree, self.near)
        texts = []
        for roots, line in ((self.tree.parents, path), (self.tree.parents[::-1], path[::-1])):
            half = len(path) // 2
            text = _multiplied(self.named[roots[0]].name, 2)
            lower, primes = roots, (0, 1)
            for depth in range(half + 1):
                layer = (line[depth], line[-depth - 1]) if depth < half else (line[half],) * 2
                own = (2 * depth, 2 * depth + (depth < half))
                parts = []
                for i, j, p, q in zip(layer, lower, own, primes):
                    parts.append(self.joint(i, j, rows, p, q, depth == 0))
                name = self.named[layer[0]].prefix
                text = (_multiplied(name, 2) if depth < half else name) + '[' + (
                    ':' if depth == 0 else ';').join(parts) + ']' + text
                lower, primes = layer, own
            texts.append(text)
        return min(texts)

    def joint(self, i, j, rows, own, other, first):
        if first:
            path, letters = self.binding(i, j, rows)
            return (','.join(loc + _primes(own) for loc in self.cited(i, rows[i], path)) + '-'
                    + ''.join(_letter(k) + _primes(other) for k in letters))
        a, b = dict(rows[i]), dict(rows[j])
        path = min((self.paths[i, j], self.paths[i, j][::-1]),
                   key=lambda p: (self.around(j, b, p), [_locant_key(a[x]) for x in p]))
        return (','.join(loc + _primes(own) for loc in self.cited(i, rows[i], path)) + ':'
                + ','.join(loc + _primes(other) for loc in self.cited(j, rows[j], path)))

    def merged(self, roots, rows):
        """Terminal prefixes on several parents are multiplied together (P-25.3.7.2)."""
        groups = defaultdict(list)
        for p, root in enumerate(roots):
            for i in self.near[root]:
                if i != self.tree.center:
                    if len(self.near[i]) > 1:
                        return None
                    groups[self.named[i].prefix].append((i, root, p))
        texts = []
        for prefix, group in groups.items():
            group.sort(key=lambda row: (self.binding(row[0], row[1], rows)[1], row[2]))
            parts = [self.descriptor(i, root, rows, k, p) for k, (i, root, p) in enumerate(group)]
            texts.append((prefix, _multiplied(prefix, len(group)) + '['
                          + _separator(parts, 1).join(row[0] for row in parts) + ']'))
        return _concatenate(text for _, text in sorted(texts))


def _separator(parts, depth):
    if depth == 1:
        return ':' if any(mark for _, mark in parts) else ','
    return ';' if any(mark for _, mark in parts) else ':'


def _concatenate(texts):
    """A component with a leading letter locant is set off by a hyphen."""
    text = ''
    for part in texts:
        if part is None:
            return ''
        if text and part.startswith(('s-', 'as-')):
            text += '-'
        text += part
    return text


def _multiplied(name, count):
    if count == 1:
        return name
    simple, compound = _MULTIPLE[count]
    if name.startswith('[') and not name.endswith(']annulene'):
        return compound + '(' + name + ')'
    from .multiplied_ring_words import RING
    from .ring_units import HETERO
    # 'Diazepine' would be one ring with two nitrogen atoms.
    if RING.fullmatch(re.sub('o$', 'e', name)) or name[-3:] in ('ine', 'ole', 'ino', 'olo', 'ete') and any(
            name.startswith(row[0][:-1]) for z, row in HETERO.items() if z != 49):
        return compound + '(' + name + ')'
    return simple + name


def _letter(k):
    return chr(97 + k) if k < 26 else chr(97 + k // 26 - 1) + chr(97 + k % 26)


def _breaks_component(system, parts, parents):
    """P-52.2.4.4.1.1: attached rings that make one retained component stay together.

    Naphthalene fused to pyridine is not cited as benzo with a ring of indeno.
    A component is broken when it is senior to every part that shares its rings.
    """
    outer = [part for part in parts if part not in parents]
    attached = frozenset().union(*outer)
    # The first-order components are chosen first, whatever is fused to them.
    near = frozenset().union(*(system.touching[ring] for part in parents for ring in part))
    for subset, component in system.components.items():
        if len(subset) > 1 and not component.benzo and subset <= attached and subset & near:
            over = [part for part in outer if part & subset]
            if len(over) > 1 and all(component.key < system.components[part].key for part in over):
                return True
    return False


def _constructions(system, bases, whole=False, held=False):
    """Trees for each choice of parent component(s), with their selection key."""
    rows = []
    for base in bases:
        for parts in _partitions(system, base):
            made = _trees(system, parts, len(base))
            if made is None or whole and _breaks_component(system, parts, base):
                continue
            tree, near, paths = made
            chain = _chain(tree, near) if tree.center == -2 else None
            if not _whole_units(system, parts, base, frozenset(parts[i] for i in chain or ()), whole, held):
                continue
            depth = max(tree.order)
            named = [system.components[p] for p in parts]
            multiplied = _multiplicity(tree, near, named)
            inner = ({tree.center} if tree.center >= 0
                     else set(_chain(tree, near) or ()) if tree.center == -2 else set())
            if tree.center == -2 and not _mirrored(tree, near, named, inner):
                continue
            between = tuple(named[i].key for i in sorted(inner, key=lambda i: tree.order[i]) if i >= 0)
            layers = tuple(tuple(sorted(named[i].key for i in range(len(parts))
                                        if tree.order[i] == d and i not in inner))
                           for d in range(1, depth + 1))
            # P-25.3.4.2.2: the first-order prefixes and their locants come before
            # the choice of the prefixes of higher order.
            key = (-len(base), depth > 1, -tree.order.count(1), -multiplied, between, layers[:1])
            higher = tuple(-tree.order.count(d) for d in range(2, depth + 1)), layers[1:]
            rows.append((key, higher, tree, near, paths))
    return rows


def _chain(tree, near):
    """The parts between two parent components that share no interparent part."""
    paths = [[tree.parents[0]]]
    for path in paths:
        if path[-1] == tree.parents[1]:
            return path[1:-1]
        paths += [[*path, j] for j in near[path[-1]] if j not in path]
    return None


def _mirrored(tree, near, named, inner):
    """P-25.3.7.3: pairs of equal components around one central component."""
    path = _chain(tree, near)
    return (path is not None and len(path) % 2 == 1 and len(path) + 2 == len(tree.parts)
            and all(named[a].name == named[b].name for a, b in zip(path, path[::-1])))


def _multiplicity(tree, near, named):
    def shape(i):
        return named[i].name, tuple(sorted(shape(j) for j in near[i] if tree.order[j] == tree.order[i] + 1))
    total = 0
    for target in range(len(tree.parts)):
        groups = Counter(shape(i) for i in near[target]
                         if tree.order[i] == tree.order[target] + 1 and i != tree.center)
        total += sum(n for n in groups.values() if n > 1)
    return total


def _parents(system, held=False):
    """Groups of candidate parent sets, most senior component first.

    With ``held``, only the benzo heterocycles whose benzene ring also belongs to a retained name.
    """
    by = defaultdict(list)
    for subset, component in system.components.items():
        if component.name.startswith('cyclo') and component.name.endswith('a'):
            continue
        by[component.key, component.name].append(subset)
    ranked = sorted(by)
    # P-25.3.5.3: several heteromonocycles precede one benzo heterocycle.
    out = []
    for key, name in ranked:
        subsets = [subset for subset in by[key, name] if bool(system.owners.get(subset)) == held]
        if not subsets:
            continue
        if held:
            out.append((subsets, 1))
            continue
        benzo = system.components[subsets[0]].benzo
        if benzo:
            single = system.components[frozenset({benzo - 1})]
            alike = by.get((single.key, single.name), ())
            if len(alike) > 1 and not _apart(system, subsets, len(alike)):
                out.append((alike, 2))
        elif len(subsets[0]) == 2:
            # Nor does a retained bicycle: benzo[1,2-c:4,5-c']dipyrrole, not pyrrolo[3,4-f]isoindole.
            for alike in _like_rings_on_benzene(system, subsets):
                if not _apart(system, subsets, len(alike)):
                    out.append((alike, 2))
        out.append((subsets, 1))
    return out


def _like_rings_on_benzene(system, subsets):
    """Sets of like heteromonocycles ortho-fused to the benzene ring of one of ``subsets``."""
    found = []
    for subset in subsets:
        rings = [f for f in subset if system.carbocyclic(f) and len(system.faces[f]) == 6]
        if len(rings) != 1:
            continue
        ring, = rings
        hetero, = subset - {ring}
        if system.carbocyclic(hetero):
            continue  # Two cyclopentane rings are no parent components (P-25.3.2.1.1).
        name = system.components[frozenset({hetero})].name
        alike = sorted((frozenset({f}) for f in system.touching[ring]
                        if system.components[frozenset({f})].name == name
                        and all(system.numbers[i] == 6 for i in system.faces[f] & system.faces[ring])), key=min)
        if len(alike) > 1 and alike not in found:
            found.append(alike)
    return found


def _apart(system, subsets, count):
    """Whether ``count`` of the benzo heterocycles can be parents side by side."""
    return any(all(not system.region(a) & system.region(b) for a, b in combinations(chosen, 2))
               for chosen in combinations(subsets, count))


def fusion_name(numbers, edges, faces):
    """The name of one ortho- and peri-fused skeleton, or ''.

    P-52.2.4.4: a heterocycle whose attached components would have to be broken
    has no fusion name when the hydrocarbon has one that takes 'a' prefixes.
    """
    name = (_fusion_name(numbers, edges, faces, _STRICT) if len(faces) > 3 else '') or _fusion_name(
        numbers, edges, faces, True)
    if name or len(faces) < 4:
        return name
    if set(numbers) != {6} and _fusion_name((6,) * len(numbers), edges, faces, False):
        return ''
    return _fusion_name(numbers, edges, faces, False)


@lru_cache(maxsize=2048)
def _fusion_name(numbers, edges, faces, whole):
    if not 2 <= len(faces) <= _MAX_FACES:
        return ''
    system = _System(numbers, edges, faces)
    if not _ortho_fused(system) or any(frozenset({f}) not in system.components for f in range(len(faces))):
        return ''
    hetero = whole and set(numbers) != {6}
    # P-52.2.4.4.1.2: a benzo heterocycle is one component, which permits names that its rings and
    # the retained components apart do not. It gives way to any parent with a name (P-25.3.5.4).
    held = [(*row, True) for row in _parents(system, held=True)] if whole and whole != _STRICT else []
    for subsets, least, late in [(*row, False) for row in _parents(system)] + held:
        if hetero and all(system.carbocyclic(face) for face in subsets[0]):
            continue  # The parent component holds a heteroatom (P-25.3.1.3).
        bases = []
        for count in range(least, min(len(subsets), 6) + 1):
            for chosen in combinations(subsets, count):
                if count > 1 and any(len(system.region(a) & system.region(b)) > 1 for a, b in combinations(chosen, 2)):
                    continue
                bases.append(chosen)
        rows = _constructions(system, bases, whole, late)
        if not rows:
            continue
        best = min(row[0] for row in rows)
        names = {}
        for key, higher, tree, near, paths in rows:
            if key != best:
                continue
            writer = _Writer(system, tree, near, paths)
            states = writer.assignments()
            if not states:
                return ''
            for state in states:
                text = writer.text(state)
                if text:
                    rank = tuple(writer.stage(d, state) for d in range(1, max(tree.order) + 1))
                    if len({system.components[p].name for p in tree.parts}) > 1:
                        # P-25.3.4.2.2(b,c) compare locations by the attached locants first.
                        rank = (rank[0][2:] + rank[0][:2], *rank[1:])
                    rank = (rank[0], higher, *rank[1:])
                    names.setdefault(rank, set()).add(text)
        if not names:
            return ''
        text = min(names[min(names)], key=lambda text: (len(text), text))
        # P-25.3.2.1.1: a carbocycle with fewer than six members has no name as parent component.
        return '' if re.search(r'cyclo(?:prop|but|pent)a$', text) else text
    return ''


def may_have_fusion_name(numbers, edges, faces):
    """False only when no choice of components can be written as a fusion name.

    Every component must be fused to one other component nearer the parent
    (P-25.3.1.3). A ring that two attached components share has no place in
    such a tree. A name that exists but is not settled here counts as existing.
    """
    if not 2 <= len(faces) <= _MAX_FACES:
        return True
    system = _System(numbers, edges, faces)
    if not _ortho_fused(system) or any(frozenset({f}) not in system.components for f in range(len(faces))):
        return True
    if system._retained(frozenset(range(len(faces))), _retained_index()) is not None:
        return True
    partitions = _partitions(system, ())
    return len(partitions) > 400 or any(_trees(system, parts, 1) is not None for parts in partitions)


def _numbered(numbers, edges, faces):
    """Tied numberings of the whole system on a preferred drawing (P-25.3.3)."""
    from rdkit import Chem
    from .fused_system_parents import _drawn_numberings, _skeleton, _two_ring_numberings

    if len(faces) == 2:
        return _two_ring_numberings(numbers, edges, faces)
    query = _skeleton(numbers, edges, Chem)
    query.UpdatePropertyCache(strict=False)
    from .fused_numbering_extension import numberings, stands_in_a_row

    # The drawing search grows with the number of rings; a long straight row needs none. With a
    # ring of more than seven members nothing but a full row is settled by it.
    rows = () if len(faces) > 5 and stands_in_a_row(edges, faces) or len(faces) > 3 and max(map(len, faces)) > 7 else (
        _drawn_numberings(query))
    if not rows:
        # Four equal ring systems on alternate bonds make a tetraphenylene or tetranaphthylene
        # (P-25.1.2.4, P-25.1.2.5), which is the parent component and has its own orientation.
        if any(len(face) == 8 and sorted(i for other in faces if other != face for i in face & other) == sorted(face)
               for face in faces):
            return ()
        rows = numberings(numbers, edges, faces) or _drawn_numberings(query, stretched_octagon=True)
    return _symmetric(query, rows) if rows else ()


def _symmetric(query, rows):
    symmetry = query.GetSubstructMatches(query, uniquify=False, maxMatches=512)
    return tuple(sorted({tuple(row[match[i]] for i in range(len(row))) for row in rows for match in symmetry}))


@lru_cache(maxsize=1)
def _retained_keys():
    return {name: component.criteria for rows in _retained_index().values() for name, component in rows
            if None not in component.criteria}


def _base_seniority(name):
    """P-25.3.1.3 key of a retained base component; other base components rank alike behind them."""
    key = _retained_keys().get(name.rpartition(']')[2]) if '[' in name else None
    return (1,) if key is None else (0, key)


@lru_cache(maxsize=2048)
def fused_seniority(numbers, edges, faces):
    """P-44.2.2.2: ring sizes, horizontal row, fusion letters and numbers, base component, locants."""
    from .fused_numbering_extension import stands_in_a_row
    from .fused_orientation import fused_orientation_frontier
    from .fused_system_parents import _skeleton
    from rdkit import Chem

    name, rows = fused_parent(numbers, edges, faces)
    row = len(faces)
    if row > 2 and not stands_in_a_row(edges, faces):  # A straight row holds every ring.
        mol = _skeleton(numbers, edges, Chem)
        mol.UpdatePropertyCache(strict=False)
        drawing = fused_orientation_frontier(mol, allow_three_face_n_junction=True, allow_peri_fused=True,
                                             allow_multi_face_n_junction=True, allow_larger_system=True)
        row = max((c.horizontal_row_count for c in drawing.candidates), default=0) if drawing.admitted else 0
    descriptors = [text.split('-') for text in re.findall(r"\[([^\]]*)\]", name)]
    letters = tuple(re.findall(r'[a-z]', ''.join(part[-1] for part in descriptors if re.search('[a-z]', part[-1]))))
    cited = tuple(int(x) for part in descriptors if len(part) > 1 for x in re.findall(r'\d+', part[0]))
    locants = dict(rows[0])
    fused = [i for i in locants if sum(i in face for face in faces) > 1]
    return (tuple(sorted(-len(face) for face in faces)), -row, letters, cited,
            _base_seniority(name),
            _set_key(loc for i, loc in locants.items() if numbers[i] != 6),
            _set_key(locants[i] for i in fused if numbers[i] == 6))


def _open(name):
    """A complete name cites leading heteroatom locants without brackets."""
    return re.sub(r'^\[([\d,]+)\](?!annulene)', r'\1-', name)


_STEROID_RIM = ('1', '2', '3', '4', '5', '6', '7', '8', '14', '15', '16', '17', '13', '12', '11', '9', '10')
_STEROID_FUSIONS = (('5', '10'), ('8', '9'), ('13', '14'))


def _steroid_locants(numbers, edges):
    """P-25.3.3: cyclopenta[a]phenanthrene keeps its traditional numbering."""
    from rdkit import Chem

    from .fused_system_parents import _skeleton

    rim = list(zip(_STEROID_RIM, _STEROID_RIM[1:] + _STEROID_RIM[:1]))
    bonds = [(_STEROID_RIM.index(a), _STEROID_RIM.index(b)) for a, b in (*rim, *_STEROID_FUSIONS)]
    query = _skeleton((6,) * len(_STEROID_RIM), tuple(bonds), Chem)
    mol = _skeleton(numbers, edges, Chem)
    rows = []
    for match in mol.GetSubstructMatches(query, uniquify=False):
        row = [''] * len(numbers)
        for place, atom in enumerate(match):
            row[atom] = _STEROID_RIM[place]
        rows.append(tuple(row))
    return tuple(rows)


@lru_cache(maxsize=2048)
def fused_parent(numbers, edges, faces):
    """(name, tied numberings as rows of (atom, locant)) of a fused skeleton, or None."""
    if not 2 <= len(faces) <= _MAX_FACES or sum(len(face) >= 5 for face in faces) < 2:
        return None
    from .fused_system_parents import _helicene, _interior, _interior_locants, _polyphenylene

    for special in (_helicene, _polyphenylene):
        name, rows = special(numbers, edges, faces)
        if name:
            return name, tuple(tuple(enumerate(row)) for row in rows)
    system = _System(numbers, edges, faces)
    whole = frozenset(range(len(faces)))
    if not _ortho_fused(system):
        return None
    own = system._retained(whole, _retained_index())
    if own is not None:
        rows = own.numberings
        interior = _interior(edges, faces)
        if interior:
            rows = tuple(tuple(enumerate(row)) for row in (
                _interior_locants(system.mol, tuple(loc for _, loc in sorted(row)), interior)
                for row in rows) if row)
        return (_open(own.name), rows) if rows else None
    if len(faces) == 2:
        for ring, hetero in ((0, 1), (1, 0)):
            if (system.carbocyclic(ring) and len(faces[ring]) == 6 and not system.carbocyclic(hetero)
                    and len(faces[hetero]) >= 5
                    and all(numbers[i] == 6 for i in faces[0] & faces[1])):
                named = benzo_heterocycle(system, ring, hetero)
                return (_open(named[0]), named[1]) if named else None
        size = len(faces[0])
        if set(numbers) == {6} and size == len(faces[1]) and size > 4:
            from .constants import ROOTS
            rows = _numbered(numbers, edges, faces)
            if size in ROOTS and rows:
                return ROOTS[size] + 'alene', tuple(tuple(enumerate(row)) for row in rows)
    name = fusion_name(numbers, edges, faces)
    if len(faces) == 2:
        name = re.sub(r'\[a\](?=\[\d+\]annulene$)', '', name)
    elif re.fullmatch(r"benzo\[[\da',:-]+\](?:di|tri)\[\d+\]annulene", name):
        # P-25.3.7.1: the letters of like annulenes add nothing.
        name = re.sub(r"-a'*(?=[:\]])", '', name)
    rows = (_steroid_locants(numbers, edges) if name == 'cyclopenta[a]phenanthrene' else
            _numbered(numbers, edges, faces) if name else ())
    return (name, tuple(tuple(enumerate(row)) for row in rows)) if rows else None
