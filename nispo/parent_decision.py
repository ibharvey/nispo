"""The parent that P-41, P-44, P-51.4 and P-52.2 ask for, decided on the structure alone.

This module writes no names: :mod:`decided_parent_names` uses its answer when a finished name stands on another
parent, and ``tools/parent_watch.py`` compares the two. It lists the characteristic groups, takes the senior class (P-41, P-42, P-43),
lists every ring, ring assembly, linear phane, chain and functional parent that can hold groups of that class,
and hands them to the comparison of :mod:`parent_selection`.

What it does not know stays open: the decision then has several admissible parents, or says why the structure
is outside its scope. Compared are the criteria up to P-44.4.1.2; locants and prefixes come later.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from .parent_selection import ParentFacts, parent_frontier

# P-41 classes with a suffix or a functional class name.
ACID, ANHYDRIDE, ESTER, HALIDE, AMIDE, HYDRAZIDE = 7, 8, 9, 10, 11, 12
NITRILE, ALDEHYDE, KETONE, HYDROXY, HYDROPEROXIDE, AMINE, IMINE = 14, 15, 16, 17, 18, 19, 20
CLASS_NAMES = {ACID: "acid", ANHYDRIDE: "anhydride", ESTER: "ester", HALIDE: "acid halide", AMIDE: "amide",
               HYDRAZIDE: "hydrazide", NITRILE: "nitrile", ALDEHYDE: "aldehyde", KETONE: "ketone",
               HYDROXY: "hydroxy compound", HYDROPEROXIDE: "hydroperoxide", AMINE: "amine", IMINE: "imine", 99: "hydride"}

# P-42: the order of the acids, also used for their esters, halides, amides and hydrazides.
_CARBOXYLIC, _SULFONIC, _SULFINIC, _CARBONIC, _PHOSPHONIC, _PHOSPHORIC, _SULFURIC = range(7)
_CHALCOGENS = {8: 0, 16: 1, 34: 2, 52: 3}
_HALOGENS = {9: 0, 17: 1, 35: 2, 53: 3}
_HYDRIDE_ELEMENTS = {7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81}
_MAX_ATOMS = 220
_MIN_HETEROUNITS = 4        # P-51.4.1.1
_MIN_PHANE_NODES, _MIN_PHANE_RINGS = 7, 4        # P-52.2.5.1 (2)


@dataclass(frozen=True, slots=True)
class Group:
    """One characteristic group: ``atoms`` are those its suffix stands for."""

    rank: tuple[int, ...]
    atoms: frozenset[int]
    anchors: frozenset[int]      # a parent holds the group if it holds one of these atoms
    functional: bool = False     # the group is a parent of its own (carbonic, phosphoric ... acid)


@dataclass(frozen=True, slots=True)
class Candidate:
    kind: str                    # ring, assembly, linear-phane, chain, a-chain, hydride, functional
    skeleton: frozenset[int]
    groups: tuple[Group, ...]
    facts: ParentFacts

    @property
    def atoms(self):
        return self.skeleton.union(*(g.atoms for g in self.groups))


@dataclass(frozen=True, slots=True)
class ParentDecision:
    status: str                  # decided, open (several admissible parents), out-of-scope
    rank: tuple[int, ...] = ()
    parents: tuple[Candidate, ...] = ()
    reason: str = ""

    @property
    def class_name(self):
        return CLASS_NAMES.get(self.rank[0], "?") if self.rank else ""


class _Graph:
    def __init__(self, mol, chem):
        self.mol, self.chem = mol, chem
        self.z = [a.GetAtomicNum() for a in mol.GetAtoms()]
        self.h = [a.GetTotalNumHs() for a in mol.GetAtoms()]
        self.q = [a.GetFormalCharge() for a in mol.GetAtoms()]
        self.near = [tuple(n.GetIdx() for n in a.GetNeighbors()) for a in mol.GetAtoms()]
        self.order = {}
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            self.order[i, j] = self.order[j, i] = int(b.GetBondTypeAsDouble())
        self.rings = [frozenset(r) for r in mol.GetRingInfo().AtomRings()]
        self.ring_bonds = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in mol.GetBonds() if b.IsInRing()}
        self.systems = _systems(self.rings)
        self.system_of = {a: k for k, s in enumerate(self.systems) for a in s}

    def ring(self, i):
        return i in self.system_of

    def double(self, i, elements=(8, 16, 34, 52)):
        return [j for j in self.near[i] if self.order[i, j] == 2 and self.z[j] in elements and not self.ring(j)]

    def single(self, i):
        return [j for j in self.near[i] if self.order[i, j] == 1]


def _systems(rings):
    out = []
    for ring in rings:
        merged = [s for s in out if s & ring]
        out = [s for s in out if not s & ring] + [frozenset(ring.union(*merged))]
    return out


def _spectators(g):
    """Charged atoms of groups that are always prefixes: nitro, azido, diazo, isocyano."""
    ok = set()
    for i, q in enumerate(g.q):
        if q != 1 or g.z[i] != 7:
            continue
        minus = [j for j in g.near[i] if g.q[j] == -1]
        if len(minus) == 1 and (g.z[minus[0]] == 8 and len(g.double(i, (8,))) == 1 and not g.ring(i)
                                or g.z[minus[0]] in (6, 7) and not g.ring(i) and not g.ring(minus[0])
                                and any(g.z[j] == 7 or g.order[i, j] == 3 for j in g.near[i])):
            ok |= {i, minus[0]}
    return ok


def _acyl(g, i):
    """The atom is the centre of a carbon, sulfur or phosphorus acid derivative."""
    if g.z[i] == 6:
        return bool(g.double(i, (8, 16, 34, 52, 7)))
    return g.z[i] in (15, 16, 34) and bool(g.double(i))


def _hydrazine_nitrogen(g, k):
    """An acyclic nitrogen atom that is no nitroso or nitro group."""
    return g.z[k] == 7 and not g.ring(k) and not g.double(k)


def _acid_kind(g, c, core):
    """(P-42 rank, anchors, functional) of the acid at centre ``c``; ``core`` are the atoms of its groups."""
    rest = [j for j in g.near[c] if j not in core]
    if g.z[c] == 6:
        if g.ring(c) or len(rest) > 1:
            return None
        if not rest:
            return _CARBOXYLIC, frozenset({c}), False
        r = rest[0]
        if g.ring(r):
            return (_CARBOXYLIC, frozenset({r}), False) if g.order[c, r] == 1 else None
        if g.z[r] == 6:
            return _CARBOXYLIC, frozenset({c}), False
        if g.z[r] in (7, 8, 16, 34, 9, 17, 35, 53) and g.order[c, r] == 1:
            if g.z[r] == 7 and any(_hydrazine_nitrogen(g, k) for k in g.near[r]):
                return _CARBOXYLIC, frozenset({r}), False           # hydrazinecarboxylic acid
            return _CARBONIC, frozenset({c}), True
        return (_CARBOXYLIC, frozenset({r}), False) if g.z[r] in _HYDRIDE_ELEMENTS else None
    if g.z[c] == 16:
        oxo = len(g.double(c))
        if g.ring(c) or oxo not in (1, 2):
            return None
        if len(rest) == 1 and g.z[rest[0]] == 6 or len(rest) == 1 and g.ring(rest[0]) and g.z[rest[0]] == 7:
            return (_SULFONIC if oxo == 2 else _SULFINIC), frozenset({rest[0]}), False
        return (_SULFURIC, frozenset({c}), True) if oxo == 2 else None
    if g.z[c] == 15 and not g.ring(c):
        carbon = sum(g.z[j] == 6 for j in rest)
        return (_PHOSPHONIC if carbon else _PHOSPHORIC, frozenset({c}), True) if len(rest) == carbon <= 2 else None
    return None


def _acid_groups(g):
    """Acids, anhydrides, esters, halides, amides and hydrazides; None if one is not understood."""
    out, used = [], set()
    for c in range(len(g.z)):
        if g.z[c] not in (6, 15, 16) or g.q[c] or g.ring(c):
            continue
        doubles = g.double(c, (8, 16, 34, 52, 7) if g.z[c] == 6 else (8, 16))
        if not doubles or g.z[c] == 6 and len(doubles) != 1:
            continue
        if any(g.z[j] == 7 and (g.q[j] or any(g.z[k] not in (1, 6) for k in g.near[j] if k != c)) for j in doubles):
            if any(g.z[j] != 6 for j in g.single(c)):
                return None        # hydroximic acids, amidoximes: P-65.1.3, P-66.4.1
            continue
        oh, om, ester, halogen, amide, hydrazide, oxygen, peroxy = [], [], [], [], [], [], [], []
        for j in g.single(c):
            if g.z[j] in _CHALCOGENS and not g.ring(j):
                if g.h[j]:
                    oh.append(j)
                    continue
                far = [k for k in g.near[j] if k != c]
                if len(far) != 1:
                    return None if g.z[c] != 16 else out
                if g.z[far[0]] in _CHALCOGENS:
                    peroxy.append(j)
                elif g.z[far[0]] in (6, 15, 16, 5, 14, 7) and _acyl(g, far[0]) and not g.ring(far[0]):
                    oxygen.append(j)
                elif g.z[far[0]] == 6 and not g.ring(j):
                    ester.append(j)
                else:
                    om.append(j)
            elif g.z[j] in _HALOGENS:
                halogen.append(j)
            elif g.z[j] == 7 and not g.ring(j) and not g.q[j] and not any(
                    g.z[k] == 7 and g.order[j, k] == 2 for k in g.near[j]):       # not a diazenyl group
                (hydrazide if any(_hydrazine_nitrogen(g, k) for k in g.near[j]) else amide).append(j)
        if om or peroxy:
            return None
        if g.z[c] in (15, 16) and not (oh or ester or halogen or amide or hydrazide or oxygen):
            continue                # sulfones, phosphane oxides
        if not (oh or ester or halogen or amide or hydrazide or oxygen):
            continue                # aldehydes and ketones
        if g.z[c] == 16 and len(doubles) == 1 and not any(g.z[k] == 6 or g.ring(k) for k in g.near[c]):
            return None
        sites = [c, *doubles]
        # P-43.1 (a) and (c): the number of oxygen atoms first, then the atoms in -OH before those in =O.
        chalcogen = (*sorted(_CHALCOGENS.get(g.z[j], 9) for j in (*oh, *ester)), *sorted(_CHALCOGENS.get(g.z[j], 9) for j in doubles))
        polybasic = g.z[c] == 15
        if polybasic and (halogen or hydrazide) or polybasic and amide and (oh or ester or oxygen):
            return None
        if oxygen and (polybasic or g.z[c] == 16):
            return None             # polynuclear acids and mixed anhydrides: P-67.2, P-65.7
        if polybasic and oh and not ester and not amide:
            cls, core = ACID, oh
        elif oh and not polybasic and not (g.z[c] == 16 and ester):
            cls, core = ACID, oh
        elif oxygen:
            cls, core = ANHYDRIDE, oxygen
        elif ester:
            cls, core = ESTER, [*ester, *oh]
        elif halogen:
            cls, core = HALIDE, halogen
        elif hydrazide and not amide:      # with both it is a hydrazinecarboxamide (P-68.3.1.2.4)
            cls, core = HYDRAZIDE, hydrazide
        else:
            cls, core = AMIDE, amide
        # The carbamic acid and its esters keep the nitrogen atom, urea keeps both (P-65.2.1.4, P-66.1.6.1).
        kind = _acid_kind(g, c, {*doubles, *core[:1 if g.z[c] != 15 and g.z[c] != 16 else None]})
        if kind is None:
            return None
        rank, anchors, functional = kind
        if functional and g.z[c] == 6:
            core = [j for j in g.near[c] if j not in doubles]
        out.append(Group((cls, rank, len([x for x in chalcogen if x]), *chalcogen), frozenset({*sites, *core}), anchors, functional))
        used |= {*sites, *core}
    return out


def _other_groups(g, used):
    """Nitriles, carbonyl compounds, hydroxy compounds, amines and imines."""
    out = []
    for i, z in enumerate(g.z):
        if i in used or g.q[i]:
            continue
        exo = g.double(i)
        if z == 6 and not g.ring(i) and any(g.order[i, j] == 3 and g.z[j] == 7 for j in g.near[i]):
            rest = g.single(i)
            if len(rest) == 1 and (g.z[rest[0]] == 6 or g.ring(rest[0])):
                n = next(j for j in g.near[i] if g.order[i, j] == 3)
                out.append(Group((NITRILE,), frozenset({i, n}), frozenset({rest[0] if g.ring(rest[0]) else i})))
        elif z == 6 and len(exo) == 1:
            o, rest = exo[0], g.single(i)
            if any(g.order[i, j] == 2 and j != o for j in g.near[i]):
                continue            # ketenes, isocyanates
            chalcogen = _CHALCOGENS[g.z[o]]
            if g.ring(i):
                out.append(Group((KETONE, chalcogen), frozenset({i, o}), frozenset({i})))
            elif g.h[i]:
                anchor = next((j for j in rest if g.ring(j)), i)
                if all(g.z[j] == 6 or g.ring(j) for j in rest):
                    out.append(Group((ALDEHYDE, chalcogen), frozenset({i, o}), frozenset({anchor})))
            else:
                out.append(Group((KETONE, chalcogen), frozenset({i, o}), frozenset({i})))
        elif z in (16, 15) and exo and g.ring(i):
            out.append(Group((KETONE, 0), frozenset({i, *exo}), frozenset({i})))        # heterones, P-64.4
        elif z in _CHALCOGENS and g.h[i] and not g.ring(i) and len(g.near[i]) == 1:
            j = g.near[i][0]
            if g.z[j] in (6, 14) or g.ring(j):
                out.append(Group((HYDROXY, _CHALCOGENS[z]), frozenset({i}), frozenset({j})))
            elif z == g.z[j] == 8 and any(g.z[k] == 6 for k in g.near[j]):
                k = next(k for k in g.near[j] if k != i)
                out.append(Group((HYDROPEROXIDE,), frozenset({i, j}), frozenset({k})))
        elif z == 7 and not g.ring(i):
            if not g.near[i] or any(g.z[j] != 6 and (g.z[j] != 8 or g.order[i, j] == 2) for j in g.near[i]):
                continue
            double = [j for j in g.near[i] if g.order[i, j] == 2]
            if double:
                if g.order[i, double[0]] == 2 and len(g.double(double[0], (7, 8, 16, 34, 52))) == 1:
                    out.append(Group((IMINE,), frozenset({i}), frozenset({double[0]})))
            elif all(g.order[i, j] == 1 and g.z[j] == 6 for j in g.near[i]) and not any(
                    j not in g.system_of and _acyl(g, j) for j in g.near[i]):
                out.append(Group((AMINE,), frozenset({i}), frozenset(g.near[i])))
    return out


def _unmodelled(g, rank):
    """Functional parents that this module does not rank yet, if they could be senior to ``rank``."""
    for i, z in enumerate(g.z):
        if g.ring(i):
            continue
        near = [g.z[j] for j in g.near[i]]
        if z == 5 and 8 in near:
            return 'boron acid'
        if z == 7 and g.q[i] == 1 and any(g.z[j] == 8 and not g.q[j] and g.order[i, j] == 1 for j in g.near[i]) or \
                z == 7 and not g.q[i] and near.count(8) > 1:
            return 'nitric or nitrous acid'
        if z == 7 and any(g.z[j] == 6 and g.order[i, j] == 1 and any(g.order[j, k] == 3 for k in g.near[j]) for j in g.near[i]):
            return 'cyanamide'
        if z == 15 and not g.double(i) and any(n in _CHALCOGENS for n in near):
            return 'phosphorus(III) acid'
        if z in (17, 35, 53, 9) and any(n != 6 for n in near) or z in (17, 35, 53) and len(near) > 1:
            return 'halogen acid or hypervalent halogen'
        if z == 6 and sum(g.order[i, j] == 2 for j in g.near[i]) == 2 and (near == [7, 7] or any(n in (8, 16, 34) for n in near) and 7 not in near):
            return 'ketene or carbodiimide'
        if rank[0] < AMINE:
            continue
        if z == 15 and g.double(i):
            return 'phosphane oxide'
        if z == 7 and not g.q[i] and any(n in _CHALCOGENS for n in near):
            return 'hydroxylamine or sulfonamide'
        if z == 7 and any(g.q[j] == 1 and len(g.near[j]) == 3 for j in g.near[i]):
            return 'nitramide'
        if z in (16, 34, 52) and (g.double(i, (6, 7)) or any(n in (16, 34, 52) for n in near) and g.double(i)
                                  or sum(g.order[i, j] for j in g.near[i])+g.h[i] > 2 and not g.double(i)):
            return 'chalcogen hydride'
        if z in _CHALCOGENS and sum(n in _CHALCOGENS and not g.ring(j) and not g.double(j) for n, j in zip(near, g.near[i])) > 1:
            return 'chalcogen chain'
    return ''


def _elements(g, atoms):
    return tuple(sorted(Counter(g.z[a] for a in atoms).items()))


def _bond_counts(g, atoms):
    orders = [g.order[a, b] for a in atoms for b in g.near[a] if a < b and b in atoms]
    return sum(o > 1 for o in orders), sum(o == 2 for o in orders)


def _facts(g, kind, atoms, groups, rings=0, kekule=None):
    multiple, double = _bond_counts(kekule or g, atoms)
    return ParentFacts(principal_class=(), suffix_count=len(groups), kind=kind, elements=_elements(g, atoms),
                       ring_count=rings or None, multiple_count=multiple, double_count=double)


def _held(g, groups, atoms):
    """The groups that this parent cites as suffixes: one that is itself a link of the parent is not."""
    out = []
    for x in groups:
        if x.functional or not x.anchors & atoms:
            continue
        inner = x.atoms & atoms
        if any(g.z[i] != 6 for i in inner if not g.ring(i)):
            continue
        if x.rank[0] <= HYDRAZIDE and any(sum(n in atoms for n in g.near[i]) > 1 for i in inner):
            continue
        out.append(x)
    return tuple(out)


def _ring_count(g, atoms):
    bonds = sum(b <= atoms for b in g.ring_bonds)
    return bonds - len(atoms) + 1


def _ring_candidates(g, groups):
    out = []
    counts = [_ring_count(g, s) for s in g.systems]
    for k, system in enumerate(g.systems):
        out.append(('ring', system, counts[k]))
    # P-28, P-52.2.7: identical systems joined directly by single bonds. Joints at different places are allowed.
    joined = {}
    for (a, b), order in g.order.items():
        if a < b and g.ring(a) and g.ring(b) and g.system_of[a] != g.system_of[b] and order == 1:
            joined.setdefault(g.system_of[a], set()).add(g.system_of[b])
            joined.setdefault(g.system_of[b], set()).add(g.system_of[a])
    shape = [_shape(g, s) for s in g.systems]
    paths = [(k,) for k in range(len(g.systems))]
    while paths:
        longer = [(*p, n) for p in paths for n in joined.get(p[-1], ()) if n not in p and shape[n] == shape[p[0]]]
        out.extend(('assembly', frozenset().union(*(g.systems[k] for k in p)), sum(counts[k] for k in p))
                   for p in longer if p[0] < p[-1])
        paths = longer if len(longer) < 400 else []
    out.extend(('linear-phane', atoms, rings) for atoms, rings in _phanes(g, counts))
    return [Candidate(kind, atoms, held := _held(g, groups, atoms), _facts(g, 'ring', atoms, held, rings))
            for kind, atoms, rings in out]


def _shape(g, system):
    return g.chem.MolFragmentToSmiles(g.mol, sorted(system), isomericSmiles=False) if len(g.systems) > 1 else ''


def _phanes(g, counts):
    """P-52.2.5.1 (2): paths of nodes, a node being a ring system or an atom, that end in rings."""
    if len(g.systems) < _MIN_PHANE_RINGS:
        return
    node = {a: ('r', k) for a, k in g.system_of.items()}
    near = {}
    for (a, b) in g.order:
        x, y = node.get(a, ('a', a)), node.get(b, ('a', b))
        if x != y:
            near.setdefault(x, set()).add(y)
    size = 0
    for start in range(len(g.systems)):
        stack = [(('r', start), None, (('r', start),))]
        while stack:
            here, before, path = stack.pop()
            if here[0] == 'r' and here[1] > start and len(path) >= _MIN_PHANE_NODES:
                rings = [n[1] for n in path if n[0] == 'r']
                if len(rings) >= _MIN_PHANE_RINGS:
                    size += 1
                    if size > 3000:
                        return
                    yield (frozenset().union(*(g.systems[n[1]] if n[0] == 'r' else {n[1]} for n in path)),
                           sum(counts[k] for k in rings))
            stack.extend((n, here, (*path, n)) for n in near.get(here, ()) if n != before)


def _heterounits(g, path):
    """P-51.4.1.1: -SS-, -OO-, -N=N- and -NN- are one unit, unlike neighbours are separate units."""
    count, previous = 0, None
    for a in path:
        if g.z[a] != 6 and g.z[a] != previous:
            count += 1
        previous = g.z[a]
    return count


def _chain_candidates(g, groups):
    """The best carbon chains and 'a' chains for every number of groups."""
    acyclic = [i for i in range(len(g.z)) if not g.ring(i) and len(g.near[i]) > 0 or len(g.z) == 1]
    allowed = {i for i in acyclic if g.z[i] == 6 or len(g.near[i]) > 1 and g.z[i] in (8, 16, 34, 52, 7, 15, 14, 5)}
    allowed |= {i for i in acyclic if g.z[i] in (14, 15, 5)}
    if not groups or groups[0].rank[0] != NITRILE:       # a junior nitrile is a cyano prefix
        allowed -= {i for i in acyclic if g.z[i] == 6 and any(g.order[i, j] == 3 and g.z[j] == 7 for j in g.near[i])}
    best = {}

    def offer(kind, path):
        atoms = frozenset(path)
        mine = _held(g, groups, atoms)
        multiple, double = _bond_counts(g, atoms)
        hetero = sum(g.z[a] != 6 for a in atoms)
        key = (len(mine), hetero, len(atoms), multiple, double)
        rows = best.setdefault(kind, [key, {}])
        if key > rows[0]:
            rows[0], rows[1] = key, {}
        if key == rows[0]:
            rows[1][atoms] = tuple(mine)

    for start in acyclic:
        if start not in allowed or g.z[start] not in (6, 14, 15, 5):
            continue
        stack = [(start, None, (start,))]
        while stack:
            here, before, path = stack.pop()
            if here >= start and all(g.z[a] == 6 for a in path):
                offer('chain', path)
            if here > start and g.z[here] in (6, 14, 15, 5) and any(g.z[a] == 6 for a in path) and _heterounits(g, path) >= _MIN_HETEROUNITS:
                offer('a-chain', path)
            stack.extend((n, here, (*path, n)) for n in g.near[here] if n in allowed and n != before)
    return [Candidate(kind, atoms, mine, _facts(g, 'chain', atoms, mine))
            for kind, (_key, rows) in best.items() for atoms, mine in rows.items()]


def _hydride_candidates(g, groups):
    """P-44.1.2: hydrazines, diazenes, silanes, phosphanes ... outside rings, as chains of one element."""
    seen, out = set(), []
    for i, z in enumerate(g.z):
        if i in seen or g.ring(i) or z not in _HYDRIDE_ELEMENTS or g.q[i]:
            continue
        atoms, todo = set(), [i]
        while todo:
            a = todo.pop()
            if a not in atoms:
                atoms.add(a)
                todo.extend(n for n in g.near[a] if g.z[n] == z and not g.ring(n) and not g.q[n] and not (z == 7 and g.double(n)))
        seen |= atoms
        held = _held(g, groups, frozenset(atoms))
        if z == 7 and not held and (len(atoms) < 2 or any(g.double(n) and not g.ring(n) for a in atoms for n in g.near[a] if g.z[n] != 7)):
            continue
        out.append(Candidate('hydride', frozenset(atoms), held, _facts(g, 'chain', atoms, held)))
    return out


def _residues(g, atoms):
    """The number of -NH-C-CO- units of alpha-amino acids along a chain."""
    return sum(g.z[n] == 7 and any(g.z[a] == 6 and any(
        c != n and c in atoms and g.double(c, (8,)) for c in g.near[a]) for a in g.near[n] if a in atoms)
        for n in atoms)


def _frontier(g, candidates):
    """The senior candidates of the comparison, in two points kept wider than its facts allow.

    Ether chains named by 'a' nomenclature are no oxygen compounds in the sense of P-41, class 35, and the book's
    examples let a ring precede them; with other heteroatoms the choice between such a chain and a ring stays open.
    Two linear phanes are compared by their amplificants (P-44.2.2.2.6), which is not done here.
    """
    chains = [c for c in candidates if c.kind == 'a-chain']
    rings = [c for c in candidates if c.facts.kind == 'ring']
    others = [c for c in candidates if c.kind != 'a-chain']
    if chains and others and any(_residues(g, c.skeleton) > 1 for c in chains):
        # Peptides keep their amino acid names (P-103.3); both kinds of name are admissible here.
        front = [*parent_frontier(others, lambda c: c.facts), *parent_frontier(chains, lambda c: c.facts)]
    elif chains and others and (rings or any(c.kind == 'hydride' for c in others)):
        front = parent_frontier(others, lambda c: c.facts)
        ethers = all(set(dict(c.facts.elements)) <= {6, 8, 16, 34, 52} for c in chains)
        front = front if ethers else [*front, *parent_frontier(chains, lambda c: c.facts)]
    else:
        front = parent_frontier(candidates, lambda c: c.facts)
    if any(c.kind == 'linear-phane' for c in front):
        most = max(c.facts.ring_count for c in front if c.kind == 'linear-phane')
        front += [c for c in candidates if c.kind == 'linear-phane' and c.facts.ring_count == most and c not in front]
    return front


def _all_groups(g):
    """Every characteristic group, or None if an acid derivative is not understood."""
    acids = _acid_groups(g)
    if acids is None:
        return None
    return [*acids, *_other_groups(g, set().union(*(x.atoms for x in acids)))]


def senior_groups(mol, Chem) -> list[Group]:
    """The groups of the senior class, wherever they are in the structure."""
    mol = Chem.Mol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    groups = _all_groups(_Graph(mol, Chem)) or []
    rank = min((x.rank for x in groups), default=None)
    return [x for x in groups if x.rank == rank]


def decide_parent(mol, Chem) -> ParentDecision:
    """Return the admissible parents of a neutral compound, or why there is no decision."""
    if mol.GetNumAtoms() > _MAX_ATOMS:
        return ParentDecision('out-of-scope', reason='large')
    if len(Chem.GetMolFrags(mol)) > 1:
        return ParentDecision('out-of-scope', reason='several components')
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ParentDecision('out-of-scope', reason='radical')
    allowed = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
    if any(a.GetAtomicNum() not in allowed for a in mol.GetAtoms()):
        return ParentDecision('out-of-scope', reason='element')
    mol = Chem.Mol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    g = _Graph(mol, Chem)
    if any(q and i not in _spectators(g) for i, q in enumerate(g.q)):
        return ParentDecision('out-of-scope', reason='charge')
    groups = _all_groups(g)
    if groups is None:
        return ParentDecision('out-of-scope', reason='acid derivative')
    rank = min((x.rank for x in groups), default=(99,))
    senior = [x for x in groups if x.rank == rank]
    if rank[0] in (ANHYDRIDE, HALIDE):
        return ParentDecision('out-of-scope', rank, reason='functional class of two components')
    if missing := _unmodelled(g, rank):
        return ParentDecision('out-of-scope', rank, reason=missing)
    candidates = [*_ring_candidates(g, senior), *_chain_candidates(g, senior), *_hydride_candidates(g, senior)]
    candidates += [Candidate('functional', x.anchors, (x,), _facts(g, 'chain', x.anchors, (x,))) for x in senior if x.functional]
    if senior:
        most = max((len(c.groups) for c in candidates), default=0)
        candidates = [c for c in candidates if len(c.groups) == most]        # P-44.1.1
        if not most:
            return ParentDecision('out-of-scope', rank, reason='no candidate holds the group')
    if not candidates:
        return ParentDecision('out-of-scope', rank, reason='no candidate')
    if any(c.kind == 'functional' for c in candidates):
        candidates = [c for c in candidates if c.kind == 'functional']
        return ParentDecision('decided' if len(candidates) == 1 else 'open', rank, tuple(candidates))
    front = _frontier(g, candidates)
    return ParentDecision('decided' if len(front) == 1 else 'open', rank, tuple(front))


__all__ = ["Candidate", "Group", "ParentDecision", "decide_parent", "senior_groups", "CLASS_NAMES"]
