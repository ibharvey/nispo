"""Select the senior ring assembly among ring systems of different kinds.

P-28.1 forms a ring assembly only from identical cyclic units joined
directly by single bonds. When a molecule (or a substituent) holds other
ring systems as well, the assembly units are a subset of its ring systems.

Bare parent (P-44.2.1, P-44.2.2.2, P-44.2.2.2.7): every maximal assembly
and every ring system outside an assembly is ranked by the general ring
criteria (a) to (g), counting all rings and atoms of an assembly. A ring
assembly is the last polycyclic type in P-44.2.2.2, so any other polycyclic
system that ties with it through (g) is senior; that and every other tie is
left to the existing routes.

Substituent prefix (P-29): the free valence fixes the substituent parent, so
the assembly is the one that holds the unit carrying the free valence.

Uniform inputs (every ring system the same unit) keep the original path.
"""
from __future__ import annotations

from collections import Counter

from .molecule_iteration import iter_atoms, iter_bonds

# P-44.1.2: classes senior to the ring heteroatoms considered here. An
# acyclic atom of these elements can make a chain the parent, so decline.
_SENIOR_CLASS_ELEMENTS = frozenset({7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81})
_HALOGENS = frozenset({9, 17, 35, 53})


def _signatures(mol, Chem, systems):
    from .mapped_ring_parents import _core_graph
    base = Chem.Mol(mol)
    for atom in iter_atoms(base):
        atom.SetIsotope(0)
    Chem.RemoveStereochemistry(base)
    rows = []
    for core in systems:
        capped = _core_graph(base, Chem, core)
        if capped is None:
            return None
        chemical = Chem.Mol(capped[0])
        for atom in iter_atoms(chemical):
            atom.SetAtomMapNum(0)
        rows.append(Chem.MolToSmiles(chemical, isomericSmiles=False))
    return tuple(rows)


def _components(mol, Chem, systems, signatures):
    owner = {i: n for n, core in enumerate(systems) for i in core}
    adjacency = {n: set() for n in range(len(systems))}
    for bond in iter_bonds(mol):
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        left, right = owner.get(a), owner.get(b)
        if left is None or right is None or left == right:
            continue
        if bond.GetBondType() != Chem.BondType.SINGLE or bond.GetIsAromatic():
            continue
        if signatures[left] != signatures[right]:
            continue
        adjacency[left].add(right)
        adjacency[right].add(left)
    seen, rows = set(), []
    for start in range(len(systems)):
        if start in seen:
            continue
        stack, component = [start], set()
        while stack:
            current = stack.pop()
            if current in component:
                continue
            component.add(current)
            stack.extend(adjacency[current] - component)
        seen |= component
        rows.append(frozenset(component))
    return rows


def _ring_count(mol, atoms):
    return sum(1 for ring in mol.GetRingInfo().AtomRings() if set(ring) <= atoms)


def _key(mol, atoms):
    from .parent_selection import ring_seniority_key
    counts = Counter(mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms)
    return ring_seniority_key(tuple(sorted(counts.items())), _ring_count(mol, atoms))


def _chain_may_be_senior(mol, scope, cyclic):
    acyclic = [mol.GetAtomWithIdx(i) for i in scope if i not in cyclic]
    if any(a.GetAtomicNum() in _SENIOR_CLASS_ELEMENTS for a in acyclic):
        return True
    hetero = sum(1 for a in acyclic if a.GetAtomicNum() not in _HALOGENS | {1, 6})
    return hetero > 3


def select_assembly_systems(mol, Chem, scope, systems, mode, root):
    """Return the ring systems that form the assembly to name, or None."""
    signatures = _signatures(mol, Chem, systems)
    if signatures is None or len(set(signatures)) == 1:
        return systems
    components = _components(mol, Chem, systems, signatures)
    if mode == 'prefix':
        if root is None:
            return None
        unit = next((n for n, core in enumerate(systems) if root in core), None)
        if unit is None:
            return None
        chosen = next(c for c in components if unit in c)
        if len(chosen) < 2:
            return None
        return tuple(systems[n] for n in sorted(chosen))
    if mode != 'bare':
        return None
    assemblies = [c for c in components if len(c) > 1]
    if not assemblies:
        return None
    cyclic = frozenset().union(*systems)
    if _chain_may_be_senior(mol, scope, cyclic):
        return None
    candidates = []
    for component in components:
        atoms = frozenset().union(*(systems[n] for n in component))
        candidates.append((_key(mol, atoms), len(component) > 1, component))
    best = min(row[0] for row in candidates)
    leaders = [row for row in candidates if row[0] == best]
    if len(leaders) != 1 or not leaders[0][1]:
        return None
    return tuple(systems[n] for n in sorted(leaders[0][2]))
