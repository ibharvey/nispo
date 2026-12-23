"""P-28.2 / P-31.1.4.3.4 assemblies whose two units differ only in hydrogenation.

Two identical ring skeletons joined by one single bond stay one ring assembly
when hydro prefixes are needed on one of them, provided that the other unit is
still mancude (P-54.3). A pair of carbon monocycles is not handled here: a
benzene ring joined to a cyclohexane ring keeps its substitutive name.

The assembly is supplied as an ordinary ring-state skeleton, so substituents,
hydro prefixes and stereodescriptors use the shared renderer.
"""
from functools import lru_cache
from itertools import product

METHOD = 'component-assembly'
_MAX_ROWS = 64


def assembly_cores(mol, systems):
    """Disjoint pairs of equal-sized ring systems joined by one acyclic single bond."""
    if len(systems) < 2:
        return ()
    owner = {atom: i for i, core in enumerate(systems) for atom in core}
    links = {}
    for bond in mol.GetBonds():
        left, right = (owner.get(bond.GetBeginAtomIdx()), owner.get(bond.GetEndAtomIdx()))
        if left is not None and right is not None and left != right:
            links.setdefault(frozenset((left, right)), []).append(bond)
    neighbors = {}
    for pair in links:
        for unit in pair:
            neighbors.setdefault(unit, set()).update(pair - {unit})
    pairs = []
    for pair, bonds in links.items():
        left, right = sorted(pair)
        if (len(bonds) == 1 and bonds[0].GetBondTypeAsDouble() == 1
                and len(systems[left]) == len(systems[right])
                and neighbors[left] == {right} and neighbors[right] == {left}):
            pairs.append((systems[left], systems[right], bonds[0]))
    return tuple(pairs)


def _elements(graph, Chem):
    from .fused_system_parents import _skeleton

    return _skeleton([atom.GetAtomicNum() for atom in graph.GetAtoms()],
                     [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in graph.GetBonds()], Chem)


def _is_mancude(graph):
    from .ring_state_parent import _reference_states

    numbers = tuple(atom.GetAtomicNum() for atom in graph.GetAtoms())
    edges = tuple((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in graph.GetBonds())
    hydrogens = tuple(atom.GetTotalNumHs() for atom in graph.GetAtoms())
    return any(state[0] == hydrogens for state in _reference_states(numbers, edges))


def skeletons(mol, Chem, pair):
    """Numbered rows for one pair returned by :func:`assembly_cores`."""
    from .functional_ring_assemblies import _parent_name
    from .mapped_ring_parents import _core_graph, skeletons as unit_skeletons
    from .parent_selection import locant_key

    left, right, bond = pair
    if any(mol.GetAtomWithIdx(atom).GetAtomicNum() not in {6, 7, 8, 16} for atom in left | right):
        return ()
    prepared = [_core_graph(mol, Chem, core) for core in (left, right)]
    if None in prepared or all(atom.GetAtomicNum() == 6 for atom in prepared[0][0].GetAtoms()) and (
            prepared[0][0].GetNumBonds() == prepared[0][0].GetNumAtoms()):
        return ()
    mancude = [_is_mancude(graph) for graph, _original in prepared]
    if mancude[0] == mancude[1]:
        return ()  # Equal units are ordinary P-28 assemblies with their own writer.
    source = mancude.index(True)
    graph, original = prepared[source]
    other, other_original = prepared[1 - source]
    query = _elements(graph, Chem)
    matches = _elements(other, Chem).GetSubstructMatches(query, uniquify=False, maxMatches=_MAX_ROWS)
    if not matches or len(matches[0]) != other.GetNumAtoms() or other.GetNumBonds() != graph.GetNumBonds():
        return ()
    rows = tuple(row for row in unit_skeletons(mol, Chem, (left, right)[source]) if not row[5])
    if not rows or len({row[0] for row in rows}) != 1 or any(
            len(row) != 8 or not _named_as_ring(row) for row in rows):
        return ()
    position = {atom: i for i, atom in enumerate(original)}
    first_maps = {tuple(sorted(zip(row[1], row[2], strict=True))) for row in rows}
    second_maps = {tuple(sorted((other_original[match[position[atom]]], locant)
                                for atom, locant in numbering))
                   for numbering, match in product(first_maps, matches)}
    ends = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
    found = []
    for one, two in product(first_maps, second_maps):
        for plain, primed in ((dict(one), dict(two)), (dict(two), dict(one))):
            junctions = tuple(numbering[next(iter(ends & numbering.keys()))]
                              for numbering in (plain, primed))
            keys = tuple(map(locant_key, junctions))
            if keys[0] > keys[1]:
                continue
            mapping = {**plain, **{atom: locant + "'" for atom, locant in primed.items()}}
            found.append((keys, junctions, mapping))
    if not found:
        return ()
    lowest = min(row[0] for row in found)
    result = []
    for keys, junctions, mapping in found:
        if keys != lowest:
            continue
        parent = _parent_name(rows[0][0], 2, (junctions,))
        sequence = tuple(sorted(mapping, key=lambda atom: locant_key(mapping[atom])))
        inverse = {atom: i for i, atom in enumerate(sequence)}
        edges = tuple((inverse[item.GetBeginAtomIdx()], inverse[item.GetEndAtomIdx()])
                      for item in mol.GetBonds()
                      if item.GetBeginAtomIdx() in inverse and item.GetEndAtomIdx() in inverse)
        row = (parent, sequence, tuple(mapping[atom] for atom in sequence),
               tuple(mol.GetAtomWithIdx(atom).GetAtomicNum() for atom in sequence),
               edges, False, (), METHOD)
        if parent and row not in result:
            result.append(row)
    return tuple(result) if len(result) <= _MAX_ROWS else ()


def _named_as_ring(row):
    return row[7] in {'Hantzsch-Widman', 'monocyclic', 'retained-fused', 'benzo-heterocycle'} or (
        row[7].startswith('component-fused'))


@lru_cache(maxsize=1024)
def references(locants, numbers, edges):
    """Hydrogen states of both units; the bond between them is never double."""
    from .ring_state_parent import _reference_states

    primed = frozenset(i for i, locant in enumerate(locants) if locant.endswith("'"))
    link = next(edge for edge in edges if (edge[0] in primed) != (edge[1] in primed))
    units = []
    for atoms in (sorted(set(range(len(numbers))) - primed), sorted(primed)):
        position = {atom: i for i, atom in enumerate(atoms)}
        local = tuple((position[a], position[b]) for a, b in edges if a in position and b in position)
        junction = position[link[0] if link[0] in position else link[1]]
        states = []
        for hydrogens, indicated, bonds in _reference_states(
                tuple(numbers[atom] for atom in atoms), local):
            if not hydrogens[junction]:
                continue  # A junction atom without hydrogen cannot carry the other unit.
            reduced = {atom: hydrogens[i] - (i == junction) for atom, i in position.items()}
            states.append((reduced, tuple(atoms[i] for i in indicated if reduced[atoms[i]]),
                           tuple((atoms[a], atoms[b], aromatic, order)
                                 for a, b, aromatic, order in bonds)))
        units.append(states)
    return tuple((tuple({**one[0], **two[0]}[i] for i in range(len(numbers))),
                  tuple(sorted(one[1] + two[1])), one[2] + two[2] + ((*link, False, 1.0),))
                 for one, two in product(*units))
