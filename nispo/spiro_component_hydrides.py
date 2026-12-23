"""P-24.5 spiro parents whose components keep their mancude names.

P-31.1.4.2.4 and P-31.1.4.3.4 cite hydro prefixes and indicated hydrogen in
front of the complete spiro name, so a component contributes only its bare
name and locants. The spiro atom needs no indicated hydrogen of its own: its
two bonds to the other component already take it out of the pi system.

A row supplied here is an ordinary ring-state skeleton. `references` gives the
matching hydrogen populations, with a saturated component held saturated.
"""
from functools import lru_cache
from itertools import product
import re

METHOD = 'component-spiro'
_MONOCYCLES = frozenset({'monocyclic', 'Hantzsch-Widman'})
_MAX_ROWS = 64
_SPIRO = re.compile(r"spiro\[(.+?)-(\d+[a-z]?),(\d+[a-z]?)'-(.+)\]")


def _units(graph):
    """Split at the only spiro atom; every other atom has at most three ring bonds."""
    crowded = [atom.GetIdx() for atom in graph.GetAtoms() if atom.GetDegree() > 3]
    if len(crowded) != 1 or graph.GetAtomWithIdx(crowded[0]).GetAtomicNum() != 6:
        return None
    junction = crowded[0]
    parts, unseen = [], set(range(graph.GetNumAtoms())) - {junction}
    while unseen:
        reached, pending = set(), [min(unseen)]
        while pending:
            atom = pending.pop()
            if atom in reached:
                continue
            reached.add(atom)
            pending.extend(n.GetIdx() for n in graph.GetAtomWithIdx(atom).GetNeighbors()
                           if n.GetIdx() != junction)
        unseen -= reached
        parts.append(reached | {junction})
    return (junction, parts) if len(parts) == 2 else None


def _component(graph, Chem, atoms, junction):
    """All tied numberings of one unit that give the spiro atom its lowest locant."""
    from .mapped_ring_parents import _local_skeletons
    from .parent_selection import locant_key
    from .ring_state_parent import _LOCATED_BENZO_NAMES

    original = tuple(sorted(atoms))
    position = {atom: i for i, atom in enumerate(original)}
    unit = Chem.RWMol()
    for index in original:
        source = graph.GetAtomWithIdx(index)
        atom = Chem.Atom(source.GetAtomicNum())
        atom.SetNumExplicitHs(2 if index == junction else source.GetTotalNumHs())
        atom.SetNoImplicit(True)
        unit.AddAtom(atom)
    kekule = Chem.Mol(graph)
    try:
        Chem.Kekulize(kekule, clearAromaticFlags=True)
        for bond in kekule.GetBonds():
            left, right = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if left in position and right in position:
                unit.AddBond(position[left], position[right], bond.GetBondType())
        unit = unit.GetMol()
        Chem.SanitizeMol(unit)
    except (ValueError, RuntimeError):
        return None
    rows = tuple(row for row in _local_skeletons(
        unit, Chem, any(atom.GetIsAromatic() for atom in unit.GetAtoms()), False))
    if (not rows or len({row[0] for row in rows}) != 1
            or any(len(row) != 8 or not _usable(row) for row in rows)):
        return None
    site = position[junction]
    located = [(locant_key(row[2][tuple(row[1]).index(site)]), row) for row in rows]
    lowest = min(key for key, _row in located)
    return tuple((_LOCATED_BENZO_NAMES.get(row[0], row[0]), tuple(original[i] for i in row[1]), tuple(row[2]), bool(row[5]), row[7])
                 for key, row in located if key == lowest)


def _usable(row):
    return row[7] in _MONOCYCLES | {'retained-fused', 'benzo-heterocycle', 'von-Baeyer'} or (
        row[7].startswith('component-fused'))


def skeletons(graph, Chem):
    """Ring-state rows for a bare two-component spiro core with capped hydrogens."""
    from .formatting import prefix_alphabetization_key
    from .parent_selection import locant_key

    rings = graph.GetNumBonds() - graph.GetNumAtoms() + 1
    if not 3 <= rings <= 9 or graph.GetNumAtoms() > 40 or any(
            atom.GetAtomicNum() not in {6, 7, 8, 16} or atom.GetFormalCharge()
            or atom.GetNumRadicalElectrons() for atom in graph.GetAtoms()):
        return ()
    split = _units(graph)
    if split is None:
        return ()
    junction, parts = split
    units = [_component(graph, Chem, atoms, junction) for atoms in parts]
    if None in units or all(unit[0][3] for unit in units):
        return ()  # Fully saturated components already carry complete hydride names.
    if all(unit[0][4] in _MONOCYCLES for unit in units):
        return ()  # P-24.2 names two monocycles as one spiro alicycle.
    alike = units[0][0][0] == units[1][0][0]
    if not alike:
        units.sort(key=lambda unit: prefix_alphabetization_key(unit[0][0]))
    rows, orders = [], (units, units[::-1]) if alike else (units,)
    for first_rows, second_rows in orders:
        for first, second in product(first_rows, second_rows):
            sites = [dict(zip(row[1], row[2], strict=True))[junction] for row in (first, second)]
            if alike:
                if locant_key(sites[0]) > locant_key(sites[1]):
                    continue
                parent = f"{sites[0]},{sites[1]}'-spirobi[{first[0]}]"
            else:
                parent = f"spiro[{first[0]}-{sites[0]},{sites[1]}'-{second[0]}]"
            mapping = {atom: (locant + "'" if primed else locant)
                       for primed, row in ((True, second), (False, first))
                       for atom, locant in zip(row[1], row[2], strict=True)}
            sequence = tuple(sorted(mapping, key=lambda atom: locant_key(mapping[atom])))
            inverse = {atom: i for i, atom in enumerate(sequence)}
            edges = tuple((inverse[bond.GetBeginAtomIdx()], inverse[bond.GetEndAtomIdx()])
                          for bond in graph.GetBonds())
            row = (parent, sequence, tuple(mapping[atom] for atom in sequence),
                   tuple(graph.GetAtomWithIdx(atom).GetAtomicNum() for atom in sequence),
                   edges, False, (), METHOD)
            if row not in rows:
                rows.append(row)
            if len(rows) > _MAX_ROWS:
                return ()
    return tuple(rows)


def is_mancude_spiro(skeleton):
    """Whether a skeleton row came from this module."""
    return (len(skeleton) == 8 and skeleton[7] == METHOD and not skeleton[5]
            and ('spiro[' in skeleton[0] or 'spirobi[' in skeleton[0]))


@lru_cache(maxsize=1024)
def references(parent, locants, numbers, edges):
    """Hydrogen states of the parent with its saturated component kept saturated."""
    from .parent_selection import locant_key
    from .ring_state_parent import _reference_states

    junction = next(i for i in range(len(numbers)) if sum(i in edge for edge in edges) == 4)
    primed = {i: locant[:-1] for i, locant in enumerate(locants) if locant.endswith("'")}
    plain = {i: locant for i, locant in enumerate(locants) if i not in primed}
    saturated = set()
    match = _SPIRO.fullmatch(parent)
    if match is not None:
        for name, unit in ((match[1], plain), (match[4], {**primed, junction: match[3]})):
            ordered = sorted(unit, key=lambda i, unit=unit: locant_key(unit[i]))
            if _saturated_name(name, tuple(numbers[i] for i in ordered)):
                saturated.update(ordered)
    return tuple((hydrogens, tuple(i for i in indicated if i not in saturated), bonds)
                 for hydrogens, indicated, bonds in _reference_states(
                     numbers, edges, allow_tetravalent_carbon=True,
                     saturated_atoms=tuple(sorted(saturated))))


def _saturated_name(name, numbers):
    from .ring_state_parent import _hw_name

    if name.endswith('ane') and 'cyclo' in name:
        return True
    return 3 <= len(numbers) <= 10 and _hw_name(numbers, True) == name
