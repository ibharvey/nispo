"""P-25.4 bridged fused systems as ordinary ring-state parents.

A ring system that no fusion name covers is split into a fused system and
independent divalent bridges. The parent word carries the bridges and the
mancude fused name, so hydro prefixes, substituents, suffixes and attachment
locants come from the shared ring-state renderer. Bridgeheads are fused atoms
with one hydrogen to give up; a bridge bond takes the place of that hydrogen.

P-25.4.3.4.2 selects the split: most rings, then most atoms, before bridging.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product

METHOD = 'component-bridged-fused'
_ELEMENTS = frozenset({6, 7, 8, 16})
_MAX_ATOMS = 36
_MAX_BRIDGES = 3
_MAX_PATHS = 60
_MAX_COMPOSITE = 3
_MAX_ROWS = 128


@lru_cache(maxsize=2048)
def _fused_core(smiles):
    """Name one element skeleton as a fused system with all tied numberings.

    ``None`` means it is no fused system; an empty tuple, one without a name here.
    """
    from rdkit import Chem
    from .fused_system_parents import _mancude
    from .mapped_ring_parents import _local_skeletons
    from .ring_state_parent import _LOCATED_BENZO_NAMES

    query = Chem.MolFromSmiles(smiles, sanitize=False)
    Chem.FastFindRings(query)
    numbers = tuple(atom.GetAtomicNum() for atom in query.GetAtoms())
    edges = tuple((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in query.GetBonds())
    mol = _mancude(numbers, edges, Chem)
    if mol is None:
        return None
    faces = tuple(map(frozenset, mol.GetRingInfo().AtomRings()))
    if (len(faces) != len(edges) - len(numbers) + 1
            or sum(len(face) >= 5 for face in faces) < 2
            or not all(bond.IsInRing() for bond in mol.GetBonds())
            or any(len(one & two) not in {0, 2} for one, two in combinations(faces, 2))):
        return None  # P-52.2.4.1: at least two fused rings of five or more atoms.
    rows = tuple(row for row in _local_skeletons(
        mol, Chem, any(atom.GetIsAromatic() for atom in mol.GetAtoms()), False)
        if not row[5] and len(row) == 8
        and (row[7] in {'retained-fused', 'benzo-heterocycle'} or row[7].startswith('component-fused')))
    if not rows or len({row[0] for row in rows}) != 1:
        return ()
    symmetry = query.GetSubstructMatches(query, uniquify=False, maxMatches=_MAX_ROWS)
    numberings = set()
    for row, match in product(rows, symmetry):
        locants = dict(zip(row[1], row[2], strict=True))
        numberings.add(tuple(locants[match[i]] for i in range(len(match))))
    return _LOCATED_BENZO_NAMES.get(rows[0][0], rows[0][0]), query, tuple(sorted(numberings)), faces


def _paths(mol):
    """Every admissible bridge as (word, composite, oriented atoms, end-to-head pairs)."""
    from .extended_fused_bridges import _extended_paths
    from .simple_fused_bridges import _bridge_paths, _bridge_prefix

    found = []
    for path, boundary in _bridge_paths(mol):
        word = _bridge_prefix([mol.GetAtomWithIdx(i) for i in path])
        if word and len({end for end, _head in boundary}) == min(2, len(path)):
            found.append((((word, False, tuple(path)),), tuple(boundary)))
    for boundary, specs in _extended_paths(mol):
        found.append((tuple((word, word.startswith('('), tuple(path)) for word, path in specs),
                      tuple(boundary)))
    return tuple(row for row in found if all(
        mol.GetAtomWithIdx(head).GetDegree() == 3 for _end, head in row[1]))


def _splits(mol):
    """Fused systems left by the fewest bridges, largest first."""
    from .fused_system_parents import _skeleton
    from rdkit import Chem

    paths = _paths(mol)
    if not paths or len(paths) > _MAX_PATHS:
        return
    ring_count = mol.GetNumBonds() - mol.GetNumAtoms() + 1
    for count in range(1, min(_MAX_BRIDGES, ring_count - 2) + 1):
        groups = defaultdict(list)
        for chosen in combinations(paths, count):
            bridge = [atom for specs, _boundary in chosen for atom in specs[0][2]]
            heads = [head for _specs, boundary in chosen for _end, head in boundary]
            if len(set(bridge)) == len(bridge) and len(set(heads)) == len(heads) and not set(bridge) & set(heads):
                groups[len(bridge)].append((chosen, frozenset(bridge)))
        for _size, options in sorted(groups.items()):
            named = []
            for chosen, bridge in options:
                atoms = tuple(i for i in range(mol.GetNumAtoms()) if i not in bridge)
                position = {atom: i for i, atom in enumerate(atoms)}
                edges = [(position[bond.GetBeginAtomIdx()], position[bond.GetEndAtomIdx()])
                         for bond in mol.GetBonds()
                         if bond.GetBeginAtomIdx() in position and bond.GetEndAtomIdx() in position]
                degree = Counter(i for edge in edges for i in edge)
                if any(degree[i] not in {2, 3} for i in range(len(atoms))):
                    continue
                skeleton = _skeleton([mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms], edges, Chem)
                core = _fused_core(Chem.MolToSmiles(skeleton))
                if core is None:
                    continue
                if not core:
                    return  # A smaller bridge would leave a senior system unnamed.
                match = skeleton.GetSubstructMatch(core[1])
                if len(match) == len(atoms):
                    named.append((chosen, core, tuple(atoms[i] for i in match)))
            if named:
                yield from named
                return


def _extent(split):
    """Number of bridges, then number of bridge atoms, of one split."""
    return len(split[0]), sum(len(specs[0][2]) for specs, _boundary in split[0])


def _core_key(mol, split):
    """The remaining P-25.4.3.4.2 criteria that do not depend on numbering."""
    from .parent_selection import ring_seniority_key

    chosen, core, atoms = split
    elements = tuple(sorted(Counter(mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms).items()))
    return (sum(count for element, count in elements if element != 6),
            ring_seniority_key(elements, len(core[3])),
            tuple(-size for size in sorted(map(len, core[3]), reverse=True)),
            sum(specs[0][1] for specs, _boundary in chosen),
            # Double bonds belong in the fused system rather than in a bridge.
            sum(mol.GetBondBetweenAtoms(one, two).GetBondTypeAsDouble() == 2
                for specs, _boundary in chosen for one, two in zip(specs[0][2], specs[0][2][1:])))


def _numbered(mol, chosen, atoms, locants):
    """Yield (key, bridge words, all locants) for one numbering of the fused core."""
    from .constants import MULT
    from .formatting import COMPLEX_MULT, prefix_alphabetization_key
    from .parent_selection import locant_key

    mapping = dict(zip(atoms, locants, strict=True))
    highest = max(locant_key(locant)[1] for locant in locants)
    for selection in product(*(specs for specs, _boundary in chosen)):
        groups, oriented = defaultdict(list), []
        for (word, composite, path), (_specs, boundary) in zip(selection, chosen, strict=True):
            head = {end: site for end, site in boundary}
            if len(path) == 1:
                labels = tuple(sorted((mapping[site] for _end, site in boundary), key=locant_key))
                run = path
            else:
                labels = (mapping[head[path[0]]], mapping[head[path[-1]]])
                run = path if locant_key(labels[0]) > locant_key(labels[1]) else path[::-1]
                if not composite:
                    labels = tuple(sorted(labels, key=locant_key))
            groups[word].append(labels)
            oriented.append((tuple(sorted(map(locant_key, labels), reverse=True)), run))
        words = []
        for word, rows in sorted(groups.items(), key=lambda item: prefix_alphabetization_key(item[0])):
            rows.sort(key=lambda pair: tuple(map(locant_key, pair)))
            multiple = '' if len(rows) == 1 else (
                COMPLEX_MULT if word.startswith('(') else MULT).get(len(rows))
            if multiple is None:
                break
            words.append((tuple(rows), ':'.join(','.join(pair) for pair in rows) + '-' + multiple + word))
        else:
            complete, number = dict(mapping), highest
            # P-25.4.3.1.2: bridge atoms follow from the highest bridgehead.
            for _heads, run in sorted(oriented, reverse=True):
                for atom in run:
                    number += 1
                    complete[atom] = str(number)
            heads = tuple(sorted(locant_key(label) for rows, _text in words for pair in rows for label in pair))
            hetero = tuple(sorted(
                (locant_key(complete[atom]), {8: 0, 16: 1, 7: 2}[mol.GetAtomWithIdx(atom).GetAtomicNum()])
                for _heads, run in oriented for atom in run
                if mol.GetAtomWithIdx(atom).GetAtomicNum() != 6))
            cited = tuple(tuple(tuple(map(locant_key, pair)) for pair in rows) for rows, _text in words)
            key = heads, cited, tuple(row[0] for row in hetero), tuple(row[1] for row in hetero)
            yield key, '-'.join(text for _rows, text in words), complete


def skeletons(mol, Chem):
    """Ring-state rows for a bare core with capped hydrogens, or nothing."""
    from .catacondensed_numbering import peripheral_numbering_frontier
    from .parent_selection import locant_key

    ring_count = mol.GetNumBonds() - mol.GetNumAtoms() + 1
    if (ring_count < 3 or not 9 <= mol.GetNumAtoms() <= _MAX_ATOMS
            or any(atom.GetAtomicNum() not in _ELEMENTS or atom.GetDegree() not in {2, 3}
                   or atom.GetFormalCharge() or atom.GetNumRadicalElectrons()
                   for atom in mol.GetAtoms())):
        return ()
    if peripheral_numbering_frontier(
            mol, allow_three_face_n_junction=True, allow_multi_face_n_junction=True,
            allow_larger_system=True, allow_shared_carbon_junctions=True,
            allow_peri_fused=True).admitted:
        return ()  # A complete fused drawing never needs a bridge.
    working = Chem.Mol(mol)
    try:
        Chem.Kekulize(working, clearAromaticFlags=True)
    except (ValueError, RuntimeError):
        return ()
    splits = tuple(_splits(working))
    if not splits:
        return ()
    bare = Chem.RWMol(working)
    for bond in bare.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
    for atom in bare.GetAtoms():
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    bare.UpdatePropertyCache()
    if any(_extent(split) < _extent(splits[0]) for split in _splits(bare)):
        return ()  # The senior system needs a bridge doubly bonded to its head.
    ranked = [(_core_key(working, split), split) for split in splits]
    senior = min(key for key, _split in ranked)
    splits = [split for key, split in ranked if key == senior]
    if any(specs[0][1] and len(specs[0][2]) > _MAX_COMPOSITE
           for split in splits for specs, _boundary in split[0]):
        return ()  # Longer composite bridges have no independent reader to confirm them.
    if len({split[1][0] for split in splits}) != 1:
        return ()  # Component seniority beyond the shared key is not decided here.
    found = []
    for chosen, core, atoms in splits:
        for locants in core[2]:
            for key, words, complete in _numbered(working, chosen, atoms, locants):
                found.append((key, words, complete, atoms))
    if not found:
        return ()
    lowest = min(row[0] for row in found)
    result = []
    for key, words, complete, atoms in found:
        if key != lowest:
            continue
        name = splits[0][1][0]
        parent = words + ('-' if name[0].isdigit() else '') + name
        sequence = tuple(sorted(complete, key=lambda atom: locant_key(complete[atom])))
        inverse = {atom: i for i, atom in enumerate(sequence)}
        edges = tuple((inverse[bond.GetBeginAtomIdx()], inverse[bond.GetEndAtomIdx()])
                      for bond in mol.GetBonds())
        doubles = tuple(sorted(
            tuple(sorted((inverse[bond.GetBeginAtomIdx()], inverse[bond.GetEndAtomIdx()])))
            for bond in working.GetBonds() if bond.GetBondTypeAsDouble() == 2
            and bond.GetBeginAtomIdx() not in atoms and bond.GetEndAtomIdx() not in atoms))
        row = (parent, sequence, tuple(complete[atom] for atom in sequence),
               tuple(mol.GetAtomWithIdx(atom).GetAtomicNum() for atom in sequence), edges, False,
               ((len(atoms), doubles, name, senior[3]),), METHOD)
        if row not in result:
            result.append(row)
    return tuple(result) if len(result) <= _MAX_ROWS else ()


@lru_cache(maxsize=1024)
def references(numbers, edges, bridging):
    """Hydrogen states of the mancude fused system, with the bridges put on."""
    from .ring_state_parent import _HW_VALENCE, _reference_states

    ((count, doubles, _core, _composite),) = bridging
    # Fused locants sort before the bridge atoms, which continue the numbering.
    core_edges = tuple(edge for edge in edges if max(edge) < count)
    joints = Counter(min(edge) for edge in edges if min(edge) < count <= max(edge))
    degree = Counter(i for edge in edges for i in edge)
    pi = Counter(i for edge in doubles for i in edge)
    outer = tuple(_HW_VALENCE[numbers[i]] - degree[i] - pi[i] for i in range(count, len(numbers)))
    extra = tuple((*edge, False, 2.0 if tuple(sorted(edge)) in doubles else 1.0)
                  for edge in edges if max(edge) >= count)
    states = []
    for hydrogens, indicated, bonds in _reference_states(numbers[:count], core_edges):
        reduced = tuple(value - joints[i] for i, value in enumerate(hydrogens))
        if min(reduced) < 0:
            continue
        states.append((reduced + outer, tuple(i for i in indicated if reduced[i]), bonds + extra))
    return tuple(states)


def _ring_sizes(count, edges):
    from rdkit import Chem
    from .fused_system_parents import _skeleton

    rings = _skeleton((6,) * count, edges, Chem).GetRingInfo().AtomRings()
    return tuple(-size for size in sorted(map(len, rings), reverse=True))


def seniority_details(mol, skeleton):
    """P-44.2.2.2.4 criteria (a)-(h) and (n) for one bridged parent row.

    The fifth entry names the fused system: the comparison treats two different
    systems with equal ring seniority as undecided. Criteria about dependent
    or polyvalent bridges do not arise, because no such bridge is built here.
    """
    from .parent_selection import locant_key, ring_seniority_key
    from .ring_parent_selection import aromatic_bond_counts

    _parent, sequence, locants, numbers, edges, _saturated, ((count, _doubles, core, composite),) = skeleton[:7]
    core_edges = [edge for edge in edges if max(edge) < count]
    rings = len(core_edges) - count + 1
    elements = tuple(sorted(Counter(numbers[:count]).items()))
    heads = tuple(sorted(locant_key(locants[min(edge)]) for edge in edges
                         if min(edge) < count <= max(edge)))
    hetero = tuple((locant_key(locants[i]), {8: 0, 16: 1, 7: 2}[numbers[i]])
                   for i in range(count, len(numbers)) if numbers[i] != 6)
    doubles = aromatic_bond_counts(mol, sequence[:count])[1]
    return (-rings, -count, sum(number != 6 for number in numbers[:count]),
            (ring_seniority_key(elements, rings), _ring_sizes(count, core_edges)), core, heads,
            tuple(key for key, _rank in hetero), tuple(rank for _key, rank in hetero),
            composite, None if doubles is None else -doubles)
