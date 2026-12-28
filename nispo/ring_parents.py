"""Preferred names on polycyclic, spiro, assembled and uncommon ring parents.

The parent is chosen by P-44.1 and P-44.2.1 among all ring systems and ring
assemblies of the molecule. The module declines (returns '') when a chain may
be senior or two different parents tie, and leaves the established routes to
decide those molecules.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from functools import lru_cache
from itertools import islice, product
import re

from .configuration_census import cites_configuration, configured
from .functional_inventory import CharacteristicGroup
from .large_ring_bonds import with_phane_bonds
from .prefix_only_groups import azido_or_diazo_atom, hydrazine_unit_atoms, nitro_charge, prefix_only_atoms
from .ring_frames import CATIONIC_SUFFIX, Frame, Skeleton, branch_prefix, locant_key, ranked_name, suffix_site, ylidene_ammonium
from .shape_stereochemistry import has_shape
from .ring_units import HETERO, RING_IDE, RING_ION, RING_ONIUM, _monocycle, as_component, core_graph, nonstandard, ortho_fused, ring_unit, unnumbered_fused_unit, von_baeyer_unit
from .spiro_frames import _TIMES, _fixed, prime, spiro_frames

_MAX_ATOMS = 120
_MAX_PHANE_ATOMS = 400    # a linear phane grows with the number of its rings, which have small frames
# P-44.1.2: classes of senior atoms, nitrogen first.
_SENIOR = {z: i for i, z in enumerate((7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52, 17, 35, 53, 6))}
_MAX_READINGS = 64
_HYDRIDE_ATOMS = {15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81}


@dataclass(frozen=True, slots=True)
class System:
    core: object
    units: tuple
    cores: tuple
    kind: str              # 'spiro', 'fused', 'von-baeyer', 'monocycle'


def ring_components(mol):
    """Ring systems as (atoms, units), a unit being a 2-connected part."""
    adjacency = {}
    for bond in mol.GetBonds():
        if bond.IsInRing():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            adjacency.setdefault(a, []).append(b)
            adjacency.setdefault(b, []).append(a)
    order, low, stack, blocks = {}, {}, [], []
    for root in sorted(adjacency):
        if root in order:
            continue
        order[root] = low[root] = len(order)
        walk = [(root, None, iter(adjacency[root]))]
        while walk:
            node, parent, following = walk[-1]
            advanced = False
            for other in following:
                if other == parent:
                    continue
                if other in order:
                    if order[other] < order[node]:
                        stack.append((node, other))
                        low[node] = min(low[node], order[other])
                    continue
                stack.append((node, other))
                order[other] = low[other] = len(order)
                walk.append((other, node, iter(adjacency[other])))
                advanced = True
                break
            if advanced:
                continue
            walk.pop()
            if walk:
                above = walk[-1][0]
                low[above] = min(low[above], low[node])
                if low[node] >= order[above]:
                    block = set()
                    while True:
                        edge = stack.pop()
                        block |= set(edge)
                        if edge == (above, node):
                            break
                    blocks.append(frozenset(block))
    systems = []
    for block in blocks:
        joined = [row for row in systems if row[0] & block]
        systems = [row for row in systems if not row[0] & block]
        systems.append((frozenset().union(block, *(row[0] for row in joined)),
                        tuple(unit for row in joined for unit in row[1]) + (block,)))
    return tuple(sorted(systems, key=lambda row: min(row[0])))


def ring_system(mol, atoms, blocks, last_resort=False):
    core = core_graph(mol, atoms)
    if core is None:
        return None
    cores = tuple(core_graph(mol, block) for block in blocks)
    units = tuple(ring_unit(mol, part) or last_resort and von_baeyer_unit(part) or None
                  for part in cores)
    if len(units) == 1 and (units[0] is None or units[0].kind == 'von-baeyer') and mol.GetNumHeavyAtoms() == len(atoms):
        units = (unnumbered_fused_unit(mol, core) or units[0],)
    if len(units) > 1:
        units = tuple(unit and as_component(part, unit) for unit, part in zip(units, cores))
    if len(units) > 1 and all(len(part.edges) == len(part.atoms) for part in cores):
        units = tuple(unit or _anonymous(part) for unit, part in zip(units, cores))
    if any(unit is None for unit in units):
        return None
    return System(core, units, cores, 'spiro' if len(units) > 1 else units[0].kind)


def _anonymous(core):
    from .ring_units import Unit

    return Unit('', False, (), False, 'monocycle', 1)


def skeleton_of(mol, systems, links=(), joined=()):
    """Joint graph facts of the systems making one parent."""
    atoms, mancude, apart, degree, bonding, numbers, edges = set(), set(), set(), Counter(), {}, {}, []
    for system in systems:
        atoms |= set(system.core.atoms)
        bonding.update(system.core.bonding)
        numbers.update(system.core.numbers)
        for unit, core in zip(system.units, system.cores):
            if unit.mancude and (len(system.units) == 1 or any(part.rings > 1 for part in system.units)):
                mancude |= set(core.atoms) - set(unit.bridge) | set(unit.open)
                apart |= {edge for edge in core.edges if len(set(edge) & set(unit.open)) == 1}
            edges.extend(core.edges)
            for a, b in core.edges:
                degree[a] += 1
                degree[b] += 1
            for head in unit.spent + unit.filled:
                degree[head] += 1
    edges.extend(links)
    for a, b in joined:
        order = int(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble())
        degree[a] += order
        degree[b] += order
    return Skeleton(frozenset(atoms), frozenset(mancude), dict(degree), bonding, numbers, tuple(edges),
                    frozenset(links) | frozenset((b, a) for a, b in links),
                    frozenset(i for system in systems for unit in system.units for i in unit.bridge),
                    frozenset(i for system in systems for unit in system.units for i in unit.spent),
                    frozenset(i for system in systems for unit in system.units for i in unit.vague),
                    any(_ring_alkyne(mol, system.core) for system in systems), frozenset(apart))


def single_frames(system):
    unit, core = system.units[0], system.core
    replaced = tuple(i for i in core.atoms if core.numbers[i] != 6) if unit.replacements else ()
    marks = () if replaced else tuple(nonstandard(core))
    return tuple(Frame(unit.name, row, (), replaced, marks) for row in unit.numberings)


def system_frames(system):
    if len(system.units) == 1:
        return single_frames(system)
    return spiro_frames(system.core, system.units, system.cores)


# --- P-28 ring assemblies -----------------------------------------------------

def _assembly_words(name, count):
    """(name alone, name with an ending) after the junction locants."""
    word = _TIMES[count]
    if name == 'benzene':
        return word + 'phenyl'
    if count == 2 and (name.startswith('cyclo') or 'cyclo[' in name):
        return f'{word}({name})'
    return word + ('-' if name[0].isdigit() else '') + name


def assembly_frames(mol, systems, links):
    """Frames of an unbranched assembly; `links` joins consecutive systems."""
    count = len(systems)
    unit = systems[0].units[0]
    if unit.kind == 'bridged' and count > 2:
        return ()
    double = count == 2 and mol.GetBondBetweenAtoms(*links[0]).GetBondTypeAsDouble() == 2
    frames, best = [], None
    for order, joints in ((systems, links), (systems[::-1], tuple((b, a) for a, b in links[::-1]))):
        sets = []
        for k, system in enumerate(order):
            part = system.units[0]
            own = [joints[k - 1][1] for _ in range(k > 0)] + [joints[k][0] for _ in range(k < count - 1)]
            rows = part.skeletal or part.numberings
            def key(row):
                located = dict(row)
                return tuple(sorted(locant_key(located[i]) for i in own))
            lowest = min(map(key, rows))
            sets.append([row for row in rows if key(row) == lowest])
        size = 1
        for rows in sets:
            size *= len(rows)
        if size > 20000:
            return ()
        for combo in product(*sets):
            maps = [{i: (prime(loc, k) if count == 2 else f'{k + 1}^{loc}') for i, loc in row}
                    for k, row in enumerate(combo)]
            plain = [dict(row) for row in combo]
            cited = [(maps[k][a], maps[k + 1][b]) for k, (a, b) in enumerate(joints)]
            fixed = _fixed([plain[k + side][i] for k, pair in enumerate(joints) for side, i in enumerate(pair)])
            if best is None or fixed < best:
                best, frames = fixed, []
            if fixed != best:
                continue
            located = {}
            for row in maps:
                located.update(row)
            replaced = tuple(i for system in order if system.units[0].replacements
                             for i in system.core.atoms if system.core.numbers[i] != 6)
            marks = tuple(i for system in order if not system.units[0].replacements
                          for i in nonstandard(system.core))
            # P-28.2.1: parentheses keep the locants of a bridge apart from those of the junction.
            words = f'bi({unit.name})' if unit.kind == 'bridged' else _assembly_words(unit.name, count)
            if double:
                if words == 'biphenyl':
                    return ()
                closing = ')' if words.endswith(')') else ''
                words = words.removesuffix(')')
                words = (words.removesuffix('ane') if words.endswith('ane') and '(cyclo' in words
                         else words.removesuffix('e')) + 'ylidene' + closing
            name = ':'.join(','.join(pair) for pair in cited) + '-' + words
            frames.append(Frame(name, tuple(sorted(located.items())), fixed, replaced, marks,
                                bracket=f'[{name}]'))
    return tuple(frames)


def _marked(system):
    """Lambda locants of a unit; assembled units must agree in them."""
    marks = nonstandard(system.core)
    return min(tuple(sorted((loc, marks[i]) for i, loc in row if i in marks))
               for row in system.units[0].numberings)


def _assemblies(mol, systems):
    """Maximal unbranched chains of identical ring systems, longest first."""
    by_atom = {i: k for k, system in enumerate(systems) if system is not None for i in system.core.atoms}
    near = {}
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in by_atom and b in by_atom and by_atom[a] != by_atom[b] and not bond.IsInRing():
            one, two = systems[by_atom[a]], systems[by_atom[b]]
            if (len(one.units) == len(two.units) == 1 and one.units[0].name == two.units[0].name
                    and _marked(one) == _marked(two)
                    and one.units[0].mancude == two.units[0].mancude):
                near.setdefault(by_atom[a], []).append((by_atom[b], (a, b)))
                near.setdefault(by_atom[b], []).append((by_atom[a], (b, a)))
    paths = []
    def extend(path, links):
        grown = False
        for following, link in near.get(path[-1], ()):
            if following not in path:
                extend(path + (following,), links + (link,))
                grown = True
        if not grown and len(path) > 1 and path[0] < path[-1]:
            paths.append((path, links))
    if len(near) <= 14:
        for start in near:
            extend((start,), ())
    if not paths:
        return ()
    longest = max(len(path) for path, _ in paths)
    return tuple(row for row in paths if len(row[0]) == longest)


# --- Choice of the parent -------------------------------------------------------

@dataclass(frozen=True, slots=True)
class Candidate:
    atoms: frozenset
    skeleton: object
    frames: tuple
    seniority: tuple
    kind: str


def _seniority(skeleton, rings, kind, extra=()):
    from .parent_selection import ring_seniority_key

    if kind == 'linear-phane':
        return (-2,)               # P-52.2.5.3; rivals are ranked by P-44.2.2.2.6 in linear_phanes
    counts = Counter(skeleton.numbers.values())
    rank = {'spiro': 0, 'phane': 1, 'fused': 2, 'bridged': 3, 'von-baeyer': 4, 'assembly': 6, 'monocycle': 7}
    marks = [skeleton.bonding[i] for i, z in skeleton.numbers.items()
             if z != 6 and skeleton.bonding[i] != HETERO[z][1]]
    # P-44.4.1.3: more, then higher, nonstandard bonding numbers.
    return (*ring_seniority_key(tuple(sorted(counts.items())), rings), rank[kind], extra,
            -len(marks), tuple(sorted(-mark for mark in marks)))


def _reduced_polyphenyls(mol, systems):
    """P-31.2: terphenyls and longer chains with some cyclohexene or cyclohexadiene rings.

    One ring at least is benzene; a cyclohexane ring is no hydrogenated phenyl group.
    """
    benzene, reduced = None, set()
    for k, system in enumerate(systems):
        if system is None or len(system.core.atoms) != 6 or set(system.core.numbers.values()) != {6} or len(
                system.core.edges) != 6:
            continue
        if system.units[0].mancude:
            benzene = system.units[0]
        elif any(mol.GetBondBetweenAtoms(*edge).GetBondTypeAsDouble() == 2 for edge in system.core.edges):
            reduced.add(k)
    if benzene is None or not reduced or len(systems) < 3:
        return ()
    systems = tuple(replace(system, units=(_monocycle(system.core, True),)) if k in reduced else system
                    for k, system in enumerate(systems))
    rows = []
    for path, links in _assemblies(mol, systems):
        if (2 < len(path) <= 6 and set(path) & reduced and not set(path) <= reduced
                and systems[path[0]].units[0].name == 'benzene'
                and all(mol.GetBondBetweenAtoms(*link).GetBondTypeAsDouble() == 1 for link in links)):
            rows.append((tuple(systems[k] for k in path), links))
    return rows


def _alike(mol, parts, link):
    """Two cycloalkane rings of an assembly: equal states, or one saturated ring.

    Rings with different multiple bonds are ranked by P-44.4.1 instead.
    """
    from rdkit import Chem

    texts = []
    for part, end in zip(parts, link):
        if not any(mol.GetBondBetweenAtoms(*edge).GetBondTypeAsDouble() > 1 for edge in part.core.edges):
            return True
        texts.append(Chem.MolFragmentToSmiles(mol, part.core.atoms, rootedAtAtom=end, isomericSmiles=False))
    return texts[0] == texts[1]


def _systems(mol, components, last_resort=False):
    """Each ring system read as a phane, or else as a unit or spiro system."""
    from .phane_frames import cyclic_phanes

    phanes = tuple(cyclic_phanes(mol, atoms) for atoms, _ in components)
    return tuple(None if phane is not None else ring_system(mol, atoms, blocks, last_resort)
                 for phane, (atoms, blocks) in zip(phanes, components)), phanes


def candidates(mol, systems, phanes, components, *, hydride=False, groups=(), root=None, blocked=None):
    rows = []
    systems = tuple(systems)
    readings = [replace(system, units=units) if any(unit.alternatives for unit in system.units) else system
                for system in systems if system is not None
                for units in islice(product(*[(unit, *unit.alternatives) for unit in system.units]), _MAX_READINGS)]
    for system in readings:
        skeleton = skeleton_of(mol, (system,))
        rings = sum(unit.rings for unit in system.units)
        rows.append((skeleton, rings, system.kind, lambda system=system: system_frames(system),
                     system.units[0].seniority if len(system.units) == 1 else ()))
    from .phane_frames import linear_phanes, narrowed_frames, phane_frames

    def ranked(phane, frames):
        from rdkit import Chem

        return ranked_name(mol, Chem, phane.skeleton, frames, groups, free=root, blocked=blocked)

    for phane in phanes:
        if phane is not None:
            rows.append((phane.skeleton, phane.rings, 'phane', lambda phane=phane: phane_frames(phane), ()))
    counted = (lambda atoms: sum(suffix_site(mol, group, atoms) is not None for group in groups)) if groups else None
    for phane in linear_phanes(mol, [atoms for atoms, _ in components], counted, root):
        rows.append((phane.skeleton, phane.rings, 'linear-phane', lambda phane=phane: phane_frames(
            phane) or narrowed_frames(phane, lambda frames: ranked(phane, frames)), ()))
    for path, links in _assemblies(mol, systems):
        parts = tuple(systems[k] for k in path)
        if len(parts) > 6 or any(mol.GetBondBetweenAtoms(*link).GetBondTypeAsDouble() != 1 for link in links) and (
                any(unit.mancude for part in parts for unit in part.units) and len(parts) > 2):
            continue
        if len(parts) == 2 and not parts[0].units[0].mancude and not _alike(mol, parts, links[0]):
            continue
        skeleton = skeleton_of(mol, parts, links if len(parts) > 2 else (), links)
        rings = sum(unit.rings for part in parts for unit in part.units)
        rows.append((skeleton, rings, 'assembly',
                     lambda parts=parts, links=links: assembly_frames(mol, parts, links), ()))
    for parts, links in _reduced_polyphenyls(mol, systems) if hydride else ():
        rows.append((skeleton_of(mol, parts, links, links), len(parts), 'assembly',
                     lambda parts=parts, links=links: assembly_frames(mol, parts, links), ()))
    return [(_seniority(skeleton, rings, kind, extra), skeleton, kind, frames)
            for skeleton, rings, kind, frames, extra in rows]


_RING_CHARGES = (RING_ION, RING_ONIUM, RING_IDE)   # ring atoms whose charge the parent name states


def _phosphate_oxido_atom(atom):
    """The O(-) of a phosphate that an arm carries (P-72.6.2)."""
    return (atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == -1 and atom.GetDegree() == 1
            and atom.GetNeighbors()[0].GetAtomicNum() == 15 and not atom.GetNeighbors()[0].GetFormalCharge())


def _acyclic_onium(atom):
    """A cationic atom outside the rings with one bond more than its hydride, always in a prefix of a ring (P-73.6)."""
    return (atom.GetFormalCharge() == 1 and not atom.IsInRing() and atom.GetAtomicNum() in (7, 15, 16)
            and atom.GetTotalValence() == HETERO[atom.GetAtomicNum()][1] + 1
            and not any(n.GetFormalCharge() < 0 for n in atom.GetNeighbors()))


def _oxido_atom(atom):
    """The oxygen atom of an oxido group on carbon (P-72.6.2), an ordinary prefix of a ring."""
    return (atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == -1 and atom.GetDegree() == 1
            and atom.GetNeighbors()[0].GetAtomicNum() == 6)


PREFIX_ION = '_prefix_ion'                         # atoms whose charge a prefix of the ring states


def _supported(mol):
    for atom in mol.GetAtoms():
        if (atom.GetFormalCharge() and not any(map(atom.HasProp, _RING_CHARGES))
                and not atom.HasProp(PREFIX_ION) and not atom.HasProp(CATIONIC_SUFFIX)
                and not nitro_charge(atom) and not azido_or_diazo_atom(atom)
                or atom.GetNumRadicalElectrons() or atom.GetAtomicNum() in {0, 1}):
            return False
    return mol.GetNumAtoms() <= _MAX_PHANE_ATOMS


_SUFFIX_CHALCOGENS = {8, 16, 34, 52}


def _ring_heterones(mol, ring_atoms):
    """=O on ring heteroatoms with raised bonding numbers: 'one' suffixes (P-64)."""
    rows = []
    for i in sorted(ring_atoms):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() in {6, 7}:
            continue
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            if other.GetIdx() not in ring_atoms and other.GetAtomicNum() == 8 and bond.GetBondTypeAsDouble() == 2:
                rows.append(CharacteristicGroup('ketone', i, (i, other.GetIdx())))
    return tuple(rows)


def _ring_thioxo_atoms(mol, ring_atoms):
    """S, Se and Te in =X on ring carbon atoms."""
    rows = set()
    for i in ring_atoms:
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() == 6:
            rows |= {bond.GetOtherAtomIdx(i) for bond in atom.GetBonds()
                     if bond.GetOtherAtomIdx(i) not in ring_atoms and bond.GetBondTypeAsDouble() == 2
                     and bond.GetOtherAtom(atom).GetAtomicNum() in _SUFFIX_CHALCOGENS - {8}}
    return rows


def _plain_ring_hydride_atoms(mol, ring_atoms):
    """Ring phosphorus, silicon and the like that bear at most hydrocarbyl groups.

    They carry no characteristic group of their own.
    """
    found = set()
    for i in ring_atoms:
        atom = mol.GetAtomWithIdx(i)
        if (atom.GetAtomicNum() in _HYDRIDE_ATOMS and not atom.GetFormalCharge() and not atom.GetNumRadicalElectrons()
                and atom.GetTotalValence() == HETERO[atom.GetAtomicNum()][1]
                and all(n.GetIdx() in ring_atoms or n.GetAtomicNum() == 6 for n in atom.GetNeighbors())):
            found.add(i)
    return found


def without_ring_hydride_atoms(mol):
    """A copy with carbon in those places for the search for suffix groups, or None."""
    rare = [a for a in mol.GetAtoms() if a.GetAtomicNum() in _HYDRIDE_ATOMS]
    if not rare or not all(a.IsInRing() for a in rare):
        return None
    ring_atoms = {a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()}
    found = _plain_ring_hydride_atoms(mol, ring_atoms)
    return _as_carbon(mol, found) if len(found) == len(rare) else None


def _as_carbon(mol, places):
    """Atom indices are kept; None when the copy is no valid molecule."""
    from rdkit import Chem

    copy = Chem.RWMol(mol)
    if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in places):
        Chem.Kekulize(copy, clearAromaticFlags=True)
    for i in places:
        atom = copy.GetAtomWithIdx(i)
        atom.SetAtomicNum(6)
        atom.SetFormalCharge(0)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
        atom.SetIsAromatic(False)
    copy = copy.GetMol()
    try:
        Chem.SanitizeMol(copy)
    except ValueError:
        return None
    return copy


def _ring_hydride_ylidenes(mol):
    """P-68.2.2: the atoms =PH, =SiH2 ... on ring carbon atoms, prefixes beside every characteristic group."""
    return [atom.GetIdx() for atom in mol.GetAtoms()
            if atom.GetAtomicNum() in (14, 15, 32, 33, 50, 51) and not atom.IsInRing() and not atom.GetFormalCharge()
            and atom.GetDegree() == 1 and atom.GetTotalNumHs() and not atom.GetNumRadicalElectrons()
            and any(n.GetAtomicNum() == 6 and n.IsInRing() for n in atom.GetNeighbors())]


def _with_ring_ketones(mol, ring_atoms):
    """A copy in which cyclic esters and amides are plain ring ketones.

    P-65.6.3.5.1 and P-66.1.5.1: a ring C=O next to a ring heteroatom belongs
    to the pseudoketones. Atom indices are kept.
    """
    joined = set()
    for i in ring_atoms:
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() != 6 or not any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetIdx() not in ring_atoms
                and b.GetOtherAtom(atom).GetAtomicNum() in _SUFFIX_CHALCOGENS for b in atom.GetBonds()):
            continue
        joined |= {n.GetIdx() for n in atom.GetNeighbors()
                   if n.GetIdx() in ring_atoms and n.GetAtomicNum() in {7, 15, 33, 51, 8, 16, 34, 52}
                   and not n.GetFormalCharge() and n.GetTotalValence() in {2, 3}}
    joined |= _plain_ring_hydride_atoms(mol, ring_atoms)
    if not joined:
        return mol
    return _as_carbon(mol, joined) or mol


def _in_hydrazine(mol, center, ring_atoms):
    """Nitrogen of an acyclic hydrazine, a parent hydride without a suffix (P-68.3.1.2)."""
    return any(n.GetAtomicNum() == 7 and n.GetIdx() not in ring_atoms
               for n in mol.GetAtomWithIdx(center).GetNeighbors())


def _with_fluorinated_heterones(mol, doubled):
    """A copy with CF or CF2 for each ring atom X(=O) or X(=O)2, or None.

    P-64: these =O are 'one' suffixes, so the other groups are ranked against the ketones (P-41).
    """
    from rdkit import Chem

    copy = Chem.RWMol(mol)
    if any(mol.GetAtomWithIdx(group.center).GetIsAromatic() for group in doubled):
        Chem.Kekulize(copy, clearAromaticFlags=True)
    for group in doubled:
        center, oxygen = group.atoms
        copy.GetAtomWithIdx(center).SetAtomicNum(6)
        copy.GetAtomWithIdx(center).SetNoImplicit(False)
        copy.GetAtomWithIdx(center).SetNumExplicitHs(0)
        copy.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        copy.GetAtomWithIdx(oxygen).SetAtomicNum(9)
        copy.GetBondBetweenAtoms(center, oxygen).SetBondType(Chem.BondType.SINGLE)
        for linker in mol.GetAtomWithIdx(center).GetNeighbors():
            if linker.GetAtomicNum() == 8 and linker.GetDegree() == 2 and not linker.IsInRing() and all(
                    bond.GetBondTypeAsDouble() < 2 for n in linker.GetNeighbors() if n.GetIdx() != center
                    for bond in n.GetBonds()):
                copy.GetAtomWithIdx(linker.GetIdx()).SetAtomicNum(6)  # an alkoxy prefix, no ester of the copy
    copy = copy.GetMol()
    return None if Chem.SanitizeMol(copy, catchErrors=True) else copy


def _without_hydroxy_on_heterone(mol, doubled):
    """A copy with halogen for the OH on a ring sulfur or phosphorus atom that has the -one suffix, or None.

    P-41 and P-65.6.3.5: a hydroxy group is a prefix beside the pseudoketone S=O or P=O.
    """
    from rdkit import Chem

    sites = {group.center for group in doubled}
    found = [n.GetIdx() for i in sites if mol.GetAtomWithIdx(i).GetAtomicNum() in {15, 16, 34, 52}
             for n in mol.GetAtomWithIdx(i).GetNeighbors()
             if n.GetAtomicNum() == 8 and n.GetDegree() == 1 and n.GetTotalNumHs() == 1]
    if not found:
        return None
    copy = Chem.RWMol(mol)
    for i in found:
        copy.GetAtomWithIdx(i).SetAtomicNum(9)
        copy.GetAtomWithIdx(i).SetNoImplicit(True)
        copy.GetAtomWithIdx(i).SetNumExplicitHs(0)
    copy = copy.GetMol()
    return None if Chem.SanitizeMol(copy, catchErrors=True) else copy


def _cyanoimino(mol):
    return any(bond.GetBondTypeAsDouble() == 3 and {bond.GetBeginAtom().GetAtomicNum(), bond.GetEndAtom().GetAtomicNum()}
               == {6, 7} and any(n.GetAtomicNum() == 7 and n.GetDegree() == 2 and not n.IsInRing()
                                 for end in (bond.GetBeginAtom(), bond.GetEndAtom()) for n in end.GetNeighbors()
                                 if n.GetIdx() not in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
               for bond in mol.GetBonds())


def _groups_beside_acylimino(mol, ring_atoms):
    """The carboxylic acids or esters beside C=N-P or C=N-S on a ring, or None.

    P-41: they are senior to the amides of phosphorus and sulfur, whose group on nitrogen is then
    a prefix such as (diethoxyphosphoryl)imino.
    """
    from rdkit import Chem

    from .extended_inventory import selection_inventory

    cuts = [(n.GetIdx(), far.GetIdx()) for i in ring_atoms for n in mol.GetAtomWithIdx(i).GetNeighbors()
            if n.GetAtomicNum() == 7 and not n.IsInRing() and n.GetDegree() == 2
            and mol.GetBondBetweenAtoms(i, n.GetIdx()).GetBondTypeAsDouble() == 2
            for far in n.GetNeighbors() if far.GetAtomicNum() in {15, 16} and not far.IsInRing()]
    if not cuts:
        return None
    copy = Chem.RWMol(mol)
    for near, far in cuts:
        copy.RemoveBond(near, far)
        copy.GetAtomWithIdx(near).SetNoImplicit(False)
    main = {i for part in Chem.GetMolFrags(copy) if {near for near, _far in cuts} & {*part} for i in part}
    aside = {atom.GetIdx() for atom in mol.GetAtoms()} - main
    if not aside or any(b.GetBondTypeAsDouble() > 1 and not b.GetIsAromatic() for i in aside
                        if mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for b in mol.GetAtomWithIdx(i).GetBonds()):
        return None                 # a second carbon acid may stand on phosphorus or sulfur
    for i in aside:                 # methane in place of each atom of the prefix, so that the indices stay
        for other in [n.GetIdx() for n in copy.GetAtomWithIdx(i).GetNeighbors()]:
            copy.RemoveBond(i, other)
        copy.ReplaceAtom(i, Chem.Atom(6))
    if Chem.SanitizeMol(copy, catchErrors=True):
        return None
    inventory = selection_inventory(copy.GetMol())
    if not inventory.supported or not inventory.principal or any(
            group.kind not in {'acid', 'ester'} or mol.GetAtomWithIdx(group.center).GetAtomicNum() != 6
            for group in inventory.principal):
        return None
    return inventory.principal


def ring_formyl_groups(mol):
    """P-66.6.1.1.3: -CHO on a ring nitrogen atom is an aldehyde with the suffix 'carbaldehyde'."""
    found = []
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 1 or atom.GetDegree() != 2 or atom.IsInRing()
                or atom.GetFormalCharge()):
            continue
        oxygen = next((n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8), None)
        host = next((n for n in atom.GetNeighbors() if n.GetAtomicNum() == 7), None)
        if (oxygen is not None and host is not None and host.IsInRing() and not host.GetFormalCharge()
                and mol.GetBondBetweenAtoms(atom.GetIdx(), oxygen.GetIdx()).GetBondTypeAsDouble() == 2):
            found.append(CharacteristicGroup('aldehyde', atom.GetIdx(), (atom.GetIdx(), oxygen.GetIdx()),
                                             owner=host.GetIdx()))
    return tuple(found)


def _imidic_carbon(atom):
    """The carbon atom of an acyclic carboximidic acid, C-C(=N)-OH."""
    if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3:
        return False
    bonds = {(b.GetOtherAtom(atom).GetAtomicNum(), b.GetBondTypeAsDouble(), b.GetOtherAtom(atom).GetDegree() > 1)
             for b in atom.GetBonds()}
    return (8, 1, False) in bonds and any(number == 6 for number, _, _ in bonds) and any(
        number == 7 and order == 2 for number, order, _ in bonds)


def principal_groups(mol, ring_atoms):
    """Principal characteristic groups, or None when they are not settled."""
    groups, formyl = _principal_groups(mol, ring_atoms), ring_formyl_groups(mol)
    if groups and any(map(_imidic_carbon, mol.GetAtoms())) and not any(
            g.kind == 'acid' and mol.GetAtomWithIdx(g.center).GetAtomicNum() == 6 for g in groups):
        return None                 # P-65.1.3.1: a carboximidic acid, which no inventory counts here
    if groups is None or not formyl:
        return groups
    # P-41: aldehydes are class 15, before the ketones, pseudoketones and all lower classes.
    rank = formyl[0].seniority
    if groups and groups[0].seniority < rank:
        return groups
    centres = {g.center for g in formyl}
    return tuple(g for g in groups if g.kind == 'aldehyde' and g.center not in centres) + formyl


def _principal_groups(mol, ring_atoms):
    """The principal groups without regard to a formyl group on a ring nitrogen atom."""
    from .extended_inventory import selection_inventory

    inventory = selection_inventory(_with_ring_ketones(mol, ring_atoms))
    doubled = _ring_heterones(mol, ring_atoms)
    if inventory.supported:
        rank = CharacteristicGroup('ketone', -1, ()).seniority
        if doubled and (not inventory.principal or inventory.principal[0].seniority >= rank):
            return tuple(g for g in inventory.principal if g.kind == 'ketone') + doubled
        if inventory.principal and all(group.kind == 'amine' and _in_hydrazine(mol, group.center, ring_atoms)
                                       for group in inventory.principal):
            return ()
        if any(group.kind == 'imine' for group in inventory.principal) and _cyanoimino(mol):
            return None             # P-66.1.6.2: an ylidenecyanamide
        if len(inventory.groups) == len(inventory.principal) and all(
                g.kind == 'sulfonamide' and g.ligand in ring_atoms for g in inventory.principal):
            return ()               # P-65.3.2.2.2: 1-(benzenesulfonyl)piperidine has no amide suffix
        return inventory.principal
    azido = [atom.GetIdx() for atom in mol.GetAtoms() if azido_or_diazo_atom(atom)]
    if azido and (plain := _as_carbon(mol, azido)) is not None:
        return principal_groups(plain, ring_atoms)      # P-61.7: always a prefix
    ylidenes = _ring_hydride_ylidenes(mol)
    if ylidenes and (plain := _as_carbon(mol, ylidenes)) is not None:
        return principal_groups(plain, ring_atoms) or None      # P-41: the hydride itself is senior to a ring alone
    if doubled and (plain := _with_fluorinated_heterones(mol, doubled)) is not None:
        inventory = selection_inventory(_with_ring_ketones(plain, ring_atoms))
        rank = CharacteristicGroup('ketone', -1, ()).seniority
        if inventory.supported:
            if inventory.principal and inventory.principal[0].seniority < rank:
                return inventory.principal
            return tuple(g for g in inventory.principal if g.kind == 'ketone') + doubled
    if doubled and (plain := _without_hydroxy_on_heterone(mol, doubled)) is not None:
        return principal_groups(plain, ring_atoms)
    if (plain := without_sulfonyl_between_rings(mol)) is not None:
        return principal_groups(plain, ring_atoms)
    if (rows := _groups_beside_acylimino(mol, ring_atoms)) is not None:
        return rows
    thioxo = _ring_thioxo_atoms(mol, ring_atoms)
    if thioxo and not doubled and (plain := _as_carbon(mol, thioxo)) is not None:
        # P-41: =S on the ring is a prefix beside any suffix class down to the ketones.
        inventory = selection_inventory(_with_ring_ketones(plain, ring_atoms))
        rank = CharacteristicGroup('ketone', -1, ()).seniority
        if inventory.supported and inventory.principal and inventory.principal[0].seniority <= rank:
            return inventory.principal
        if inventory.supported and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 16 for i in thioxo):
            # P-64.6.1 and P-66.1.5.1: with nothing senior beside it, =S is the suffix 'thione'.
            return tuple(CharacteristicGroup('thione', next(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()),
                                             (next(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()), i))
                         for i in sorted(thioxo))
    outer = {i for group in doubled for i in group.atoms}
    outer |= _sulfonyl_link_atoms(mol, ring_atoms) | _azine_atoms(mol, ring_atoms)
    outer |= hydrazine_unit_atoms(mol) | prefix_only_atoms(mol)
    # Without an inventory only groups that never become suffixes are safe.
    for atom in mol.GetAtoms():
        i, number = atom.GetIdx(), atom.GetAtomicNum()
        if i in ring_atoms or i in outer or number in {1, 6, 9, 17, 35, 53}:
            continue
        if number == 7 and azido_or_diazo_atom(atom) or number in {7, 8} and nitro_charge(atom):
            continue
        if number in _HYDRIDE_ATOMS and all(b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds()):
            continue
        if number in {8, 16, 34, 52} and atom.GetDegree() == 2 and atom.GetTotalValence() == 2 and all(
                n.GetAtomicNum() == 6 or n.GetAtomicNum() == 7 and n.GetIdx() in ring_atoms  # sulfanyl on ring N
                for n in atom.GetNeighbors()):
            if not any(b.GetBondTypeAsDouble() != 1 for n in atom.GetNeighbors() if n.GetIdx() not in ring_atoms
                       for b in n.GetBonds()):
                continue
        return None
    return doubled


def _azine_atoms(mol, ring_atoms):
    """N of C=N-N=C on a ring that holds nitrogen: a prefix beside that ring (P-44.1.2.2, P-68.3.1.2.3)."""
    found = set()
    for bond in mol.GetBonds():
        ends = (bond.GetBeginAtom(), bond.GetEndAtom())
        if any(a.GetAtomicNum() != 7 or a.GetIdx() in ring_atoms or a.GetFormalCharge() or a.GetDegree() != 2
               for a in ends) or bond.GetBondTypeAsDouble() != 1:
            continue
        far = [next(b for b in a.GetBonds() if b.GetIdx() != bond.GetIdx()) for a in ends]
        carbons = [b.GetOtherAtom(a) for a, b in zip(ends, far)]
        if all(b.GetBondTypeAsDouble() == 2 for b in far) and all(c.GetAtomicNum() == 6 for c in carbons) and any(
                c.GetIdx() in ring_atoms and any(n.GetAtomicNum() == 7 and n.GetIdx() in ring_atoms
                                                 for n in c.GetNeighbors()) for c in carbons):
            found |= {a.GetIdx() for a in ends}
    return found


def _sulfonyl_link_atoms(mol, ring_atoms):
    """S and O of acyclic sulfoxides and sulfones, which are always prefixes (P-63.6)."""
    found = set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in {16, 34, 52} or atom.GetIdx() in ring_atoms or atom.GetFormalCharge():
            continue
        # A ring nitrogen atom has no suffix for the group: 1H-indole-1-sulfonyl is a prefix too.
        carbon = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 6
                  or n.GetAtomicNum() == 7 and n.GetIdx() in ring_atoms and not n.GetFormalCharge()]
        oxo = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1
               and mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 2]
        if len(carbon) == 2 and oxo and len(oxo) + 2 == atom.GetDegree():
            found |= {atom.GetIdx(), *(n.GetIdx() for n in oxo)}
    return found


def without_sulfonyl_between_rings(mol):
    """A copy with CF2 for the SO2 or SO between two ring nitrogen atoms, which is only a prefix, or None."""
    from rdkit import Chem

    if not any(a.GetAtomicNum() == 16 and a.GetDegree() > 2 for a in mol.GetAtoms()):
        return None
    ring_atoms = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.IsInRing())
    links = [i for i in _sulfonyl_link_atoms(mol, ring_atoms) if mol.GetAtomWithIdx(i).GetAtomicNum() != 8
             and all(n.GetAtomicNum() != 6 for n in mol.GetAtomWithIdx(i).GetNeighbors())]
    if not links:
        return None
    copy = Chem.RWMol(mol)
    for i in links:
        for atom in mol.GetAtomWithIdx(i).GetNeighbors():
            if atom.GetAtomicNum() == 8:
                copy.GetBondBetweenAtoms(i, atom.GetIdx()).SetBondType(Chem.BondType.SINGLE)
                copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(9)
        copy.GetAtomWithIdx(i).SetAtomicNum(6)
        copy.GetAtomWithIdx(i).SetNoImplicit(False)
    copy = copy.GetMol()
    return None if Chem.SanitizeMol(copy, catchErrors=True) else copy


def _groups_beside_ring_ions(mol, ring_atoms):
    """() when nothing outside the ring could be a suffix, else None.

    P-41 and P-74.1: a zwitterion with both charges in the ring is senior to acids, esters and
    the other classes, which are prefixes at the end of its arms.
    """
    inner = {atom.GetFormalCharge() for atom in mol.GetAtoms() if atom.HasProp(RING_ION)} >= {1, -1}
    for atom in mol.GetAtoms():
        if atom.GetIdx() in ring_atoms or atom.GetAtomicNum() in {1, 6, 9, 17, 35, 53}:
            continue
        around = [n.GetAtomicNum() for n in atom.GetNeighbors()]
        if inner and atom.GetAtomicNum() in {7, 8, 16} and not atom.GetFormalCharge() and (
                all(n.GetIdx() not in ring_atoms and n.GetAtomicNum() == 6 for n in atom.GetNeighbors())):
            continue
        if atom.GetAtomicNum() not in {8, 16} or atom.GetFormalCharge() or any(
                b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds()) or len(around) < 2 and around != [5]:
            return None
    return ()


def marked_ring_ions(mol):
    """A copy whose ring cations and anions without hydrogen loss are marked, or None.

    P-73.2.2.1.2 (ylium on a hydride of higher bonding number) covers cationic
    ring atoms held by ring bonds alone; P-72.3 (uide) covers borates.
    """
    from rdkit import Chem

    sites, info = [], mol.GetRingInfo()
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if not charge or nitro_charge(atom):
            continue
        number = atom.GetAtomicNum()
        inside = all(info.NumBondRings(bond.GetIdx()) for bond in atom.GetBonds())
        # Chalcogens in a pyran or xanthene ring keep the names of P-73.3.2.
        cation = charge == 1 and number in HETERO and inside and not (
            number in _SUFFIX_CHALCOGENS and atom.GetDegree() == 2)
        if (not info.NumAtomRings(atom.GetIdx()) or atom.GetTotalNumHs() or atom.GetNumRadicalElectrons()
                or not cation and not (charge == -1 and number == 5 and atom.GetTotalValence() == 4)):
            return None
        sites.append(atom.GetIdx())
    if not sites or all(mol.GetAtomWithIdx(i).GetFormalCharge() < 0 for i in sites):
        return None
    copy = Chem.Mol(mol)
    for i in sites:
        copy.GetAtomWithIdx(i).SetBoolProp(RING_ION, True)
    return copy


def _chain_is_senior(mol, ring_atoms, skeleton, groups, kind=''):
    best = min(_SENIOR[z] for z in skeleton.numbers.values())
    grouped = {i for group in groups for i in (*group.atoms, group.center)}
    hetero = set()
    for atom in mol.GetAtoms():
        i, number = atom.GetIdx(), atom.GetAtomicNum()
        if (i in ring_atoms or i in skeleton.atoms or i in grouped or number in {1, 6, 9, 17, 35, 53}
                or number == 7 and azido_or_diazo_atom(atom) or number in {7, 8} and nitro_charge(atom)):
            continue
        hetero.add(i)
        if number in _HYDRIDE_ATOMS and _SENIOR[number] < best and not groups:
            return True
        if number == 7 and best > 0 and not groups and any(
                n.GetAtomicNum() == 7 for n in atom.GetNeighbors()):
            return True
    # The heteroatoms that link the rings of a phane make no replacement chain (P-52.2.5.3).
    if len(hetero) < 4 or not best or groups or kind == 'linear-phane':
        return False
    # P-44.1.2: a chain with four heteroatoms is senior to a ring only by a senior atom.
    left = {atom.GetIdx() for atom in mol.GetAtoms()} - set(ring_atoms)
    while left:
        run, stack = set(), [min(left)]
        while stack:
            i = stack.pop()
            if i not in run:
                run.add(i)
                stack += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in left]
        left -= run
        if len(run & hetero) > 3 and min(_SENIOR.get(mol.GetAtomWithIdx(i).GetAtomicNum(), best) for i in run & hetero) < best:
            return True
    return False


def _ring_alkyne(mol, core):
    """A heteromonocycle of ten or fewer members with a triple bond (P-31.2: didehydro)."""
    return (len(core.edges) == len(core.atoms) <= 10 and set(core.numbers.values()) != {6}
            and any(mol.GetBondBetweenAtoms(*edge).GetBondTypeAsDouble() == 3 for edge in core.edges))


def in_scope(skeleton, kind, count=0):
    """Parents that this module writes in preference to the older routes."""
    if kind in {'spiro', 'phane', 'linear-phane', 'von-baeyer', 'fused', 'bridged'}:
        return True
    rare = any(z in _HYDRIDE_ATOMS or z != 6 and skeleton.bonding[i] != HETERO[z][1]
               for i, z in skeleton.numbers.items())
    if kind == 'monocycle':
        return (rare or skeleton.alkyne) and len(skeleton.atoms) <= 10
    return kind == 'assembly' or rare


def _saturated_carbocycles(mol, atoms):
    """Monocycles of CH2, CH and C only: a chain of them without a principal group keeps its substitutive name.

    The text of P-52.2.5.1 (2) would make a phane of it, but the preferred name in the example of P-14.6 does not.
    """
    return all(atom.GetAtomicNum() == 6 and not atom.GetFormalCharge() and [
        bond.GetBondTypeAsDouble() for bond in atom.GetBonds() if bond.IsInRing()] == [1, 1]
               for atom in map(mol.GetAtomWithIdx, atoms))


def _worth(mol, components):
    """Cheap test for a molecule with a parent of this module's kinds."""
    if any(len(blocks) > 1 for _, blocks in components) or len(components) > 3:
        return True
    owner = {i: k for k, (atoms, _) in enumerate(components) for i in atoms}
    # Large heteromonocycles are cycloalkanes with 'a' prefixes, whatever these are (P-28.3).
    shapes = [len(atoms) if len(atoms) > 10
              else Counter(mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms) for atoms, _ in components]
    for bond in mol.GetBonds():
        a, b = owner.get(bond.GetBeginAtomIdx()), owner.get(bond.GetEndAtomIdx())
        if a is not None and b is not None and a != b and shapes[a] == shapes[b]:
            return True
    for atoms, _ in components:
        core = core_graph(mol, atoms)
        if core is None:
            continue
        if len(core.edges) == len(core.atoms):
            if (len(core.atoms) <= 10 and any(z in _HYDRIDE_ATOMS for z in core.numbers.values()) or nonstandard(core)
                    or _ring_alkyne(mol, core)):
                return True
        elif not ortho_fused(core) or not any(mol.GetAtomWithIdx(i).GetIsotope() for i in core.atoms):
            return True
    return False


def _chain_group_count(mol, groups):
    """The number of principal groups that one chain could bear; every ring parent is compared itself (P-44.1.1)."""
    rings = frozenset(atom.GetIdx() for atom in mol.GetAtoms() if atom.IsInRing())
    centers = set()
    for g in groups:
        center = mol.GetAtomWithIdx(g.center)
        # A nitrogen atom between a ring and a chain may be a suffix of either.
        linking = center.GetAtomicNum() != 6 and any(
            n.GetAtomicNum() == 6 and not n.IsInRing() for n in center.GetNeighbors())
        if not center.IsInRing() and (linking or suffix_site(mol, g, rings) is None):
            centers.add(g.center)
    if len(centers) < 2:
        return len(centers)
    left, most = {atom.GetIdx() for atom in mol.GetAtoms() if not atom.IsInRing()}, 0
    while centers & left:
        run, stack = set(), [min(centers & left)]
        while stack:
            i = stack.pop()
            if i not in run:
                run.add(i)
                stack += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in left]
        left -= run
        most = max(most, len(run & centers))
    return most


def _amides_apart(mol, groups):
    """P-66.1.1.3: amide groups joined only through their nitrogen atoms, each on a chain or ring of its own."""
    centers = {g.center for g in groups}
    return all(g.kind == 'amide' and g.owner is not None and g.owner >= 0 for g in groups) and not any(
        centers & _carbon_part(mol, i) != {i} for i in centers)


def _carbon_part(mol, start):
    """The acyclic carbon atoms joined to ``start`` without a heteroatom between them."""
    part, stack = set(), [start]
    while stack:
        i = stack.pop()
        if i not in part:
            part.add(i)
            stack += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                      if n.GetAtomicNum() == 6 and not n.IsInRing()]
    return part


def _most_on_a_chain(mol, groups):
    """The most principal groups on one acyclic part of the structure, no less than on any chain."""
    part = {}
    for atom in mol.GetAtoms():
        if atom.IsInRing() or atom.GetIdx() in part:
            continue
        stack = [atom.GetIdx()]
        while stack:
            i = stack.pop()
            if i not in part:
                part[i] = atom.GetIdx()
                stack.extend(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if not n.IsInRing())
    held = Counter()
    for group in groups:
        outside = {*group.atoms, group.center} & part.keys()
        held.update({part[i] for i in outside})
    return max(held.values(), default=0)


def _peptide_end(mol, group):
    """P-103: the acid or amide group of an amino acid whose nitrogen atom carries another amino acid."""
    if group.kind not in {'acid', 'amide'} or group.owner is None or group.owner < 0:
        return False

    def nitrogens(atom):
        return [b.GetOtherAtom(atom) for b in atom.GetBonds() if b.GetOtherAtom(atom).GetAtomicNum() == 7
                and all(own.GetBondTypeAsDouble() == 1 for own in b.GetOtherAtom(atom).GetBonds())]

    for nitrogen in nitrogens(mol.GetAtomWithIdx(group.owner)):
        for acyl in nitrogen.GetNeighbors():
            if (acyl.GetIdx() != group.owner and acyl.GetAtomicNum() == 6 and not acyl.IsInRing()
                    and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(acyl).GetAtomicNum() == 8
                            for b in acyl.GetBonds())
                    and any(n.GetAtomicNum() == 6 and nitrogens(n) for n in acyl.GetNeighbors())):
                return True
    return False


def _apart(winners):
    """Whether two equal parents have no atom in common, as the units of a multiplicative name (P-51.3.1)."""
    return any(not row[1].atoms & other[1].atoms for row in winners for other in winners)


def ring_parent_name(mol, Chem, accept=in_scope, *, last_resort=False, onium_groups=None):
    """Name of the whole molecule on its senior ring parent, or ''.

    ``last_resort`` gives a system without a constructed fusion name its von
    Baeyer name (P-23), a general name that keeps the principal group.
    ``onium_groups`` are the suffixes beside marked cationic centres, before
    which every other group is a prefix (P-41).
    """
    if not _supported(mol) or len(Chem.GetMolFrags(mol)) != 1:
        return ''
    components = ring_components(mol)
    large = mol.GetNumAtoms() > _MAX_ATOMS
    if not components or large and len(components) < 4:
        return ''
    mol = with_phane_bonds(mol, components)
    if accept is in_scope and has_shape(mol):
        accept = None
    if accept is in_scope and not _worth(mol, components):
        return ''
    ring_atoms = frozenset().union(*(atoms for atoms, _ in components))
    systems, phanes = _systems(mol, components, last_resort)
    ionic = any(any(map(atom.HasProp, _RING_CHARGES)) for atom in mol.GetAtoms())
    groups = onium_groups if onium_groups is not None else (
        _groups_beside_ring_ions(mol, ring_atoms) if ionic else principal_groups(mol, ring_atoms))
    if groups is None:
        return ''
    rows = candidates(mol, systems, phanes, components, hydride=not groups and not ionic, groups=groups)
    counted = []
    for seniority, skeleton, kind, frames in rows:
        count = sum(suffix_site(mol, group, skeleton.atoms) is not None for group in groups)
        if ionic:  # P-73.1, P-41: the ions are the senior class.
            count += sum(any(map(mol.GetAtomWithIdx(i).HasProp, _RING_CHARGES))
                         for i in skeleton.atoms)
        counted.append(((-count, seniority), skeleton, kind, frames))
    if not counted:
        return ''
    first = min(row[0] for row in counted)
    winners = [row for row in counted if row[0] == first]
    count = -first[0]
    if large and winners[0][2] not in {'phane', 'linear-phane'}:
        return ''
    if winners[0][2] == 'linear-phane':
        if not groups and not ionic and _saturated_carbocycles(mol, winners[0][1].atoms & ring_atoms):
            return ''
        # P-44.1.1, P-44.1.2.2: a chain is senior only with more of the principal groups.
        if groups and (count < max(1, _most_on_a_chain(mol, groups)) or all(
                _peptide_end(mol, group) for group in groups)):
            return ''
    elif groups and (not count or len(groups) - count >= count and len(groups) != count
                  and ((_chain_group_count(mol, groups) > count or any(row[2] == 'phane' for row in winners))
                       and not _amides_apart(mol, groups) or _apart(winners))
                  and not ((has_shape(mol) or last_resort) and 2 * count == len(groups))):
        return ''
    if any(system is None and phane is None and not any(atoms <= row[1].atoms for row in winners)
           for system, phane, (atoms, _) in zip(systems, phanes, components)):
        return ''
    if accept is not None and not any(accept(row[1], row[2]) for row in counted):
        return ''
    if not _comparable(mol, winners):
        return ''
    if winners[0][2] == 'bridged' and _is_stereoparent(mol, Chem, winners[0][1].atoms):
        return ''
    names = {}
    written = [(skeleton, frames()) for _, skeleton, _, frames in winners]
    if any(not frames for _, frames in written):
        return ''
    lowest = min(frame.fixed for _, frames in written for frame in frames)
    for skeleton, frames in written:
        if _chain_is_senior(mol, ring_atoms, skeleton, groups, winners[0][2]):
            return ''
        if min(frame.fixed for frame in frames) != lowest:
            continue
        rank, name = ranked_name(mol, Chem, skeleton, frames, groups)
        if not name:
            return ''
        names.setdefault(rank, set()).add(name)
    return min(names[min(names)], key=lambda text: (len(text), text)) if names else ''


# An older spelling of added hydrogen with the ending of the parent kept: indole-2(1H)-one.
_UNSETTLED_HYDROGEN = re.compile(r'[a-z]e-[0-9]+\([0-9]+H\)-one$')
_RING_FORMO = re.compile(r'yl[)\]}]-?form(?:onitrile|ic acid)$')
_RING_STEM = re.compile(r's-triazol$|(?:aza|oxa|thia)cyclo(?:pent|hex|hept)(?:an|ane|-[0-9]+-ene)$')
_HYDROGENOUS = re.compile(r'(?:pyrrole|pyrazole|imidazole|triazole|tetrazole|indole|indazole|carbazole|purine|indene|'
                          r'fluorene|phenothiazine|phenoxazine|pyran|xanthene)'
                          r'(?:-[0-9]+-(?:carboxylic acid|carboxamide|carbonitrile|carbaldehyde|sulfonic acid|sulfonamide))?$')
_INDICATED = re.compile(r'[0-9][a-z]?H')
# P-44.1.2.2: a ring is senior to a chain, and an aromatic fused ring has its own name (P-25.2.1).
_RING_ON_METHANE = re.compile(r'(?:oxy|yl)[)\]}]methane$|bicyclo\[4\.[34]\.0\][a-z]+-[^ ]*(?:tetra|penta)ene$'
                              r'|-sulfonyl\)(?:furan|thiophene)$')
# P-67.1.4.1.1 and P-65.3.2.2.2: phosphoryl and sulfinyl prefixes, not chains with P or S as an 'a' atom.
_CENTRE_CHAIN_ON_IMINO = re.compile(r'(?:phospha|thia)[a-z]+-[0-9]+-yl[)\]}]imino.*(?:acid|ate)$')
_CHAIN_SUFFIX = re.compile(r'(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|cos)a?'
                           r'(?:n|-[0-9,]+-(?:di|tri|tetra|penta)?(?:en|yn))'
                           r'(?:-[0-9,]+-(?:di|tri)?yn)?-[0-9]+-(ol|amine|one)$|[)\]}]methan(ol|amine)$')
# Chain acids, amides, nitriles and aldehydes, and the endings of the same class on a ring.
_CHAIN_CARBON_SUFFIX = re.compile(r'(?:acet|an|en|yn)(ic acid|oic acid|amide|onitrile|enitrile|aldehyde|al)$')
_RING_CARBON_SUFFIX = {'ic acid': 'carboxylic acid', 'oic acid': 'carboxylic acid', 'amide': 'carboxamide',
                       'onitrile': 'carbonitrile', 'enitrile': 'carbonitrile',
                       'aldehyde': 'carbaldehyde', 'al': 'carbaldehyde'}
_ONE_AMINE = re.compile(r'amino.*(?:an|en|yn)(?:-[0-9]+-)?amine$|amino.*aniline$')
_MORE_AMINES = re.compile(r'(?:di|tri|tetra)amine$')
_GROUP_PREFIX = re.compile(r'ox[oy]|carb|amin|cyan|sulf')


_CHAIN_ACID = re.compile(r'(?:(?<!di)oic|acetic) acid$')
_CARBOXY = re.compile(r'carboxy')
_RING_ACID = re.compile(r'(?:carboxylic|benzoic) acid$')
_BENZENE_ACID = re.compile(r'phenyl(?!ene).*(?<!di)(?<!tri)benz(?:oic acid|amide|onitrile|aldehyde)$')
_ASSEMBLY_ACID = re.compile(r'phenyl\]-[0-9,\u2032\']+-(?:di)?carb(?:oxylic acid|oxamide|onitrile|aldehyde)$')


def _benzene_assembly(mol):
    """Whether two benzene rings are joined directly by a single bond."""
    rings = [atoms for atoms, _ in ring_components(mol) if len(atoms) == 6 and all(
        mol.GetAtomWithIdx(i).GetIsAromatic() and mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in atoms)]
    return any(not b.IsInRing() and any(b.GetBeginAtomIdx() in r for r in rings)
               and any(b.GetEndAtomIdx() in r for r in rings) for b in mol.GetBonds())


def _equal_groups_on_ring(mol):
    """Whether one ring system holds at least half of the principal groups."""
    from .extended_inventory import selection_inventory

    inventory = selection_inventory(mol)
    if not inventory.supported or len(inventory.principal) < 2:
        return False
    on_ring = [g for g in inventory.principal if mol.GetAtomWithIdx(g.center).IsInRing()
               or g.kind == 'amine' and any(n.IsInRing() for n in mol.GetAtomWithIdx(g.center).GetNeighbors())
               or g.owner >= 0 and mol.GetAtomWithIdx(g.owner).IsInRing()]
    return bool(on_ring) and 2 * len(on_ring) >= len(inventory.principal)


def _without_enclosed(name):
    """The name without its enclosed prefixes, whose hydrogen is their own."""
    for pattern in (r'\([^()]*\)', r'\[[^\[\]]*[a-z]yl[a-z]*\]', r'\{[^{}]*\}'):
        while (shorter := re.sub(pattern, '', name)) != name:
            name = shorter
    return name


def von_baeyer_suffix_name(mol, Chem, name):
    """The von Baeyer name with the principal group as suffix when ``name`` has none, or ''.

    P-41: the principal characteristic group is a suffix of the
    parent, whichever nomenclature names the ring system. A bridged fused system
    whose fusion name is not constructed was given as a hydride with prefixes only.
    """
    from .principal_class_gate import HYDRIDE, name_suffix_class

    # P-65.1.2.2.2 and P-66.5.1.1.3: a ring on the carbon atom makes it a carboxylic acid or carbonitrile.
    unsettled = _UNSETTLED_HYDROGEN.search(name) is not None or _RING_FORMO.search(name) is not None
    if _ONE_AMINE.search(name) and mol.GetRingInfo().NumRings() and mol.GetNumHeavyAtoms() <= 100:
        # P-44.1.1: the parent has the maximum number of principal groups.
        new = ring_parent_name(mol, Chem, None, last_resort=True)
        return new if _MORE_AMINES.search(new) else ''
    if ((chain := _CHAIN_SUFFIX.search(name)) is not None and _RING_WORD_START.search(name[:chain.start()]) is None
            and mol.GetRingInfo().NumRings() and mol.GetNumHeavyAtoms() <= 100
            and _equal_groups_on_ring(mol)):
        # P-44.1.2.2: with as many principal groups on a ring, the ring is senior to the chain.
        new, ending = ring_parent_name(mol, Chem, None, last_resort=True), chain[1] or chain[2]
        return new if new.endswith((ending, 'aniline' if ending == 'amine' else ending)) else ''
    if (_CHAIN_ACID.search(name) and _CARBOXY.search(name) and mol.GetRingInfo().NumRings()
            and mol.GetNumHeavyAtoms() <= 100 and _equal_groups_on_ring(mol)):
        # P-44.1.2.2: the ring acid is senior to a chain acid with as many acid groups.
        new = ring_parent_name(mol, Chem, None, last_resort=True)
        return new if _RING_ACID.search(new) else ''
    if _BENZENE_ACID.search(name) and _benzene_assembly(mol):
        # P-28.2.1 and P-44.2.1: two benzene rings joined by a single bond are one parent, biphenyl.
        new = ring_parent_name(mol, Chem, None, last_resort=True)
        return new if _ASSEMBLY_ACID.search(new) else ''
    if ((chain := _CHAIN_CARBON_SUFFIX.search(name)) is not None and ' ' not in name.removesuffix(' acid')
            and mol.GetNumHeavyAtoms() <= 100 and _equal_groups_on_ring(mol)):
        # P-44.1.2.2 for the groups that a ring takes as -carboxylic acid, -carboxamide, -carbonitrile or
        # -carbaldehyde.
        new = ring_parent_name(mol, Chem, None, last_resort=True)
        return new if new.endswith(_RING_CARBON_SUFFIX[chain[1]]) else ''
    # P-22.2.1 and P-22.2.2.1.1: a retained or Hantzsch-Widman name, not a stem or a small replacement name.
    # P-14.7.1: a mancude ring that needs indicated hydrogen cites it.
    broken = _RING_STEM.search(name) is not None or (
        _HYDROGENOUS.search(name) is not None and _INDICATED.search(_without_enclosed(name)) is None) or (
        _RING_ON_METHANE.search(name) is not None and mol.GetRingInfo().NumRings() > 0) or (
        _CENTRE_CHAIN_ON_IMINO.search(name) is not None)
    if not unsettled and not broken and (name_suffix_class(name) not in {None, (HYDRIDE, 0)}
                          or name.endswith((' acid', 'ate', 'ate)', 'ate]', 'ate}', 'ide', 'yl'))):
        return ''
    if not unsettled and not broken and not _GROUP_PREFIX.search(name):
        return ''                   # a retained natural product name covers its groups (P-101.2)
    if not mol.GetRingInfo().NumRings() or mol.GetNumHeavyAtoms() > 100:
        return ''
    new = ring_parent_name(mol, Chem, None, last_resort=True)
    if new:
        return new if broken or name_suffix_class(new) not in {None, (HYDRIDE, 0)} else ''
    return broken and _suffix_on_chain(mol, Chem) or _ester_on_polycycle(mol, Chem)


def _suffix_on_chain(mol, Chem):
    """P-41: a ring named by its stem stood where the principal group is on a chain, as in 1-(...)ethan-1-one."""
    from .component_mapping import mapped_general_branch
    from .mapped_principal_general import mapped_principal_decision, senior_sites

    if not senior_sites(mol):
        return ''
    method = mapped_principal_decision(mol, Chem, carbon_branch_resolver=mapped_general_branch)
    return method.name if method is not None else ''


_RING_BELOW_CHAIN_ACID = re.compile(r'yl[)\]}]formate$|oxycarbonyl.*(?<!carboxyl)(?<!benzo)ate$')


def fused_ester_name(mol, Chem, name):
    """An ester whose ring part has a fusion name in place of its von Baeyer name, or ''.

    P-52.2.4.1: the ring system has one name, as acid or organyl part of an ester as elsewhere.
    """
    if not name.endswith('ate') or mol.GetNumHeavyAtoms() > 100 or not mol.GetRingInfo().NumRings():
        return ''
    if _RING_BELOW_CHAIN_ACID.search(name):
        # P-65.1.2.2.2 and P-44.1.2.2: the acid group on a ring is the suffix, before a chain acid.
        new = _ester_on_polycycle(mol, Chem)
        if new.endswith('carboxylate'):
            return new
    if 'cyclo[' not in name:
        return ''
    new = _ester_on_polycycle(mol, Chem)
    return new if new.count('cyclo[') < name.count('cyclo[') else ''


def _senior_ester(mol, esters):
    """The ester whose acid is senior: on a ring, then with the longer chain (P-44.1), or None in a tie."""
    from .class_followups import _side

    rows = []
    for group in esters:
        if group.ligand is None or mol.GetBondBetweenAtoms(group.ligand, group.center).IsInRing():
            return None
        acid = _side(mol, group.center, group.ligand)
        on_ring = group.owner >= 0 and mol.GetAtomWithIdx(group.owner).IsInRing()
        root = next(n for n in mol.GetAtomWithIdx(group.ligand).GetNeighbors() if n.GetIdx() != group.center)
        if len(esters) > 1 and not on_ring and any(
                mol.GetAtomWithIdx(i).GetAtomicNum() != 6 or mol.GetAtomWithIdx(i).IsInRing()
                for i in acid - set(group.atoms)):
            return None
        chain = 0 if on_ring else -len(_carbon_path(mol, group.center, acid))
        rows.append(((not on_ring, chain, not root.IsInRing()), group))
    rows.sort(key=lambda row: row[0])
    return None if len(rows) > 1 and rows[0][0] == rows[1][0] else rows[0][1]


def _carbon_path(mol, start, atoms):
    """The longest carbon path from ``start`` in an acyclic branch."""
    def grow(path):
        best = path
        for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors():
            if n.GetAtomicNum() == 6 and n.GetIdx() in atoms and n.GetIdx() not in path:
                best = max(best, grow((*path, n.GetIdx())), key=len)
        return best
    return grow((start,))


def _ester_on_polycycle(mol, Chem):
    """P-65.6.3.3.1: the one ester whose acid or organyl part is such a ring system, or ''."""
    from .class_followups import _ester_words, _name, _side
    from .extended_inventory import selection_inventory
    from .modified_acid_names import arm_text

    inventory = selection_inventory(mol)
    if not inventory.supported or {group.kind for group in inventory.principal} != {'ester'}:
        return ''
    group = _senior_ester(mol, inventory.principal)
    if group is None:
        return ''
    link, carbon = group.ligand, group.center
    root = next(n.GetIdx() for n in mol.GetAtomWithIdx(link).GetNeighbors() if n.GetIdx() != carbon)
    organyl = ''
    if mol.GetAtomWithIdx(root).IsInRing():
        organyl, _atoms = ring_branch_prefix(mol, Chem, root, link, None, last_resort=True)
    gone = _side(mol, root, link)
    if carbon in gone:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(link).SetNoImplicit(False)
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    text = ring_parent_name(acid, Chem, None, last_resort=True)
    if not _ester_words(text, 'methyl'):
        text = _name(Chem.RWMol(acid), Chem)
    for part in dict.fromkeys((organyl, arm_text(mol, Chem, root, link), branch_prefix(mol, Chem, root, link)[0])):
        words = _ester_words(text, part) if part and ' ' not in part else ''
        if words and (not configured(mol) or cites_configuration(mol, Chem, words)):
            return words        # P-91.3
    return ''


@lru_cache(maxsize=1)
def _stereoparents(Chem):
    from .resource_templates import build_opsin_resource_templates

    return tuple(row['mol'] for row in build_opsin_resource_templates(Chem)
                 if row.get('source_file') == 'naturalProducts.xml' and row.get('stereochemical'))


def _is_stereoparent(mol, Chem, atoms):
    """A ring skeleton with the configuration of a semisystematic parent such as morphinan (P-101.2)."""
    if sum(mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for i in atoms) < 2:
        return False
    return any(row.GetNumAtoms() == len(atoms) and any(
        set(match) == set(atoms) for match in mol.GetSubstructMatches(row, useChirality=True, uniquify=False))
        for row in _stereoparents(Chem))


# P-22.2.2: rings of ten or fewer members are never carbocycles with 'a' prefixes.
_SMALL_REPLACED = re.compile(r"(?:aza|oxa|thia|selena|tellura|phospha|arsa|stiba|sila|germa|stanna|bora)"
                             r"cyclo(?:prop|but|pent|hex|hept|oct|non|dec)(?!a?(?:dec|cos|cont))")


def replaced_small_ring(name):
    """Whether a name writes a small heteromonocycle by skeletal replacement."""
    return 'cyclo' in name and _SMALL_REPLACED.search(name) is not None


# P-44.1.2.2: a ring is senior to a carbon chain, so a ring compound without a
# suffix is never named on an alkane. The other endings are not systematic.
_CHAIN_PARENT = re.compile(r"(?:(?:meth|eth|prop|but)(?:ane|ene|yne)|(?:pent|hex|hept|oct|non|dec)ane)$")
_RING_WORD_START = re.compile(r"(?:cyclo(?:(?!yl)[a-z])*|(?:cyclo|spiro)\[[^\]]*\])$")
_STRAY_RING_WORD = re.compile(r"(?:ethylenimine|cyclopropan)$")


def ring_passed_over(mol, name):
    """Whether a name of a ring compound ends in a carbon chain or a stray ring word, or in benzene beside a
    heterocycle, which is senior to it (P-44.2.1)."""
    if replaced_small_ring(name) or _STRAY_RING_WORD.search(name):
        return True
    if name.endswith('benzene') and any(atom.GetAtomicNum() != 6 and atom.IsInRing() for atom in mol.GetAtoms()):
        return True
    chain = _CHAIN_PARENT.search(name)
    return chain is not None and _RING_WORD_START.search(name[:chain.start()]) is None


def unmarked_bonding_number(mol, root):
    """Whether the ring system of `root` holds an atom that needs the lambda convention (P-14.1)."""
    if not any(a.GetAtomicNum() in HETERO and a.GetAtomicNum() != 7 and a.IsInRing() and not a.GetFormalCharge()
               and a.GetTotalValence() != HETERO[a.GetAtomicNum()][1] for a in mol.GetAtoms()):
        return False
    return any(root in atoms and (core := core_graph(mol, atoms)) is not None and nonstandard(core)
               for atoms, _ in ring_components(mol))


def ring_parent_decision(mol, Chem, accept=in_scope, *, last_resort=False):
    """The method record of `ring_parent_name`, or None."""
    if mol.NeedsUpdatePropertyCache() or not mol.GetRingInfo().NumRings():
        return None
    from .phane_ring_ions import linear_phane_cation

    ionic = marked_ring_ions(mol)
    name = linear_phane_cation(mol, Chem) or (
        ring_parent_name(ionic, Chem, None) if ionic is not None else ring_parent_name(
            mol, Chem, accept, last_resort=last_resort))
    if not name and last_resort and ionic is None:
        name = _ester_on_polycycle(mol, Chem)
    if not name:
        return None
    from .naming_methods import MethodDecision

    return MethodDecision(name, 'ring-parent', frozenset(),
                          frozenset(range(mol.GetNumAtoms())), 'P-31.1.4/P-44.2')


def _comparable(mol, winners):
    """Whether P-44.4 may choose between equally senior parents.

    Identical parents joined through other atoms call for multiplicative
    names (P-51.3), and unlike spiro systems for the order of P-44.2.2.2.1.
    """
    if len({row[1].atoms for row in winners}) == 1 or winners[0][2] == 'assembly':
        return True
    if winners[0][2] == 'spiro':
        return False
    if winners[0][2] == 'linear-phane':
        return not _apart(winners)
    parents = {row[1].atoms for row in winners}
    if len(parents) > 2:
        return False
    one, two = parents
    return any(n.GetIdx() in two for i in one for n in mol.GetAtomWithIdx(i).GetNeighbors())


def linear_phane_prefix(mol, Chem, root, blocked):
    """(prefix, atoms) of a ring substituent that qualifies as an unbranched phane (P-52.2.5.3)."""
    if mol.GetRingInfo().NumRings() < 4 or not mol.GetAtomWithIdx(root).IsInRing():
        return '', frozenset()
    if any(atom.GetFormalCharge() > 0 for atom in mol.GetAtoms()):
        from .phane_ring_ions import with_chain_marks
        mol = with_chain_marks(mol, Chem, root, blocked)
    return ring_branch_prefix(mol, Chem, root, blocked, lambda skeleton, kind: kind == 'linear-phane')


def ring_branch_prefix(mol, Chem, root, blocked, accept=in_scope, *, last_resort=False):
    """(prefix, atoms) of a substituent whose attachment atom lies in a ring parent."""
    from .branch_rules import collect_subtree

    atoms = frozenset(collect_subtree(mol, root, blocked))
    if blocked in atoms or any(atom.GetFormalCharge() and not nitro_charge(atom) and not _oxido_atom(atom)
                               and not any(map(atom.HasProp, _RING_CHARGES))
                               and not (last_resort and (_phosphate_oxido_atom(atom) or _acyclic_onium(atom)))
                               and not ylidene_ammonium(atom)
                               and not azido_or_diazo_atom(atom)
                               for atom in map(mol.GetAtomWithIdx, atoms)):
        return '', frozenset()
    components = tuple(row for row in ring_components(mol) if row[0] <= atoms)
    if accept is not None and not _worth(mol, components):
        return '', frozenset()
    systems, phanes = _systems(mol, components, last_resort)
    rows = [row for row in candidates(mol, systems, phanes, components, root=root, blocked=blocked) if root in row[1].atoms]
    if not rows:
        return '', frozenset()
    # P-52.2.5.3: a linear phane before the rings and assemblies that it is made of.
    linear = [row for row in rows if row[2] == 'linear-phane']
    first = max(len(row[1].atoms) for row in rows)
    rows = linear or [row for row in rows if len(row[1].atoms) == first]
    if accept is not None and not accept(rows[0][1], rows[0][2]):
        return '', frozenset()
    ranked = [ranked_name(mol, Chem, row[1], row[3](), free=root, blocked=blocked) for row in rows]
    first = min((rank for rank, name in ranked if name), default=())
    names = {name for rank, name in ranked if name and (rank == first or rows[0][2] not in {'bridged', 'linear-phane'})}
    if len(names) != 1:
        return '', frozenset()
    return names.pop(), atoms
