"""Equal parents multiplied when further groups of their class stay as prefixes (P-45.1.1, P-51.3.1).

P-45.1.1 multiplies the identical senior parent structures of a compound, as many as one linker holds
(P-45.1.2, P-51.3.2.1). Other groups of the same class are substituents of that linker, as in
2,2'-({2-[(carboxymethyl)amino]ethyl}azanediyl)diacetic acid (P-16.5.3). The linker may be
unsymmetrical when the units are on one multivalent group (P-15.3.3.1).
"""
from __future__ import annotations

import re
from itertools import combinations, groupby
from types import SimpleNamespace

from .multiplicative_configuration import Labels, split_front
from .multiplicative_units import (_KINDS, _NITROGEN_KINDS, _ONE_PLACE, _assembled, _joints, _nitrogen_joints, _ring_systems,
                                   _short_chain_joints, _signature, _unit_name)

# The class of the suffix, and the prefix that states the same group elsewhere in the name.
_REPEATED = re.compile(r'amid[oe]|carboxy|hydroxy|amino|cyano|carbamoyl|sulfam|sulfanyl|oxo|formyl|sulfo')
_MAX_CORES, _MAX_CHOICES = 12, 16     # choices for each number of units


def equal_units_name(mol, Chem, name):
    """The multiplicative name of more than one of the parents of ``name``, or ''."""
    if (not name or not _REPEATED.search(name) or ' ' in name.removesuffix(' acid') or mol.GetStereoGroups()
            or not 12 <= mol.GetNumHeavyAtoms() <= 150):
        return ''
    stem = _parent(name)
    if not stem or name == stem:
        return ''
    from .extended_inventory import selection_inventory
    from .multiplicative_units import _unmodelled
    from .shape_stereochemistry import has_shape

    if len(Chem.GetMolFrags(mol)) != 1 or _unmodelled(mol) or has_shape(mol):
        return ''
    labels = None
    if any(int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        labels = Labels.of(mol, Chem)
        if labels is None:
            return ''
        mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol)
    inventory = selection_inventory(mol)
    groups = inventory.principal
    if not inventory.supported or len(groups) < 2 or any(g.kind not in _KINDS for g in groups):
        return ''
    systems = _ring_systems(mol)
    found, failed = [], {}
    for _count, rows in groupby(_viable(mol, Chem, groups, systems, stem), key=lambda row: len(row[1])):
        # P-45.2.1: of equally many units those with more substituents.
        for chosen, joints, _prefixes in sorted(rows, key=lambda row: -row[2]):
            held = [next((s for s in systems if c in s), None) for _root, c in joints]
            centre = held[0] if len(set(held)) == 1 else None
            if centre and failed.get(centre, 0) > 1:
                continue            # a ring that takes no free valences here takes no smaller set of them
            text = _written(mol, Chem, groups, chosen, joints, systems, labels)
            if centre and not text:
                failed[centre] = failed.get(centre, 0) + 1
            if text:
                found.append((chosen, joints, text))
                if len(systems) < 4 or 'phan' not in text:
                    break
        if found:
            break
    if not found:
        return ''
    from .prefix_presentation import normalize_enclosing_marks

    return normalize_enclosing_marks(_on_the_senior_phane(mol, systems, found))


def _viable(mol, Chem, groups, systems, stem):
    """(groups, joints, prefixes of a unit) where the units have the parent of the substitutive name, most units first."""
    stems = {}
    for chosen in _choices(mol, Chem, groups, systems):
        part = SimpleNamespace(supported=True, principal=chosen)
        for writer in _writers(chosen[0].kind):
            joints = writer(mol, Chem, part, systems)
            while joints and len(joints) > 1:
                prefixes = _alike(mol, Chem, joints, stem, stems)
                if prefixes is not None:
                    if _on_one_link(mol, Chem, joints, systems):
                        yield chosen, joints, prefixes
                    break
                joints = _nearer(mol, Chem, chosen, joints)


def _nearer(mol, Chem, chosen, joints):
    """The joints one chain atom nearer to the suffix groups, or ().

    The way to the link may leave the parent chain: in HOOC-CH(CH2-CH3)-CO-O- the unit is butanoic acid.
    """
    rows = []
    for root, connector in joints:
        ways = [Chem.GetShortestPath(mol, root, g.center) for g in chosen if g.center != root]
        way = min((way for way in ways if connector not in way), key=len, default=())
        if len(way) < 3 or mol.GetAtomWithIdx(way[1]).GetAtomicNum() != 6 or any(
                mol.GetAtomWithIdx(i).IsInRing() for i in way[:2]):
            return ()
        rows.append((way[1], root))
    return rows


def _written(mol, Chem, groups, chosen, joints, systems, labels):
    part = SimpleNamespace(supported=True, principal=chosen)
    row = _assembled(mol, Chem, part, systems, joints, labels, partial=True)
    return row[-1] if row is not None else _beside_acids(mol, Chem, groups, chosen, joints, labels)


def _on_the_senior_phane(mol, systems, found):
    """Among names with equally many units, the one whose link is the senior phane (P-44.2.2.2.6)."""
    if len(found) == 1:
        return found[0][2]
    from .phane_frames import linear_phanes

    held = [frozenset(connector for _root, connector in joints) for _chosen, joints, _text in found]
    phanes = linear_phanes(mol, systems, lambda atoms: any(row <= atoms for row in held))
    senior = [text for row, (_chosen, _joints, text) in zip(held, found, strict=True)
              if any(row <= frozenset(phane.skeleton.atoms) for phane in phanes)]
    # P-14.4 (c): then low locants of the free valences.
    return min(senior or [row[2] for row in found], key=_valence_locants)


def _valence_locants(text):
    rows = re.findall(r'-([\d^,]+)-(?:di|tri|tetra|penta|hexa)yl', text)
    return ([tuple(map(int, locant.split('^'))) for locant in rows[-1].split(',')] if rows else []), text


def _beside_acids(mol, Chem, groups, chosen, joints, labels):
    """The name with the acid groups that are not multiplied as carboxy groups of the linker, or ''.

    Chloro groups stand for them while the linker is named: both are cited as prefixes only.
    """
    others = [g.center for g in groups if g not in chosen]
    if any(g.kind != 'acid' for g in groups) or any(a.GetAtomicNum() == 17 for a in mol.GetAtoms()):
        return ''
    copy, gone = Chem.RWMol(mol), set()
    for center in others:
        near = [n for n in mol.GetAtomWithIdx(center).GetNeighbors() if n.GetAtomicNum() != 8]
        if len(near) != 1 or near[0].GetAtomicNum() != 6 or any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(near[0]).GetAtomicNum() != 6 for b in near[0].GetBonds()):
            return ''
        gone |= {n.GetIdx() for n in mol.GetAtomWithIdx(center).GetNeighbors() if n.GetAtomicNum() == 8}
        atom = copy.GetAtomWithIdx(center)
        atom.SetAtomicNum(17)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
    place, count = {}, 0
    for i in range(mol.GetNumAtoms()):
        if i not in gone:
            place[i], count = count, count + 1
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return ''
    if labels is not None:
        labels = Labels(({place[i]: d for i, d in labels[0].items()},
                         {frozenset(place[i] for i in pair): d for pair, d in labels[1].items()}))
    part = SimpleNamespace(supported=True, principal=tuple(
        SimpleNamespace(kind=g.kind, center=place[g.center]) for g in chosen))
    row = _assembled(plain, Chem, part, _ring_systems(plain), [(place[r], place[c]) for r, c in joints], labels,
                     partial=True)
    return row[-1].replace('chloro', 'carboxy') if row is not None else ''


def _parent(name):
    """The parent and suffix of a substitutive name without its detachable prefixes."""
    from .modified_acid_names import split_prefixes

    split = split_prefixes(split_front(name)[1])
    if split and not split[0]:
        alone = next((parent for parent in _ONE_PLACE if split[1].endswith(parent)), '')
        if alone:
            return alone
    return re.sub(r'^(cyclo[a-z]+ane)-1-(?=[a-z]+(?: acid)?$)', r'\1', split[1]) if split else ''  # P-14.3.4.2


def _writers(kind):
    rows = [lambda mol, Chem, part, systems: _joints(mol, Chem, part, systems)]
    if kind in _NITROGEN_KINDS:
        rows.insert(0, lambda mol, Chem, part, systems: _nitrogen_joints(mol, part.principal))
    if kind in {'alcohol', 'thiol', 'selenol', 'amine'}:
        rows.append(lambda mol, Chem, part, systems: _short_chain_joints(mol, part, systems))
    return rows


def _choices(mol, Chem, groups, systems):
    """Sets of groups that make two or more equal cores, the most numerous sets first (P-45.1.2)."""
    ring_of, cores = {i: system for system in systems for i in system}, {}
    for group in groups:
        host = ring_of.get(group.center) or next((ring_of[n.GetIdx()] for n in mol.GetAtomWithIdx(
            group.center).GetNeighbors() if n.GetIdx() in ring_of), None)
        cores.setdefault(host or frozenset({group.center}), []).append(group)
    if not 2 <= len(cores) <= _MAX_CORES:
        return
    alike = {}
    for core, held in cores.items():
        key = (Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(core)), tuple(sorted(g.kind for g in held)))
        alike.setdefault(key, []).append(held)
    around = {group.center: _surroundings(mol, Chem, group.center) for group in groups}
    for size in range(max(map(len, alike.values())), 1, -1):
        rows = [chosen for held in alike.values() for chosen in combinations(held, size)]
        rows.sort(key=lambda chosen: len({tuple(sorted(around[g.center] for g in held)) for held in chosen}))
        for chosen in rows[:_MAX_CHOICES]:
            yield tuple(group for held in chosen for group in held)


def _surroundings(mol, Chem, center):
    """The atoms within three bonds of a group: units that are equal agree in most of them."""
    near = {center}
    for _step in range(3):
        near |= {n.GetIdx() for i in near for n in mol.GetAtomWithIdx(i).GetNeighbors()}
    return Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(near), rootedAtAtom=center)


def _alike(mol, Chem, joints, stem, stems):
    """How many prefixes each of the units at these joints has, or None if they differ or have another parent."""
    from .branch_rules import collect_subtree

    everything, units = frozenset(range(mol.GetNumAtoms())), []
    for root, connector in joints:
        units.append((everything - set(collect_subtree(mol, connector, root)), root))
    found = {_signature(mol, Chem, atoms, root) for atoms, root in units}
    if len(found) != 1:
        return None
    key = found.pop()
    if key not in stems:
        unit = _unit_name(mol, Chem, *units[0], True)
        stems[key] = (_parent(unit[0]), _prefix_count(unit[0])) if unit else ('', 0)
    return stems[key][1] if stems[key][0] == stem else None


def _prefix_count(name):
    from .modified_acid_names import split_prefixes

    split = split_prefixes(split_front(name)[1])
    return len(split[0]) or int(split[1] != _parent(name)) if split else 0


def _on_one_link(mol, Chem, joints, systems):
    """Among four or more rings of the link, the units are on the ring systems and atoms of one path."""
    if len(systems) < 4 or len(joints) < 3:
        return True
    paths = [Chem.GetShortestPath(mol, a, b) for (_r, a), (_s, b) in combinations(joints, 2)]
    longest = max(paths, key=len)
    met = {system for system in systems if set(longest) & system}
    ring_of = {i: system for system in systems for i in system}
    return all(c in longest or ring_of.get(c) in met for _root, c in joints)
