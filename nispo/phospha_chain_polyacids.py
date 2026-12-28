"""P-51.4.1.3: several carboxylic acid groups on an 'a' chain with phosphorus atoms, or three or more on any 'a' chain.

A replacement name has as many suffixes as the substitutive name would have. Two
groups at the ends of the chain are its dioic acid; otherwise every group that
the chain bears is a -carboxylic acid suffix (P-65.1.2.2). The chain is the
parent only while it bears the most acid groups (P-44.1.1), and a ring with as
many is senior to it (P-44.1.2.2). Several carboxylate groups do the same when no
phosphate group has more anionic centres (P-72.7 (a) and (e)). Without phosphorus
the chains with one or two terminal acid groups have writers of their own, and a
chain through peptide bonds keeps the names of its residues (P-103.3.2).
"""
from __future__ import annotations

import re

from .constants import MULT
from .heterochain_parents import _units
from .phospha_chain_parents import _chains, _named, _seniority

_FREE_ACID = '[CX3;!R](=[OX1])[OX2H1]'
_FREE_ANION = '[CX3;!R](=[OX1])[OX1-]'
_PREFIX = re.compile(r'carbox(?:y(?!l)|ylato)|(?:dioic acid|dioate|(?:di|tri|tetra)carboxylate)$')

_CHAIN_DIACID = re.compile(r'aza[a-z]+ane-1,[0-9]+-dioic acid$')


def _unit_charges(mol):
    """The number of anionic oxygen atoms in each phosphoric or polyphosphoric acid unit, or None."""
    from .acid_class_seniority import _nitro_charges

    inner, left, sizes = _nitro_charges(mol), {}, []
    for atom in mol.GetAtoms():
        if not atom.GetFormalCharge() or atom.GetIdx() in inner:
            continue
        host = atom.GetNeighbors()[0] if atom.GetDegree() == 1 else None
        if atom.GetFormalCharge() != -1 or atom.GetAtomicNum() != 8 or host is None:
            return None
        if host.GetAtomicNum() == 15:
            left[host.GetIdx()] = left.get(host.GetIdx(), 0) + 1
        elif host.GetAtomicNum() != 6:
            return None
    seen = set()
    for start in left:
        if start in seen:
            continue
        stack, unit = [start], {start}
        while stack:
            here = stack.pop()
            for oxygen in mol.GetAtomWithIdx(here).GetNeighbors():
                for far in oxygen.GetNeighbors():
                    if far.GetAtomicNum() == 15 and far.GetIdx() not in unit:
                        unit.add(far.GetIdx())
                        stack.append(far.GetIdx())
        seen |= unit
        sizes.append(sum(left.get(i, 0) for i in unit))
    return sizes


def _acid_groups(mol, phosphorus):
    """({carbon: atoms of the group}, whether they are anions, most centres of a phosphate) of the senior class, or None."""
    from .class_followups import _matches
    from .replacement_chain_suffixes import _acylated_amino_acid

    acids, anions = _matches(mol, _FREE_ACID), _matches(mol, _FREE_ANION)
    rows = acids or anions
    if not rows or acids and anions or phosphorus and any(
            _acylated_amino_acid(mol, row[0]) for row in rows):
        return None
    sizes = _unit_charges(mol)
    if sizes is None or acids and sizes:
        return None
    return {row[0]: frozenset(row) for row in rows}, not acids, max(sizes, default=0)


def _host(mol, carbon):
    return next((n.GetIdx() for n in mol.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() != 8), None)


def _carbon_chains(mol, Chem, own):
    """The unbranched carbon chains between the ends of the acyclic carbon skeleton."""
    allowed = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and not a.IsInRing()} - own
    near = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in allowed] for i in allowed}
    rows = []
    for start in (i for i in sorted(allowed) if len(near[i]) < 2):
        ways = [(start,)]
        while ways:
            way = ways.pop()
            more = [i for i in near[way[-1]] if i not in way]
            ways += [(*way, i) for i in more]
            if not more and way[0] <= way[-1]:
                rows.append(way)
    return rows


def _through_peptide_bond(mol, path):
    """P-103.3.1: whether the chain runs from C-1 of an alpha-amino acid to N-2 of another one."""
    from .class_followups import _matches

    return any(row[:3] + row[4:5] == tuple(i for i in row[:3] + row[4:5] if i in path) for row in _matches(
        mol, '[NX3;!R][CX4][CX3;!R](=[OX1])[NX3;!R][CX4][CX3]=[OX1]'))


def _on_one_ring(mol, hosts):
    """The most acid groups on one ring system."""
    from .polyol_ester_words import _ring_system

    systems = {}
    for host in hosts:
        if mol.GetAtomWithIdx(host).IsInRing():
            key = frozenset(_ring_system(mol, host))
            systems[key] = systems.get(key, 0) + 1
    return max(systems.values(), default=0)


def _ring_name(mol, Chem, groups, hosts, ionic):
    """P-44.1.2.2: the name on the ring that bears as many acid groups as any chain."""
    from .functional_inventory import CharacteristicGroup
    from .like_ring_parents import _anion_words
    from .ring_frames import ranked_name, suffix_site
    from .ring_parents import _systems, candidates, ring_components

    if ionic:
        mol = Chem.RWMol(mol)
        for atom in (mol.GetAtomWithIdx(i) for own in groups.values() for i in own):
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)
        mol = mol.GetMol()
        if Chem.SanitizeMol(mol, catchErrors=True):
            return ''
    acids = tuple(CharacteristicGroup('acid', carbon, tuple(sorted(own)), hosts[carbon])
                  for carbon, own in sorted(groups.items()))
    components = ring_components(mol)
    systems, phanes = _systems(mol, components, True)
    if any(system is None and phane is None for system, phane in zip(systems, phanes)):
        return ''
    rows = [(-sum(suffix_site(mol, group, row[1].atoms) is not None for group in acids), *row)
            for row in candidates(mol, systems, phanes, components, groups=acids)]
    first = min((row[:2] for row in rows), default=(0,))
    if not first[0]:
        return ''
    names = []
    for count, seniority, skeleton, _kind, frames in rows:
        if (count, seniority) != first:
            continue
        frames = frames()
        rank, name = ranked_name(mol, Chem, skeleton, frames, acids) if frames else ((), '')
        if not name:
            return ''
        names.append((rank, name))
    name = min(names)[1]
    return _anion_words(name) if ionic else name


def phospha_chain_polyacid_name(mol, Chem, name):
    """The name on the 'a' chain with several acid suffixes when ``name`` cites them as prefixes, or ''."""
    if (_PREFIX.search(name) is None or mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1 or any(
                a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    phosphorus = any(a.GetAtomicNum() == 15 and not a.IsInRing() for a in mol.GetAtoms())
    if not phosphorus and 'carboxy' not in name:
        return ''
    found = _acid_groups(mol, phosphorus)
    if found is None:
        return ''
    groups, ionic, centres = found
    hosts = {carbon: _host(mol, carbon) for carbon in groups}
    if None in hosts.values() or any(mol.GetAtomWithIdx(h).GetAtomicNum() != 6 for h in hosts.values()):
        return ''
    own = frozenset().union(*groups.values())
    chains = [path for path in _chains(mol, Chem, set(hosts.values()), own, True) if _units(mol, path) >= 4]
    if phosphorus and any(all(mol.GetAtomWithIdx(i).GetAtomicNum() != 15 for i in path) for path in chains):
        return ''
    held = {path: frozenset(c for c, h in hosts.items() if h in path)
            for path in (*chains, *_carbon_chains(mol, Chem, own))}
    most = max(map(len, held.values()), default=0)
    if not phosphorus and (most < 3 or all(len(held[path]) < most for path in chains) or any(
            len(held[path]) == most and _through_peptide_bond(mol, path) for path in chains) and not _CHAIN_DIACID.search(name)):
        return ''
    ring = _on_one_ring(mol, hosts.values())
    if centres > max(most, ring):
        return ''                   # P-72.7 (a): the phosphate is the parent
    if ring and ring >= most:
        return _ring_name(mol, Chem, groups, hosts, ionic)
    if most < 2:
        return ''
    rows = []
    for path, carbons in held.items():
        if len(carbons) != most:
            continue
        if most == 2 and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in path):
            # P-65.1.2.1: two groups on a carbon chain are its dioic acid, whatever goes on beyond them.
            ends = tuple(sorted(carbons, key=lambda c: path.index(hosts[c])))
            path = path[path.index(hosts[ends[0]]):path.index(hosts[ends[1]]) + 1]
        else:
            ends = tuple(next((c for c in carbons if hosts[c] == end), None) for end in (path[0], path[-1]))
        if most == 2 and None not in ends and ends[0] != ends[1]:
            path, inner = (ends[0], *path, ends[1]), {c: groups[c] - {c} for c in carbons}
        else:
            inner = {c: groups[c] for c in carbons}
        rows.append((path, frozenset().union(*inner.values()), path[0] in carbons))
    best = min(_seniority(mol, path) for path, _own, _ends in rows)
    rows = [row for row in rows if _seniority(mol, row[0]) == best]
    names = []
    for path, suffix, ends in rows:
        word = ('dioate' if ionic else 'dioic acid') if ends else MULT[most] + (
            'carboxylate' if ionic else 'carboxylic acid')
        for way in (path, path[::-1]):
            row = _named(mol, Chem, way, word, suffix, None)
            if row is None:
                return ''
            names.append(row)
    return min(names)[1]
