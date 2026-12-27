"""P-44.1.1: chains, rings and carbon parents by the number of amide suffixes that they carry.

In a peptide amide only a side-chain amide group (asparagine, glutamine) and
another amide group that points away from it can end one chain: the chain runs
through the nitrogen atoms of every other group.
"""
from __future__ import annotations

from collections import Counter

from .heterochain_parents import _units

_CROWD = 24          # amide groups on side chains of one compound; beyond, the pairs are too many


def shared_chains(mol, Chem, rows):
    """[(chain, amide groups)] of the 'a' chains with most amide suffixes, two or more, or []."""
    from .replacement_chain_amides import grown_chains

    rows = [row for row in rows if _host(mol, row[0]) is not None]
    pairs = []
    for k, first in enumerate(rows):
        for last in rows[k + 1:]:
            path = _between(mol, Chem, first, last)
            if path and _units(mol, path) > 3:
                pairs.append((path, first, last))
    if len(pairs) > _CROWD * _CROWD:
        return []
    found = []
    for path, first, last in pairs:
        if len(path) < 4:
            continue
        inner = path[1:-1]
        linked = [row for row in rows if row[0] not in inner and _host(mol, row[0]) in inner]
        if len(linked) < 3:
            found.append((path, (first, last)))
            continue
        # P-65.1.2.2.1: more than two groups are all outside the chain, which may go on beyond them.
        if len({_host(mol, row[0]) for row in linked}) != len(linked):
            continue                        # geminal groups need primed locants (P-66.1.1.3.1.2)
        barred = frozenset(row[0] for row in linked)
        for head in grown_chains(mol, inner, barred):
            for whole in grown_chains(mol, head[::-1], barred):
                found.append((whole, _linked(mol, rows, whole)))
    most = max((len(groups) for _path, groups in found), default=0)
    unique = {}
    for path, groups in found:
        if len(groups) == most:
            unique[min(path, path[::-1])] = groups
    return list(unique.items())


def _linked(mol, rows, path):
    return tuple(row for row in rows if row[0] not in path and _host(mol, row[0]) in path)


def _host(mol, carbon):
    """The acyclic carbon atom that carries the amide group, or None."""
    return next((n.GetIdx() for n in mol.GetAtomWithIdx(carbon).GetNeighbors()
                 if n.GetAtomicNum() == 6 and not n.IsInRing()), None)


def amides_end_chain(mol, Chem, centers):
    """P-51.1.4: two amide groups at the ends of one 'a' chain, which goes before a multiplicative name."""
    if len(centers) != 2:
        return False
    ends = []
    for center in centers:
        atom = mol.GetAtomWithIdx(center)
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            return False
        ends.append((center, *(n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() != 6)))
        if len(ends[-1]) != 3 or not any(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in ends[-1]) or _host(
                mol, center) is None:
            return False
    path = _between(mol, Chem, *ends)
    return path is not None and _units(mol, path) > 3


def _between(mol, Chem, first, last):
    """The chain between two amide carbon atoms that takes in neither nitrogen atom, or None."""
    from .replacement_chain_amides import onward_atoms

    path = tuple(Chem.GetShortestPath(mol, first[0], last[0]))
    if len(path) < 6 or path[1] != _host(mol, first[0]) or path[-2] != _host(mol, last[0]):
        return None
    if any(path[k] not in onward_atoms(mol, path[:k]) for k in range(1, len(path))):
        return None
    return path


def ring_amides(mol, rows):
    """The greatest number of amide groups on one ring system."""
    system = {}
    for ring in mol.GetRingInfo().AtomRings():
        merged = {i for i in ring} | {i for i in system if system[i] in {system[j] for j in ring if j in system}}
        system.update(dict.fromkeys(merged, min(merged)))
    counts = Counter(system[n.GetIdx()] for row in rows for n in mol.GetAtomWithIdx(row[0]).GetNeighbors()
                     if n.GetIdx() in system and n.GetIdx() != row[2])
    return max(counts.values(), default=0)


def joined_amides(mol, Chem, rows):
    """The number of amide suffixes that one carbon chain could carry, counted to three."""
    carbons, joined = [row[0] for row in rows], {}
    for k, a in enumerate(carbons):
        for b in carbons[k + 1:]:
            if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing()
                   for i in Chem.GetShortestPath(mol, a, b)):
                joined.setdefault(a, set()).add(b)
                joined.setdefault(b, set()).add(a)
    return 1 + min(2, max(map(len, joined.values()), default=0))
