"""Pseudoketones of oxidized chalcogen chains (P-64.3, P-67.3, P-68.4.3).

Directly bonded sulfonyl or sulfinyl groups and the O-bridged sulfites have no
parent acid of their own. Their chain is a lambda hydride with -one or -imine
suffixes: 1-ethyl-2-methyl-1lambda6,2lambda6-diselane-1,1,2,2-tetrone.
"""
from __future__ import annotations

from .bluebook_ionic_acid_methods import _out, _plain
from .constants import MULT
from .formatting import format_prefixes, prefix_alphabetization_key
from .heteroatom_hydrides import NITRILE, _ALLOWED, _all_groups, _order, _parent_word
from .heteroatom_prefixes import branch_prefix

RULE = 'P-64.3/P-68.4.3.2'
_CENTRES = (16, 34, 52)
_SUFFIX = {8: 'one', 16: 'thione', 34: 'selone', 52: 'tellone', 7: 'imine'}


def oxidized_chain_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED):
        return None
    oxidized = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() in _CENTRES and not atom.IsInRing():
            ends = [n.GetIdx() for n in atom.GetNeighbors() if n.GetDegree() == 1
                    and _order(mol, atom.GetIdx(), n.GetIdx()) == 2]
            if ends:
                oxidized[atom.GetIdx()] = ends
    if len(oxidized) < 2:
        return None
    path = _chain(mol, oxidized)
    if path is None or any(g.rank[0] <= NITRILE for g in _all_groups(mol)):
        return None
    ends = [(i, j) for i, row in oxidized.items() for j in row]
    kinds = {mol.GetAtomWithIdx(j).GetAtomicNum() for _, j in ends}
    if len(kinds) != 1 or not kinds <= set(_SUFFIX):
        return None
    ketones = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and any(
        n.GetAtomicNum() in (8, *_CENTRES) and _order(mol, a.GetIdx(), n.GetIdx()) == 2
        for n in a.GetNeighbors()))
    if ketones >= len(ends) or ketones and kinds == {7}:
        return None
    word = _parent_word(mol, path)
    if word is None or word[2]:
        return None
    rows = []
    for oriented in (path, path[::-1]):
        place = {a: k for k, a in enumerate(oriented, 1)}
        prefixes = []
        for i in oriented:
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() in place or (i, n.GetIdx()) in ends or n.GetAtomicNum() == 1:
                    continue
                row = branch_prefix(mol, Chem, n.GetIdx(), i)
                if row is None:
                    return None
                prefixes.append((str(place[i]), row[0]))
        raised = [(k, mol.GetAtomWithIdx(i).GetTotalValence()) for k, i in enumerate(oriented, 1)
                  if i in oxidized]
        sites = sorted(place[i] for i, _ in ends)
        order = [int(w) for w, t in sorted(prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), p[0]))]
        rows.append((sites, [(-v, k) for k, v in raised], sorted(order), order, prefixes, raised))
    sites, _, _, _, prefixes, raised = min(rows)
    count = len(ends)
    suffix, multiplier = _SUFFIX[kinds.pop()], MULT[count]
    if multiplier.endswith('a') and suffix[0] in 'aeiou':
        multiplier = multiplier[:-1]
    lambdas = ','.join(f'{k}lambda{v}' for k, v in raised)
    text = format_prefixes(prefixes, hierarchical_enclosures=True) + '-' if prefixes else ''
    name = f'{text}{lambdas}-{word[0]}e-{",".join(map(str, sites))}-{multiplier}{suffix}'
    return _out(mol, name, [path[0]], RULE)


def _chain(mol, oxidized):
    """All oxidized atoms as X-X or X-O-X, bonded as P-68.4.3 requires."""
    if len(oxidized) != 2:
        return None
    a, b = oxidized
    if mol.GetAtomWithIdx(a).GetAtomicNum() != mol.GetAtomWithIdx(b).GetAtomicNum():
        return None

    def others(i, *known):
        return [n.GetAtomicNum() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                if n.GetIdx() not in known and n.GetIdx() not in oxidized[i]]
    if mol.GetBondBetweenAtoms(a, b) is not None:
        return (a, b) if all(others(i, a, b) == [6] for i in (a, b)) else None
    links = [n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors()
             if n.GetAtomicNum() == 8 and mol.GetBondBetweenAtoms(n.GetIdx(), b) is not None]
    if len(links) != 1 or any(len(row) != 1 for row in oxidized.values()):
        return None
    return (a, links[0], b) if all(others(i, links[0]) == [8] for i in (a, b)) else None
