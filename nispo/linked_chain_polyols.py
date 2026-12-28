"""Polyols whose ester groups lie on one 'a' chain, such as the two glycerol units of a diphosphatidylglycerol.

P-51.4.1.1: a chain with four or more heterounits is one parent, and -O-P(O)(OH)-O-
has three of them. The ester groups on its carbon atoms therefore belong to one
multivalent organyl group (P-65.6.3.3.3), as in
...-tetraoxa-...-diphosphapentadecane-1,2,14,15-tetrayl.
"""
from __future__ import annotations

_VALENCES = {6: (4,), 7: (3,), 8: (2,), 14: (4,), 15: (3, 5), 16: (2,)}
_MOST_SITES = 10


def linked_chain(mol, Chem, roots):
    """The senior chain of four or more heterounits through most of the atoms ``roots``, or ()."""
    from .heterochain_parents import _units

    rows = []
    for a in sorted(roots):
        for b in sorted(roots):
            path = Chem.GetShortestPath(mol, a, b) if a < b else ()
            if path and all(_chain_atom(mol, i) for i in path) and _units(mol, path) > 3:
                for head in _tails(mol, path[0], path[1]):
                    for tail in _tails(mol, path[-1], path[-2]):
                        whole = (*reversed(head), *path, *tail)
                        rows.append((-len(roots & set(whole)), -_units(mol, whole), -len(whole), whole))
    return min(rows)[3] if rows else ()


def _chain_atom(mol, idx):
    atom = mol.GetAtomWithIdx(idx)
    return not atom.IsInRing() and not atom.GetFormalCharge() and atom.GetTotalValence() in _VALENCES.get(
        atom.GetAtomicNum(), ())


def _tails(mol, end, before):
    """The carbon chains that go on from ``end`` away from ``before``, one of them empty."""
    stack, found = [((), end, before)], []
    while stack:
        tail, here, last = stack.pop()
        found.append(tail)
        stack += [((*tail, n.GetIdx()), n.GetIdx(), here) for n in mol.GetAtomWithIdx(here).GetNeighbors()
                  if n.GetIdx() != last and n.GetAtomicNum() == 6 and _chain_atom(mol, n.GetIdx())]
    return found


def linked_chain_group(mol, Chem, sites):
    """The ester groups on the chain of ``linked_chain`` when these stand on more than one carbon chain, or ()."""
    if len(sites) > _MOST_SITES:
        return ()
    path = linked_chain(mol, Chem, {s.root for s in sites})
    return tuple(s for s in sites if s.root in path)


def chain_locants(unit, Chem, name, hosts):
    """{atom: locant} of the 'a' chain on which the polysulfonic acid ``unit`` has the name ``name``, or {}."""
    from .replacement_substituent_chains import chains_through

    for path in chains_through(unit, hosts[0], frozenset()):
        if set(hosts) <= set(path):
            text, table = chain_acid_name(unit, Chem, path)
            if text == name:
                return table
    return {}


def chain_acid_name(unit, Chem, path):
    """(name, {atom: locant}) of the polysulfonic acid ``unit`` on the 'a' chain ``path`` of its atoms, or ('', {})."""
    from .replacement_chain_writer import ChainGroup, written_chains

    groups = []
    for i in path:
        for sulfur in unit.GetAtomWithIdx(i).GetNeighbors():
            if sulfur.GetIdx() not in path and sulfur.GetAtomicNum() == 16 and sulfur.GetDegree() == 4 and sum(
                    n.GetDegree() == 1 and n.GetAtomicNum() == 8 for n in sulfur.GetNeighbors()) == 3:
                groups.append(ChainGroup(i, frozenset(
                    {sulfur.GetIdx(), *(n.GetIdx() for n in sulfur.GetNeighbors())} - {i})))
    rows = list(written_chains(unit, Chem, path, tuple(groups), 'sulfonic acid'))
    if len(rows) != 2:
        return '', {}
    (_key, name), order = min(zip(rows, (path, path[::-1])))
    return name, {i: str(k) for k, i in enumerate(order, 1)}
