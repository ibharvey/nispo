"""P-46.1: 'a' substituent chains, which can go on beyond their point of attachment.

The principal substituent chain has most heteroatoms and is then the longest
one, wherever its free valence is: 3,6,9,12-tetraoxahexadecan-14-yl, not
1-ethyl-3,6,9,12-tetraoxatetradecan-1-yl.
"""
from __future__ import annotations

from .constants import ROOTS
from .heterochain_parents import _RANK, _units
from .molecule_cache import mol_cache_dict

_CROWD = 400


def replacement_chain_prefix(mol, Chem, root, blocked):
    """The prefix of the senior 'a' chain that holds the carbon atom ``root``, or ''."""
    cache = mol_cache_dict(mol, 'replacement_chain_prefix')
    if (root, blocked) not in cache:
        cache[root, blocked] = ''                # a branch cannot hold itself
        cache[root, blocked] = _prefix(mol, Chem, root, blocked)
    return cache[root, blocked]


def _prefix(mol, Chem, root, blocked):
    from .acyclic_parent_scope import may_hold_replacement_chain

    atom = mol.GetAtomWithIdx(root)
    if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetFormalCharge() or not may_hold_replacement_chain(mol):
        return ''
    link = mol.GetBondBetweenAtoms(root, blocked).GetBondTypeAsDouble()
    if link not in (1, 2) or any(b.GetBondTypeAsDouble() != 1 and b.GetOtherAtom(atom).GetAtomicNum() != 6
                                 for b in atom.GetBonds()):
        return ''                                # an acyl group or a cyano group
    from .branch_rules import collect_subtree

    atoms = collect_subtree(mol, root, blocked)
    if blocked in atoms or any(mol.GetAtomWithIdx(i).GetIsotope() or _other_element(mol.GetAtomWithIdx(i)) for i in atoms):
        return ''
    rows = [row for path in _through(mol, root, blocked) for way in (path, path[::-1])
            if (row := _row(mol, Chem, way, root, atoms, 'yl' if link == 1 else 'ylidene'))]
    if not rows:
        return ''
    _key, text, path = min(rows)
    from .branch.functional_groups import _with_substituent_atom_stereo_prefix
    from .component_mapping import _general_branch_stereo_is_cited

    text = _with_substituent_atom_stereo_prefix(mol, path, text)
    return text if _general_branch_stereo_is_cited(mol, Chem, frozenset(atoms), text) else ''


def _other_element(atom):
    """An atom of another element or valence that could stand in the chain; other writers name those."""
    from .replacement_chain_amides import is_phosphate

    number = atom.GetAtomicNum()
    if atom.IsInRing() or number not in _RANK or is_phosphate(atom) or number == 15 and _only_on_rings(atom):
        return False
    if number in (7, 8):
        return bool(atom.GetFormalCharge()) and atom.GetDegree() > 1
    if number == 16 and atom.GetTotalValence() == 2:
        return False
    return number != 16 or sum(not n.IsInRing() and n.GetAtomicNum() in (
        6, 7, 8, 16) and (n.GetAtomicNum() == 6 or n.GetDegree() > 1) for n in atom.GetNeighbors()) > 1


def _only_on_rings(atom):
    """Whether no chain atom is beyond the oxygen atoms of a phosphate group."""
    return all(n.GetAtomicNum() == 8 and all(k.IsInRing() for k in n.GetNeighbors() if k.GetIdx() != atom.GetIdx())
               for n in atom.GetNeighbors())


def _through(mol, root, blocked):
    """The senior chains (P-46.1.1 to P-46.1.4) with ``root`` in them, of four or more heterounits."""
    from .replacement_chain_amides import chain_rank

    best, found = None, []
    for path in chains_through(mol, root, carboxy_carbons(mol) | {blocked}):
        if len(path) not in ROOTS or _units(mol, path) < 4:
            continue
        rank = chain_rank(mol, path)
        if best is None or rank < best:
            best, found = rank, []
        if rank == best:
            found.append(path)
    return found if len(found) <= 12 else []


def holds_replacement_chain(mol, root, atoms):
    """Whether a chain of ``atoms`` with four or more heterounits goes through the carbon atom ``root``."""
    others = frozenset(range(mol.GetNumAtoms())) - set(atoms)
    return any(_units(mol, path) > 3 for path in chains_through(mol, root, others))


def carboxy_carbons(mol):
    """P-65.1.2.2.3: the carbon atom of -COOH is that of the prefix 'carboxy', never a chain atom."""
    return frozenset(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6 and sorted(
        (mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble(), n.GetFormalCharge() < 0)
        for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1) in (
            [(1, False), (2, False)], [(1, True), (2, False)]))


def chains_through(mol, root, barred):
    """Every chain that holds the atom ``root``, inside it or as its end, and no atom of ``barred``."""
    from .replacement_chain_amides import grown_chains, onward_atoms

    arms = [list(grown_chains(mol, (root, i), barred, True)) for i in onward_atoms(mol, (root,)) if i not in barred]
    arms.append([(root,)])
    if sum(map(len, arms)) > _CROWD:
        return
    for k, some in enumerate(arms):
        for others in arms[k + 1:]:
            for one in some:
                for two in others:
                    yield (*one[:0:-1], *two)


def _row(mol, Chem, path, root, atoms, ending, extra=()):
    """(P-46.1.6 to P-46.1.13, prefix, chain) for one direction of one chain.

    ``extra`` holds the prefixes on the nitrogen atom of an amido ending."""
    from .branch_rules import branch_prefix
    from .component_mapping import mapped_general_branch
    from .formatting import format_prefixes, prefix_alphabetization_key
    from .replacement_chain_amides import is_phosphate
    from .replacement_chain_writer import multiple_bonds, stem
    from .ring_units import join_replacements

    place, prefixes, hetero = {i: k for k, i in enumerate(path, 1)}, [], {}
    for i in path:
        number = mol.GetAtomWithIdx(i).GetAtomicNum()
        if number != 6:
            hetero.setdefault(number, []).append((place[i], str(place[i]), '5' if is_phosphate(mol.GetAtomWithIdx(i)) else ''))
        for neighbor in mol.GetAtomWithIdx(i).GetNeighbors():
            j = neighbor.GetIdx()
            if j in atoms and j not in place:
                if neighbor.GetAtomicNum() == 8 and neighbor.GetDegree() == 1 and mol.GetBondBetweenAtoms(
                        i, j).GetBondTypeAsDouble() == 2:
                    text = 'oxo'
                else:
                    text = mapped_general_branch(mol, Chem, j, i)[0] or branch_prefix(mol, j, i)
                if not text or ' ' in text:
                    return None
                prefixes.append((str(place[i]), text))
    double, triple = multiple_bonds(mol, path)
    cited = sorted((prefix_alphabetization_key(text), text, int(where)) for where, text in prefixes)
    cited_prefixes = [*extra, *prefixes]
    text = (format_prefixes(cited_prefixes, hierarchical_enclosures=True) + '-' if cited_prefixes else '') + (
        f'{join_replacements(hetero)}{stem(len(path), double, triple)}-{place[root]}-{ending}')
    return ((sorted(row[0] for rows in hetero.values() for row in rows),
             [sorted(row[0] for row in hetero.get(z, ())) for z in _RANK], place[root], sorted(double + triple), double,
             -len(prefixes), sorted(int(where) for where, _ in prefixes), [row[2] for row in cited]), text, path)


def replacement_chain_branch(mol, Chem, root, blocked):
    """(prefix, atoms of the branch) for the mapped writers, or ('', no atoms)."""
    from .branch_rules import collect_subtree

    text = replacement_chain_prefix(mol, Chem, root, blocked)
    return text, frozenset(collect_subtree(mol, root, blocked)) if text else frozenset()
