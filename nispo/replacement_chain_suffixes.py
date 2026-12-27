"""P-51.4 with P-65.5 and P-66.4: 'a' chains that end in an acid, halide, amide, amidine or nitrile group.

A chain with four or more heterounits is the preferred parent of a terminal
group: 3-oxo-...-tetraazahexadecanedioyl difluoride, -amide, -diimidamide.
The chain is taken between carbon atoms, through C=N bonds where these are
part of it. Groups that no chain end can hold are left to other writers.
"""
from __future__ import annotations

from .bluebook_ionic_acid_methods import _plain
from .configuration_census import configured
from .constants import MULT
from .heteroatom_hydrides import Group
from .heterochain_parents import _render, _units
from .polycarbonic_names import polycarbonic_decision

RULE = 'P-51.4.1/P-65.5.1/P-66.4.1'
_HALIDE = {9: 'fluoride', 17: 'chloride', 35: 'bromide', 53: 'iodide'}
_CHAIN = (6, 7, 8, 16)


def terminal_chain_name(mol, Chem, _numbers):
    if not _plain(mol, Chem, {1, *_CHAIN, *_HALIDE}, configured=True, limit=150) or any(
            a.GetAtomicNum() == 16 and a.GetTotalValence() != 2 or a.GetAtomicNum() == 7 and a.GetTotalValence() != 3
            for a in mol.GetAtoms()):
        return ''
    ends = {}
    for atom in mol.GetAtoms():
        found = _terminal(mol, atom)
        if found:
            ends.setdefault(found[0], []).append((atom.GetIdx(), *found[1:]))
    marked = configured(mol)
    if 0 not in ends and (ester := _ester_name(mol, Chem)):
        return ester
    if marked and len(ends.get(0, ())) != 1:
        return ''
    if 0 not in ends:
        name = _substituted_diamide(mol, Chem, 8) or 2 not in ends and _substituted_diamide(mol, Chem, 7)
        if name:
            return name
    if not ends or polycarbonic_decision(mol, Chem) is not None:
        return ''
    rank = min(ends)
    if len(ends[rank]) > 2 or len({word for _c, word, _atoms in ends[rank]}) != 1:
        return ''
    if _senior_elsewhere(mol, rank) and (rank or any(_acylated_amino_acid(mol, row[0]) for row in ends[0])):
        return ''
    word, sites = ends[rank][0][1], ends[rank]
    if len(sites) == 2:
        paths = [Chem.GetShortestPath(mol, sites[0][0], sites[1][0])]
    else:
        paths = [Chem.GetShortestPath(mol, sites[0][0], a.GetIdx()) for a in mol.GetAtoms()
                 if a.GetAtomicNum() == 6 and a.GetIdx() != sites[0][0]]
    best = None
    for path in paths:
        atoms = [mol.GetAtomWithIdx(i) for i in path]
        if any(a.IsInRing() or a.GetAtomicNum() not in _CHAIN for a in atoms) or _units(mol, path) < 4:
            continue
        hetero = [a.GetAtomicNum() for a in atoms if a.GetAtomicNum() != 6]
        # P-44.3: most heteroatoms, longest chain, then the senior heteroatoms O, S, N.
        key = (-len(hetero), -len(path), [-hetero.count(z) for z in (8, 16, 7)])
        if best is not None and key > best[0]:
            continue
        groups = [Group((rank, 0), word, next(n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors()
                                              if n.GetIdx() in path), frozenset(own | {c})) for c, _w, own in sites]
        for way in (path, path[::-1]):
            row = _render(mol, Chem, way, groups, [])
            if row is not None and (best is None or (key, row) < best[:2]):
                best = key, row, way
    if best is None:
        return ''
    name = best[1][1]
    if marked:
        return _configured_acid(mol, Chem, best[2], sites[0])
    if rank == 1:
        halide = _HALIDE[mol.GetAtomWithIdx(min(i for i in sites[0][2] if mol.GetAtomWithIdx(
            i).GetAtomicNum() in _HALIDE)).GetAtomicNum()]
        name += ' ' + (MULT[len(sites)] if len(sites) > 1 else '') + halide
    if rank in (1, 3, 4) and len(sites) == 2:
        # The two ends need no locants: tetraazaheptadecanediimidamide.
        ending = {1: 'dioyl', 3: 'diimidamide', 4: 'dinitrile'}[rank]
        head, _dash, tail = name.rpartition('-' + ending)
        name = head.rpartition('-')[0] + ending + tail
    return name


def _ester_name(mol, Chem):
    """P-51.4.1.3/P-65.6.3.3.4.3: the ester group at the end of the senior chain of the acid components."""
    from .mapped_ester_general import ester_organyl_words
    from .replacement_chain_amides import _chains, chain_rank
    from .replacement_chain_diesters import _arm, _end_groups
    from .replacement_chain_writer import ChainGroup, written_chains

    rows = [row for row in _end_groups(mol) if mol.GetAtomWithIdx(row[2]).GetTotalNumHs() == 0]
    if not rows or any(
            a.GetAtomicNum() == 6 and a.GetIdx() not in {row[0] for row in rows}
            and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(a).GetAtomicNum() in (8, 16) for b in a.GetBonds())
            and any(n.GetAtomicNum() in (8, 16) and mol.GetBondBetweenAtoms(
                a.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 1 for n in a.GetNeighbors()) for a in mol.GetAtoms()):
        return ''
    if len(rows) > 1 and not _single_acids(mol, rows):
        return ''
    best = None
    for carbon, oxo, link in rows:
        inner = [n for n in mol.GetAtomWithIdx(carbon).GetNeighbors() if n.GetIdx() not in (oxo, link)]
        if inner[0].GetAtomicNum() != 6 or inner[0].IsInRing() or _acylated_amino_acid(mol, carbon):
            return ''
        for path in _chains(mol, carbon):
            if _units(mol, path) < 4 or link in path:
                continue
            key = chain_rank(mol, path)
            if best is None or key < best[0]:
                best = key, [path], [(carbon, oxo, link)]
            elif key == best[0]:
                best[1].append(path)
                best[2].append((carbon, oxo, link))
    if best is None or len(set(best[2])) != 1:
        return ''
    carbon, oxo, link = best[2][0]
    arm = _arm(mol, Chem, carbon, oxo, link)
    if arm is None or arm.atoms & {carbon, oxo, link}:
        return ''
    words = ester_organyl_words(mol, Chem, (arm,), ('1',))
    group = ChainGroup(carbon, arm.atoms | {oxo, link})
    rows = [row for path in best[1] for row in written_chains(mol, Chem, path, (group,), 'oate')]
    return f'{words} {min(rows)[1]}' if words and rows else ''


def _single_acids(mol, rows):
    """Whether every ester group joins an acid of one acid group to an alcohol of one hydroxy group.

    Other polyesters have a di- or polyvalent component (P-65.6.3.3.2, P-65.6.3.3.3).
    """
    from .polyester_names import _components, ester_sites

    sites = ester_sites(mol)
    if not sites or len(sites) != len(rows):
        return False
    owner, _parts = _components(mol, sites)
    return all(len({owner[getattr(site, end)] for site in sites}) == len(sites) for end in ('acyl', 'root'))


def _configured_acid(mol, Chem, path, site):
    """The acid on the chosen chain with the configuration of the chain and its prefixes."""
    from .replacement_chain_writer import ChainGroup, written_chains

    acid, _word, own = site
    rows = list(written_chains(mol, Chem, tuple(path), (ChainGroup(acid, frozenset(own)),), 'oic acid'))
    return min(rows)[1] if rows else ''


def _substituted_diamide(mol, Chem, element):
    """P-66.1.1.3.1/P-66.4.1.4.1: amide or imidamide groups at both chain ends, substituted on nitrogen.

    ``element`` is the doubly bonded atom, oxygen or nitrogen.
    """
    rank, word = {8: (2, 'carboxamide'), 7: (3, 'carboximidamide')}[element]
    centres = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3:
            continue
        imino = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == element and n.GetDegree() == 1
                 and mol.GetBondBetweenAtoms(n.GetIdx(), atom.GetIdx()).GetBondTypeAsDouble() == 2]
        amino = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 7 and n.GetTotalValence() == 3
                 and mol.GetBondBetweenAtoms(n.GetIdx(), atom.GetIdx()).GetBondTypeAsDouble() == 1]
        if len(imino) == 1 and len(amino) == 2:
            centres[atom.GetIdx()] = imino[0].GetIdx(), {n.GetIdx() for n in amino}
    if not 2 <= len(centres) <= 6 or _senior_elsewhere(mol, rank):
        return ''
    paths = [Chem.GetShortestPath(mol, a, b) for a in centres for b in centres if a < b]
    paths = [p for p in paths if not any(mol.GetAtomWithIdx(i).IsInRing() for i in p)
             and all(mol.GetAtomWithIdx(i).GetAtomicNum() in _CHAIN for i in p) and centres.keys() <= set(p)]
    if len(paths) != 1 or _units(mol, paths[0]) < 4:
        return ''
    path, groups, arms = paths[0], [], 0
    for end, inner in ((path[0], path[1]), (path[-1], path[-2])):
        imino, amino = centres[end]
        if inner not in amino:
            return ''
        nitrogen = mol.GetAtomWithIdx(next(iter(amino - {inner})))
        beyond = [n for n in nitrogen.GetNeighbors() if n.GetIdx() != end]
        if nitrogen.IsInRing() or any(n.GetAtomicNum() != 6 or mol.GetBondBetweenAtoms(
                n.GetIdx(), nitrogen.GetIdx()).GetBondTypeAsDouble() != 1 for n in beyond):
            return ''
        arms += len(beyond)
        groups.append(Group((rank, 0), word, inner, frozenset({end, imino, nitrogen.GetIdx()}),
                            (nitrogen.GetIdx(),)))
    if not arms:
        return ''
    rows = [_render(mol, Chem, way, _ordered(way, groups), []) for way in (path, path[::-1])]
    if None in rows:
        return ''
    if element == 8:
        return min(rows)[1]
    head, _dash, tail = min(rows)[1].rpartition('-diimidamide')
    return head.rpartition('-')[0] + 'diimidamide' + tail


def _ordered(way, groups):
    return groups if groups[0].site == way[1] else groups[::-1]


def _terminal(mol, atom):
    """(rank in P-41, suffix word, own atoms) of a group on a chain end, or None."""
    if atom.GetAtomicNum() != 6 or atom.IsInRing():
        return None
    leaves, onward = [], []
    for bond in atom.GetBonds():
        n = bond.GetOtherAtom(atom)
        if n.GetDegree() == 1 and n.GetAtomicNum() != 6:
            leaves.append((n.GetAtomicNum(), bond.GetBondTypeAsDouble(), n.GetTotalNumHs()))
        else:
            onward.append(n)
    own = {n.GetIdx() for n in atom.GetNeighbors()} - {n.GetIdx() for n in onward}
    if len(onward) != 1 or onward[0].GetAtomicNum() not in _CHAIN:
        return None
    kinds = sorted(leaves)
    if kinds == [(8, 1.0, 1), (8, 2.0, 0)]:
        return 0, 'carboxylic acid', own
    if len(kinds) == 2 and kinds[0] == (8, 2.0, 0) and kinds[1][0] in _HALIDE:
        return 1, 'carbonyl ' + _HALIDE[kinds[1][0]], own
    if kinds == [(7, 1.0, 2), (8, 2.0, 0)]:
        return 2, 'carboxamide', own
    if kinds == [(7, 1.0, 2), (7, 2.0, 1)]:
        return 3, 'carboximidamide', own
    if kinds == [(7, 3.0, 0)]:
        return 4, 'carbonitrile', own
    return None


def _acylated_amino_acid(mol, acid):
    """Whether the acid group ends a peptide, which keeps its amino acid names (P-103)."""
    for host in mol.GetAtomWithIdx(acid).GetNeighbors():
        for nitrogen in host.GetNeighbors() if host.GetAtomicNum() == 6 else ():
            if nitrogen.GetAtomicNum() == 7 and any(
                    n.GetIdx() != host.GetIdx() and any(
                        b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetAtomicNum() in (8, 16) for b in n.GetBonds())
                    for n in nitrogen.GetNeighbors()):
                return True
    return False


def _senior_elsewhere(mol, rank):
    """An acid derivative of carbon outside the chain ends that would compete for the parent."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        oxo = [b for b in atom.GetBonds() if b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() in (8, 16)]
        if not oxo:
            continue
        kin = [n for n in atom.GetNeighbors() if n.GetIdx() != oxo[0].GetOtherAtom(atom).GetIdx()]
        carbons = [n for n in kin if n.GetAtomicNum() == 6]
        for n in kin:
            beyond = [m for m in n.GetNeighbors() if m.GetIdx() != atom.GetIdx()]
            if n.GetAtomicNum() == 7 and carbons and beyond:
                return True                 # amides and peptides keep their acid components
            if n.GetAtomicNum() in (8, 16) and rank and any(m.GetAtomicNum() == 6 for m in beyond):
                return True                 # an ester is senior to every group but the acid
            if n.GetAtomicNum() in (8, 16) and not beyond and rank:
                return True
    return False
