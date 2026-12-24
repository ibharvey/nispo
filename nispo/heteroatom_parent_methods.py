"""Neutral parents built on heteroatoms other than carbon.

Covers amines whose nitrogen carries a second heteroatom group (P-62.2.1),
heterones with amino ligands (P-64.4), arsonic acids (P-67.1), heteroatom
hydride chains that carry rings (P-44.1.2) and the retained formazan and triazene parents (P-68.3.1).
Every writer accounts for each heavy atom of the molecule or returns None.
"""
from __future__ import annotations

from .acyclic_parent_scope import (
    _CHALCOGENS, _HYDRIDE_ORDER, carbon_chain_paths, carbon_parent_key, citation_key,
    has_suffix_group, heteroatom_hydride_paths,
    may_hold_replacement_chain, render_hydride,
)
from .bluebook_ionic_acid_methods import _out, _plain

_ALLOWED = frozenset({1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 32, 33, 34, 35, 50, 51, 52, 53, 82, 83})
_GROUP14 = {14: "silan", 32: "german", 50: "stannan", 82: "plumban"}


def _branches(mol, Chem, parent, skip=()):
    """[(host, prefix)] for each branch on ``parent``; None unless all atoms are covered."""
    from .branch_rules import branch_prefix, collect_subtree

    owned, rows = set(parent) | set(skip), []
    for host in parent:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            index = neighbor.GetIdx()
            if index in parent or index in skip or neighbor.GetAtomicNum() == 1:
                continue
            atoms = set(collect_subtree(mol, index, host))
            order = mol.GetBondBetweenAtoms(host, index).GetBondTypeAsDouble()
            if atoms & owned:
                return None
            if order == 2 and neighbor.GetAtomicNum() == 8 and neighbor.GetDegree() == 1:
                text = "oxo"
            elif order == 1:
                text = branch_prefix(mol, index, host)
            else:
                return None
            if not text or " " in text:
                return None
            rows.append((host, text))
            owned |= atoms
    heavy = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    return rows if owned >= heavy else None


def _format(prefixes, omit=False):
    from .formatting import format_prefixes

    return format_prefixes(prefixes, omit_locants=omit, separate_unlocanted=omit,
                           hierarchical_enclosures=True)


def heteroatom_amine_decision(mol, Chem):
    """P-62.2.1.2/P-62.2.2: N-silylsilanamines, N-(alkylsulfanyl)alkanamines and mixed forms."""
    nitrogens = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.IsInRing()
                 and all(b.GetBondTypeAsDouble() == 1 for b in a.GetBonds())]
    if len(nitrogens) != 1 or not _plain(mol, Chem, _ALLOWED):
        return None
    nitrogen = nitrogens[0]
    ligands = list(nitrogen.GetNeighbors())
    if (len(ligands) < 2 or any(a.IsInRing() for a in ligands)
            or not any(a.GetAtomicNum() in _GROUP14 or a.GetAtomicNum() in (16, 34, 52) for a in ligands)
            or any(a.GetAtomicNum() not in _GROUP14 and a.GetAtomicNum() not in (6, 16, 34, 52)
                   or a.GetTotalValence() != (2 if a.GetAtomicNum() in _CHALCOGENS else 4)
                   for a in ligands)
            or has_suffix_group(mol, ignored=nitrogen.GetIdx())):
        return None
    index = nitrogen.GetIdx()
    senior = next((z for z in _HYDRIDE_ORDER if any(a.GetAtomicNum() == z for a in ligands)), 6)
    if senior == 6:
        allowed = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and not a.IsInRing()]
        return _alkanamine(mol, Chem, index, allowed)
    rows = []
    for center in ligands:
        if center.GetAtomicNum() != senior:
            continue
        if any(n.GetAtomicNum() in _GROUP14 for n in center.GetNeighbors()):
            return None  # a disilane-type parent needs its own numbering
        parts = _branches(mol, Chem, (center.GetIdx(), index))
        if parts is None:
            return None
        on_center = [("1", text) for host, text in parts if host != index]
        on_nitrogen = [("N", text) for host, text in parts if host == index]
        ordered = sorted(on_center, key=lambda row: row[1]) + on_nitrogen
        rows.append((-len(ordered), -len(on_center), [t for _, t in ordered], ordered))
    prefixes = min(rows)[3]
    name = _format(prefixes) + _GROUP14[senior] + "amine"
    return _out(mol, name, (index,), "P-62.2.1/P-44.1.2")


def _alkanamine(mol, Chem, nitrogen, carbon):
    from .branch_rules import parent_chain_name

    hosts = {n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetAtomicNum() == 6}
    ranked = {}
    for host in hosts:
        for path in _chains_through(mol, carbon, host):
            for oriented in (path, path[::-1]):
                on_path = set(oriented)
                sites = [i for i, atom in enumerate(oriented, 1)
                         for n in mol.GetAtomWithIdx(atom).GetNeighbors()
                         if n.GetIdx() not in on_path and n.GetIdx() != nitrogen and n.GetAtomicNum() > 1]
                locant = oriented.index(host) + 1
                length, multiple, double, _, first, first_double, count, sites = carbon_parent_key(
                    mol, oriented, sites)
                ranked.setdefault((length, multiple, double, locant, first, first_double, count, sites),
                                  set()).add((oriented, locant))
    if not ranked:
        return None
    rows = []
    for oriented, locant in ranked[min(ranked)]:
        parts = _branches(mol, Chem, (*oriented, nitrogen))
        parent = parent_chain_name(mol, oriented, as_substituent=False)
        if parts is None or not parent:
            continue
        numbered = [(str(oriented.index(host) + 1), text) for host, text in parts if host != nitrogen]
        prefixes = numbered + [("N", text) for host, text in parts if host == nitrogen]
        unlocanted = len(oriented) == 1 or len(oriented) == 2 and not numbered
        ending = "amine" if unlocanted else f"-{locant}-amine"
        rows.append((citation_key(numbered), _format(prefixes) + parent.removesuffix("e") + ending))
    if not rows:
        return None
    return _out(mol, min(rows)[1], (nitrogen,), "P-62.2.1/P-44.3")


def _chains_through(mol, carbon, host):
    """Longest carbon chains that contain the atom carrying the suffix."""
    from .acyclic_parent_scope import _rooted_tree_paths

    arms = list(_rooted_tree_paths(mol, host, set(carbon)))
    chains = {arm for arm in arms} | {one[:0:-1] + two for one in arms for two in arms
                                      if len(one) > 1 and len(two) > 1 and one[1] != two[1]}
    longest = max(map(len, chains))
    return [chain for chain in chains if len(chain) == longest]


def amino_heterone_decision(mol, Chem):
    """P-64.4.1: a Group 15 =O center with at least one amino ligand."""
    parents = {33: "arsan", 51: "stiban", 83: "bismuthan"}
    centers = [a for a in mol.GetAtoms() if a.GetAtomicNum() in parents]
    if len(centers) != 1 or centers[0].IsInRing() or centers[0].GetTotalValence() != 3:
        return None
    center = centers[0]
    oxo = [n for n in center.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
    amino = [n for n in center.GetNeighbors() if n.GetAtomicNum() == 7 and not n.IsInRing()]
    if (len(oxo) != 1 or len(amino) != 1 or center.GetDegree() != 2
            or mol.GetBondBetweenAtoms(center.GetIdx(), oxo[0].GetIdx()).GetBondTypeAsDouble() != 2
            or not _plain(mol, Chem, _ALLOWED) or has_suffix_group(mol, ignored=amino[0].GetIdx())):
        return None
    parts = _branches(mol, Chem, (center.GetIdx(),), skip=(oxo[0].GetIdx(),))
    if not parts:
        return None
    name = _format([("1", text) for _, text in parts], omit=True) + parents[center.GetAtomicNum()] + "one"
    return _out(mol, name, (center.GetIdx(),), "P-64.4.1/P-41")


def arsonic_acid_decision(mol, Chem):
    """P-67.1.1.2: -As(=O)(OH)2 takes the parent and numbering of the phosphonic acid."""
    from .chalcogen_suffix_methods import _analogue_name

    centers = [a for a in mol.GetAtoms() if a.GetAtomicNum() in (33, 51)]
    if (len(centers) != 1 or any(a.GetAtomicNum() == 15 for a in mol.GetAtoms())
            or centers[0].GetTotalNumHs() or centers[0].GetDegree() != 4
            or not _plain(mol, Chem, _ALLOWED)):
        return None
    center = centers[0]
    kinds = sorted((n.GetAtomicNum(), n.GetDegree() if n.GetAtomicNum() == 8 else 0, n.GetTotalNumHs()
                    if n.GetAtomicNum() == 8 else 0) for n in center.GetNeighbors())
    if kinds != [(6, 0, 0), (8, 1, 0), (8, 1, 1), (8, 1, 1)]:
        return None
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(center.GetIdx()).SetAtomicNum(15)
    name = _analogue_name(copy, Chem)
    if not name.endswith("phosphonic acid") or "phospho" in name[:-15]:
        return None
    stem = "arsonic" if center.GetAtomicNum() == 33 else "stibonic"
    return _out(mol, name[:-15] + stem + " acid", (center.GetIdx(),), "P-67.1.1.2/P-41")


def ring_bearing_hydride_decision(mol, Chem):
    """P-44.1.2: a heteroatom hydride precedes every ring without a senior heteroatom."""
    rings = [a for a in mol.GetAtoms() if a.IsInRing()]
    if not rings or has_suffix_group(mol) or not _plain(mol, Chem, _ALLOWED):
        return None
    outside = [a.GetIdx() for a in mol.GetAtoms() if not a.IsInRing()]
    paths = heteroatom_hydride_paths(mol, outside)
    if not paths or (len(paths[0]) == 1 and may_hold_replacement_chain(mol)):
        return None  # one centre may belong to an 'a' chain (P-51.4.1)
    # P-44.1.2.2: the ring wins a tie, and N, P ... are ranked before Si ... B.
    order = (7, *_HYDRIDE_ORDER)
    senior = order.index(mol.GetAtomWithIdx(paths[0][0]).GetAtomicNum())
    if (any(a.GetAtomicNum() in order[:senior + 1] for a in rings)
            or any(a.GetAtomicNum() == 7 for a in mol.GetAtoms())):
        return None
    rows = []
    for path in paths:
        parts = _branches(mol, Chem, path)
        if parts is None:
            return None
        for oriented in {path, path[::-1]}:
            numbered = [(str(oriented.index(host) + 1), text) for host, text in parts]
            name = render_hydride(mol, oriented, numbered)
            if not name:
                return None
            rows.append((-len(numbered), sorted(int(i) for i, _ in numbered), citation_key(numbered), name))
    return _out(mol, min(rows)[3], paths[0][:1], "P-44.1.2/P-52.1", "substitutive")


def _nitrogen_chain(mol, first, second):
    """Atoms of a N=N-N or N=N-C=N-N unit that starts at a N=N bond, else ''."""
    def bond(i, j):
        return mol.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble()

    for start, middle in ((first, second), (second, first)):
        for near in mol.GetAtomWithIdx(middle).GetNeighbors():
            i = near.GetIdx()
            if i == start or bond(middle, i) != 1:
                continue
            if near.GetAtomicNum() == 7:
                yield (start, middle, i)
            elif near.GetAtomicNum() == 6:
                for far in near.GetNeighbors():
                    j = far.GetIdx()
                    if far.GetAtomicNum() != 7 or bond(i, j) != 2:
                        continue
                    for last in far.GetNeighbors():
                        if last.GetAtomicNum() == 7 and bond(j, last.GetIdx()) == 1:
                            yield (start, middle, i, j, last.GetIdx())


def nitrogen_chain_unit(mol, atoms=None):
    """The single triazene or formazan unit of a neutral molecule, else None.

    The formazan carbon keeps N=N as locants 1 and 2 (P-68.3.1.3.2); in a
    triaz-1-ene the double bond has the lower locant.
    """
    units = set()
    for bond in mol.GetBonds():
        ends = bond.GetBeginAtom(), bond.GetEndAtom()
        if bond.GetBondTypeAsDouble() == 2 and all(a.GetAtomicNum() == 7 for a in ends):
            units.update(_nitrogen_chain(mol, ends[0].GetIdx(), ends[1].GetIdx()))
    units = {unit for unit in units if atoms is None or set(unit) <= atoms}
    if len(units) != 1:
        return None
    unit = units.pop()
    if any(mol.GetAtomWithIdx(i).IsInRing() or mol.GetAtomWithIdx(i).GetFormalCharge() for i in unit):
        return None
    hosts = set(unit)
    if any(n.GetAtomicNum() not in (1, 6) and n.GetIdx() not in hosts
           for i in unit for n in mol.GetAtomWithIdx(i).GetNeighbors()):
        return None
    if any(mol.GetBondBetweenAtoms(i, n.GetIdx()).GetBondTypeAsDouble() != 1
           for i in unit for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in hosts):
        return None
    return unit


def nitrogen_chain_decision(mol, Chem):
    """P-68.3.1.3: formazan and triaz-1-ene as substituted parents."""
    unit = nitrogen_chain_unit(mol)
    if unit is None or not _plain(mol, Chem, _ALLOWED):
        return None
    inside = set(unit)
    if (any(a.GetAtomicNum() == 7 for a in mol.GetAtoms() if a.GetIdx() not in inside)
            or has_suffix_group(mol, ignored=unit)):
        return None
    parts = _branches(mol, Chem, unit)
    if parts is None:
        return None
    parent = "formazan" if len(unit) == 5 else "triaz-1-ene"
    name = _format([(str(unit.index(host) + 1), text) for host, text in parts]) + parent
    return _out(mol, name, (unit[0],), "P-68.3.1.3")


def nitrogen_chain_prefix(mol, root, blocked):
    """Formazan-n-yl and triaz-1-en-n-yl prefixes attached through ``root``."""
    from .branch_rules import branch_prefix, collect_subtree
    from .molecule_cache import mol_cache_get, mol_cache_set

    present = mol_cache_get(mol, "azo_bond_present")
    if present is None:
        present = mol_cache_set(mol, "azo_bond_present", any(
            b.GetBondTypeAsDouble() == 2 and b.GetBeginAtom().GetAtomicNum() == 7
            and b.GetEndAtom().GetAtomicNum() == 7 and not b.IsInRing() for b in mol.GetBonds()))
    if not present or mol.GetAtomWithIdx(blocked).GetAtomicNum() != 6:
        return ""
    unit = nitrogen_chain_unit(mol, set(collect_subtree(mol, root, blocked)))
    if (unit is None or root not in unit
            or mol.GetBondBetweenAtoms(root, blocked).GetBondTypeAsDouble() != 1
            or any(a.GetFormalCharge() or a.GetIsotope() for a in mol.GetAtoms())
            or any(int(mol.GetBondBetweenAtoms(a, b).GetStereo()) for a, b in zip(unit, unit[1:]))):
        return ""
    if mol.GetAtomWithIdx(root).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(blocked).IsInRing():
        return ""                   # this carbon atom belongs to a longer chain
    # A triazene is numbered from its free valence (P-31.1.4.2.4).
    reverse = len(unit) == 3 and unit.index(root) == 2
    if reverse:
        unit = unit[::-1]
    prefixes = []
    for position, host in enumerate(unit, 1):
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            index = neighbor.GetIdx()
            if index in unit or index == blocked or neighbor.GetAtomicNum() == 1:
                continue
            text = branch_prefix(mol, index, host)
            if not text:
                return ""
            prefixes.append((str(position), text))
    stem = "formazan" if len(unit) == 5 else "triaz-2-en" if reverse else "triaz-1-en"
    return _format(prefixes) + f"{stem}-{unit.index(root) + 1}-yl"
