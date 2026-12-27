"""Acyclic parents named by skeletal replacement with rarer elements (P-51.4).

At least four heterounits make an 'a' chain the preferred parent. This module
covers chains that hold elements beyond nitrogen, oxygen and divalent sulfur,
lambda atoms and sulfanium centres, with one class of suffix or none:
6,9-dioxa-2,4,7-trisilaundec-10-ene. It also names ordinary polyether and
polythioether chains that carry one substituted amino group.
"""
from __future__ import annotations

from .branch_rules import collect_subtree
from .constants import MULT, ROOTS
from .bluebook_ionic_acid_methods import _out, _plain
from .formatting import elides_terminal_e, format_prefixes, prefix_alphabetization_key
from .heteroatom_hydrides import (
    ACID, ALDEHYDE, AMIDE, AMINE, ESTER, KETONE, NITRILE, NONE, OL, Group, _all_groups, _order,
)
from .heteroatom_prefixes import branch_prefix

RULE = 'P-51.4/P-14.4/P-44.3'
_A = {8: 'oxa', 16: 'thia', 34: 'selena', 52: 'tellura', 7: 'aza', 15: 'phospha', 33: 'arsa',
      51: 'stiba', 83: 'bisma', 14: 'sila', 32: 'germa', 50: 'stanna', 82: 'plumba', 5: 'bora'}
_RANK = tuple(_A)
_ENDS = frozenset({6, 15, 33, 51, 83, 14, 32, 50, 82, 5})
_BONDS = {5: 3, 7: 3, 8: 2, 14: 4, 15: 3, 16: 2, 32: 4, 33: 3, 34: 2, 50: 4, 51: 3, 52: 2, 82: 4,
          83: 3}
_ALLOWED = frozenset({1, 6, 9, 17, 35, 53, *_A})
_TERMINAL = {'carboxylic acid': 'oic acid', 'carboxamide': 'amide', 'carbonitrile': 'nitrile',
             'carbaldehyde': 'al', 'carboximidamide': 'imidamide',
             **{'carbonyl ' + halide: 'oyl' for halide in ('fluoride', 'chloride', 'bromide', 'iodide')}}
_LINK = {8: 'oxan', 16: 'thian'}


def may_apply(mol):
    """Four noncarbon chain atoms, one of them out of the ordinary."""
    chain, unusual = 0, False
    for atom in mol.GetAtoms():
        number = atom.GetAtomicNum()
        if number in _A and not atom.IsInRing() and (atom.GetDegree() > 1 or number in _ENDS):
            chain += 1
            unusual |= number not in (7, 8, 16) or number == 16 and atom.GetTotalValence() != 2
    return chain > 3 and unusual or chain > 4 and _substituted_amine(mol) is not None


def _substituted_amine(mol):
    """The only acyclic nitrogen atom, when it is an amine with two or three chain ligands."""
    nitrogen = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.IsInRing()]
    if (len(nitrogen) != 1 or nitrogen[0].GetDegree() < 2 or nitrogen[0].GetFormalCharge()
            or any(n.GetAtomicNum() != 6 or n.IsInRing() for n in nitrogen[0].GetNeighbors())
            or any(b.GetBondTypeAsDouble() != 1 for b in nitrogen[0].GetBonds())):
        return None
    from .acyclic_parent_scope import has_suffix_group
    index = nitrogen[0].GetIdx()
    return None if has_suffix_group(mol, ignored=index) else index


def heterochain_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED, (0, 1)):
        return None
    cations = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    groups = _senior(mol, cations)
    if groups is None:
        return None
    if not groups and mol.GetRingInfo().NumRings():
        return None                 # P-44.1.2.2: the ring is senior
    group_atoms = {i for g in groups for i in g.atoms}
    amine = _substituted_amine(mol)
    shared = amine is not None and groups and all(g.nitrogens == (amine,) for g in groups)
    if groups and groups[0].rank[0] == AMINE and not shared and any(
            groups[0].nitrogens == g.nitrogens for g in groups[1:]):
        return None
    best = None
    for path in _paths(mol, group_atoms, cations):
        own = [g for g in groups if g.site in path]
        # One amine nitrogen is the suffix of whichever chain is senior.
        if len(own) != (1 if shared else len(groups)) or any(
                g.word in _TERMINAL and not any(i in path for i in g.atoms) for g in own):
            continue
        if _units(mol, path) < 4:
            continue
        numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
        hetero = [n for n in numbers if n != 6]
        if not shared and hetero and all(n in (7, 8, 16) for n in hetero) and all(
                mol.GetAtomWithIdx(i).GetTotalValence() <= _BONDS.get(n, 4) for i, n in zip(path, numbers)):
            continue                # the ordinary chains have writers of their own
        key = (-len(hetero), -len(path), tuple(-hetero.count(n) for n in _RANK))
        row = _render(mol, Chem, path, own, cations)
        if row is not None and (best is None or (key, row) < best):
            best = key, row
    if best is None:
        return None
    return _out(mol, best[1][1], [groups[0].site if groups else 0], RULE, 'replacement')


def _senior(mol, cations):
    """Groups of the senior class as suffixes on carbon, or None to decline."""
    if cations:
        out = []
        for atom in cations:
            number, i = atom.GetAtomicNum(), atom.GetIdx()
            if atom.IsInRing() or any(b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds()):
                return None
            if number == 16 and atom.GetTotalValence() == 3:
                out.append(Group((0, 0), 'ium', i, frozenset()))
            elif number == 7 and atom.GetTotalValence() == 4:
                hosts = [n for n in atom.GetNeighbors() if n.GetDegree() > 1]
                if len(hosts) != 1 or hosts[0].GetAtomicNum() != 6:
                    return None
                out.append(Group((0, 1), 'aminium', hosts[0].GetIdx(), frozenset({i}), (i,)))
            else:
                return None
        return out if len({g.word for g in out}) == 1 else None
    groups, cited = [g for g in _all_groups(mol) if g.rank[0] != ESTER or not any(
        mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and _chalcogen_acyl(mol, i) for i in g.atoms)], set()
    for g in groups:
        cited |= g.atoms
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        for n in atom.GetNeighbors():
            if n.GetIdx() in cited or _order(mol, atom.GetIdx(), n.GetIdx()) != 2 or \
                    n.GetAtomicNum() not in (8, 16, 34, 52):
                continue
            z = n.GetAtomicNum()
            groups.append(Group((KETONE, (8, 16, 34, 52).index(z)),
                                {8: 'one', 16: 'thione', 34: 'selone', 52: 'tellone'}[z],
                                atom.GetIdx(), frozenset({n.GetIdx()})))
    for atom in mol.GetAtoms():
        number = atom.GetAtomicNum()
        if number in (8, 16) and atom.GetDegree() == 1 and atom.GetTotalNumHs() and \
                atom.GetNeighbors()[0].GetAtomicNum() != 6:
            return None             # an acid or a hydride with its own suffix
    top = min((g.rank for g in groups), default=(NONE, 0))
    if top[0] == NONE:
        # Esters and other acid derivatives of the noncarbon elements.
        return None if any(a.GetAtomicNum() in (5, 15, 33, 51) and any(
            n.GetAtomicNum() in (7, 8, 16, 34, 52, 9, 17, 35, 53) for n in a.GetNeighbors())
            for a in mol.GetAtoms()) or any(
                a.GetAtomicNum() in (16, 34, 52) and a.GetTotalValence() > 2 and a.GetDegree() < 5
                and any(b.GetBondTypeAsDouble() == 2 for b in a.GetBonds())
                for a in mol.GetAtoms()) else []
    if top[0] not in (ACID, AMIDE, NITRILE, ALDEHYDE, KETONE, OL, AMINE):
        return None
    senior = [g for g in groups if g.rank == top]
    if len({g.word for g in senior}) != 1 or any(
            not g.word or mol.GetAtomWithIdx(g.site).GetAtomicNum() != 6 for g in senior) and \
            top[0] not in (ACID, AMIDE, NITRILE, ALDEHYDE):
        return None
    if any(not g.word or g.word.startswith('carbo') and g.word not in _TERMINAL for g in senior):
        return None
    return senior


def _chalcogen_acyl(mol, carbon):
    """C(=O)-O-S, C(=O)-S-Se: an acyl group on a mixed chalcogen chain is a pseudoketone."""
    for link in mol.GetAtomWithIdx(carbon).GetNeighbors():
        if link.GetAtomicNum() in (8, 16, 34, 52) and link.GetDegree() == 2 and any(
                n.GetAtomicNum() in (8, 16, 34, 52) and n.GetAtomicNum() != link.GetAtomicNum()
                and n.GetDegree() == 2 for n in link.GetNeighbors()):
            return True
    return False


def _paths(mol, group_atoms, cations):
    allowed = {a.GetIdx() for a in mol.GetAtoms() if not a.IsInRing() and a.GetAtomicNum() in (6, *_A)
               and (a.GetIdx() not in group_atoms or a.GetAtomicNum() == 6)
               and not (a.GetFormalCharge() and a.GetAtomicNum() == 7)}
    near = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                if n.GetIdx() in allowed and (_order(mol, i, n.GetIdx()) == 1 or n.GetAtomicNum() == 6
                                              and mol.GetAtomWithIdx(i).GetAtomicNum() == 6)]
            for i in allowed}
    if sum(len(v) > 2 for v in near.values()) > 12:
        return
    count = 0
    for start in sorted(allowed):
        if mol.GetAtomWithIdx(start).GetAtomicNum() not in _ENDS:
            continue
        stack = [(start,)]
        while stack:
            path = stack.pop()
            onward = [n for n in near[path[-1]] if n not in path]
            stack.extend(path + (n,) for n in onward)
            if len(path) > 6 and mol.GetAtomWithIdx(path[-1]).GetAtomicNum() in _ENDS:
                count += 1
                if count > 4000:
                    return
                yield path


def _units(mol, path):
    """P-51.4.1.1: heterounits, a homogeneous or alternating run being one."""
    numbers, total, k = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path], 0, 0
    # A sulfinyl or thiosulfinyl atom belongs to an acid, not to a run of hydride atoms.
    numbers = [-n if n in (16, 34, 52) and any(b.GetBondTypeAsDouble() == 2 for b in mol.GetAtomWithIdx(i).GetBonds())
               else n for n, i in zip(numbers, path)]
    while k < len(numbers):
        if numbers[k] == 6:
            k += 1
            continue
        end = k + 1
        if numbers[k] < 0:
            total, k = total + 1, end
            continue
        while end < len(numbers) and numbers[end] == numbers[k]:
            end += 1
        if end == k + 1:
            while (end + 1 < len(numbers) and numbers[end + 1] == numbers[k]
                   and numbers[end] in _RANK and _RANK.index(numbers[end]) < _RANK.index(numbers[k])
                   and numbers[end] == numbers[k + 1]):
                end += 2
        total += 1
        k = end
    return total


def _replacement_prefix(mol, Chem, root, host):
    """(name, atoms) of a branch that is itself an 'a' chain of four or more heterounits."""
    branch = frozenset(collect_subtree(mol, root, host))
    if sum(mol.GetAtomWithIdx(i).GetAtomicNum() in _A for i in branch) < 4:
        return None
    from .component_mapping import mapped_general_branch
    text, owned = mapped_general_branch(mol, Chem, root, host)
    return (text, branch) if text and ' ' not in text and frozenset(owned) == branch else None


def _render(mol, Chem, path, groups, cations):
    if len(path) not in ROOTS:
        return None
    locants = {atom: k for k, atom in enumerate(path, 1)}
    owned = set(path) | {i for g in groups for i in g.atoms}
    count = len(groups)
    sites = sorted(locants[g.site] for g in groups)
    word = groups[0].word if groups else ''
    if word in _TERMINAL:
        ends = [locants[i] for g in groups for i in g.atoms if i in locants]
        sites, word = sorted(ends), _TERMINAL[word]
        if any(k not in (1, len(path)) for k in sites):
            return None
    names = {}
    for g in groups:
        # A terminal suffix carries the locant of its own carbon atom at the chain end.
        place = next((locants[i] for i in g.atoms if i in locants), locants[g.site]) if (
            g.word in _TERMINAL) else locants[g.site]
        for i in g.nitrogens:
            names[i] = 'N' if count == 1 else f'N^{place}'
    prefixes = []
    for i in sorted(owned):
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j in owned or n.GetAtomicNum() == 1:
                continue
            where = str(locants[i]) if i in locants else names.get(i)
            row = branch_prefix(mol, Chem, j, i) or _replacement_prefix(mol, Chem, j, i)
            if row is None or where is None or set(collect_subtree(mol, j, i)) & owned:
                return None
            prefixes.append((where, row[0]))
    terms, places, ranked, raised = [], [], [], []
    for number, term in _A.items():
        where = []
        for i in path:
            atom = mol.GetAtomWithIdx(i)
            if atom.GetAtomicNum() != number:
                continue
            valence = atom.GetTotalValence() - atom.GetFormalCharge()
            where.append(f'{locants[i]}lambda{valence}' if valence != _BONDS[number]
                         else str(locants[i]))
            places.append(locants[i])
            if valence != _BONDS[number]:
                raised.append((locants[i], -valence))
            ranked.append((_RANK.index(number), locants[i]))
        if where:
            if len(where) > 1 and len(where) not in MULT:
                return None
            terms.append(','.join(where) + '-' + (MULT[len(where)] if len(where) > 1 else '') + term)
    name, bonds = '-'.join(terms) + ROOTS[len(path)] + 'an', []
    for kind, term in ((2, 'en'), (3, 'yn')):
        where = [k for k, pair in enumerate(zip(path, path[1:]), 1) if _order(mol, *pair) == kind]
        if where:
            bonds += where
            term = f'-{",".join(map(str, where))}-{MULT[len(where)] if len(where) > 1 else ""}{term}'
            stem = name if name[-2:] in ('en', 'yn') else name[:-2]
            name = stem + ('a' if len(where) > 1 and stem == name[:-2] else '') + term
    if not groups:
        name += 'e'
    else:
        multiplier = MULT[count] if count > 1 else ''
        if multiplier.endswith('a') and word[0] in 'ao':
            multiplier = multiplier[:-1]
        suffix = multiplier + word
        name += ('' if elides_terminal_e(suffix) else 'e') + f'-{",".join(map(str, sites))}-{suffix}'
    text = format_prefixes(prefixes, hierarchical_enclosures=True) + '-' if prefixes else ''
    numbered = sorted((int(w) for w, _ in prefixes if w.isdigit()))
    cited = [(int(w) if w.isdigit() else 0) for w, t in sorted(
        prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), p[0]))]
    raised = [k for k, _ in sorted(raised)], [k for _, k in sorted((v, k) for k, v in raised)]
    return ((sorted(places), sorted(ranked), raised, sites, sorted(bonds), -len(prefixes),
             numbered, cited), text + name)
