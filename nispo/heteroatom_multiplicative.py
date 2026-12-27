"""Multiplicative names around heteroatom linkers (P-15.3, P-51.3).

Identical parents joined by a symmetrical group that holds a rarer element, a
nitrogen chain or a chalcogen chain: 4,4'-boranetriyltrianiline,
4,4'-(methylgermanediyl)dibutanamide, (thiophene-2,5-diyl)bis(phosphane).
The linking group is read from its central part outward. Everything that is
not equivalent by symmetry is left to the substitutive names.
"""
from __future__ import annotations

import re
from itertools import combinations

from .bluebook_ionic_acid_methods import _out, _plain
from .branch_rules import collect_subtree
from .configuration_census import configuration_cited
from .constants import MULT, ROOTS
from .formatting import elides_terminal_e, enclose_name_unit, format_prefixes, prefix_alphabetization_key
from .heteroatom_hydrides import (
    ACID, ALDEHYDE, AMIDE, AMINE, HYDRAZIDE, KETONE, NITRILE, OL, SULFINIC, SULFONIC, _ALLOWED,
    _CHALCOGENS, _ORDER, _STEM, _VALENCE, Group, _all_groups, _carbonyls, _foreign_acid, _order,
    _parent_word,
)
from .heteroatom_prefixes import branch_prefix, is_nitro, joined

RULE = 'P-15.3/P-51.3'
_FREE = {1: 'yl', 2: 'diyl', 3: 'triyl', 4: 'tetrayl', 5: 'pentayl', 6: 'hexayl'}
_BIS = {2: 'bis', 3: 'tris', 4: 'tetrakis', 5: 'pentakis', 6: 'hexakis'}
_ONES = {8: 'one', 16: 'thione', 34: 'selone', 52: 'tellone'}
_OYL_INFIX = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_CHAIN_ENDING = {'carboxylic acid': 'oic acid', 'carboxamide': 'amide', 'carbonitrile': 'nitrile',
                 'carbaldehyde': 'al', 'carbohydrazide': 'ohydrazide'}
_BENZENE = {'carboxylic acid': 'benzoic acid', 'carboxamide': 'benzamide',
            'carbonitrile': 'benzonitrile', 'carbaldehyde': 'benzaldehyde', 'ol': 'phenol',
            'amine': 'aniline', 'carbohydrazide': 'benzohydrazide'}


class _Declined(Exception):
    pass


def may_apply(mol, numbers):
    """Two like parents need a linking group with an unusual part."""
    if numbers.keys() - {1, 6, 7, 8, 9, 16, 17, 35, 53}:
        return True
    return any(b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum()
               and b.GetBeginAtom().GetAtomicNum() in (7, 16) and not b.IsInRing()
               for b in mol.GetBonds())


def multiplicative_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED):
        return None
    try:
        ranks = tuple(Chem.CanonicalRankAtoms(mol, breakTies=False))
        groups = _with_ketones(mol, _all_groups(mol))
        cores = _acid_units(mol, groups)
        if cores:
            unit = _acid_unit_name(mol, Chem, *cores[0])
            return _join(mol, Chem, cores, unit) if unit else None
        if groups:
            cores = _suffix_units(mol, groups)
        else:
            cores = _hydride_units(mol, ranks)
        if not cores:
            return None
        return _join(mol, Chem, cores)
    except (_Declined, KeyError, IndexError):
        return None


def linked_oxyamine_decision(mol, Chem):
    """P-62.2.4, P-68.3.1.1: R2N-O-B...B-O-NR2 has two amines, which an 'a' chain would hide."""
    if not _plain(mol, Chem, _ALLOWED):
        return None
    try:
        cores = _oxyamine_units(mol, _all_groups(mol))
        unit = _amine_unit_name(mol, Chem, cores[0][0]) if cores else ''
        return _join(mol, Chem, cores, unit, 'N') if unit else None
    except (_Declined, KeyError, IndexError):
        return None


# ---------------------------------------------------------------- parents


def _acid_units(mol, groups):
    """Equal boronic, phosphonic, arsonous ... acid groups on one linker."""
    if any(g.rank[0] <= SULFINIC for g in groups):
        return None
    cores = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in (5, 15, 33, 51) or atom.IsInRing():
            continue
        ends = [n for n in atom.GetNeighbors() if n.GetDegree() == 1]
        if atom.GetTotalValence() == 3 and all(
                n.GetAtomicNum() == 6 for n in atom.GetNeighbors()):
            continue                    # a linking phosphanetriyl or boranetriyl group
        free = [n for n in ends if n.GetAtomicNum() == 8 and n.GetTotalNumHs()]
        if len(ends) != atom.GetDegree() - 1 or not free or any(
                n.GetAtomicNum() != 8 for n in ends):
            return None
        if any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors() if n.GetDegree() > 1):
            return None
        core = frozenset({atom.GetIdx(), *(n.GetIdx() for n in ends)})
        kind = (atom.GetAtomicNum(), atom.GetTotalValence(), atom.GetTotalNumHs(), len(free))
        cores.setdefault(kind, []).append((core, []))
    return next(iter(cores.values())) if len(cores) == 1 and len(next(iter(cores.values()))) > 1 \
        and not _foreign_acid(mol, {i for c, _ in next(iter(cores.values())) for i in c}) else None


def _acid_unit_name(mol, Chem, core, _groups):
    from .centre_operations import _engine_name
    part = Chem.RWMol(mol)
    for atom in part.GetAtoms():
        if atom.GetIdx() in core and atom.GetDegree() > 1:
            atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
            atom.SetNoImplicit(True)
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in core), reverse=True):
        part.RemoveAtom(i)
    unit = part.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        return ''
    name = _engine_name(unit)
    return name if name.endswith(' acid') else ''


def _oxyamine_units(mol, groups):
    """Equal R2N- groups on the oxygen atoms of one linker, with no other amine or senior group."""
    if len(groups) < 2 or any(g.rank[0] != AMINE for g in groups):
        return None
    nitrogens = {i for g in groups for i in g.nitrogens}
    cores = []
    for i in sorted(nitrogens):
        atom = mol.GetAtomWithIdx(i)
        oxygens = [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 8]
        if len(oxygens) != 1 or atom.IsInRing() or any(
                n.GetAtomicNum() not in (6, 8) for n in atom.GetNeighbors()):
            return None
        core = frozenset(collect_subtree(mol, i, oxygens[0]))
        if len(core & nitrogens) != 1 or core == {i}:
            return None
        cores.append((core, []))
    return cores if len(cores) > 1 else None


def _amine_unit_name(mol, Chem, core):
    from .modified_acid_prefixes import _named
    name = _named(Chem.MolFragmentToSmiles(mol, sorted(core)))
    return name if name.endswith(('amine', 'aniline')) and 'diamine' not in name else ''


def _suffix_units(mol, groups):
    """[(core atoms, suffix groups)] of the parents that carry the senior class."""
    top = min(g.rank for g in groups)
    senior = [g for g in groups if g.rank == top]
    if len(senior) < 2 or top[0] not in (ACID, SULFONIC, AMIDE, HYDRAZIDE, NITRILE, ALDEHYDE, KETONE, OL, AMINE) or (
            top[0] == KETONE and _carbonyls(mol, {i for g in groups for i in (g.site, *g.atoms)})):
        return None
    if not _supported(mol, senior, top):
        return None
    units = {}
    for g in senior:
        units.setdefault(_carbon_core(mol, g), []).append(g)
    return list(units.items()) if len(units) > 1 else None


def _carbon_core(mol, group):
    """Ring system or carbon chain that carries the group."""
    site = mol.GetAtomWithIdx(group.site)
    seen, stack = {group.site}, [group.site]
    while stack:
        atom = mol.GetAtomWithIdx(stack.pop())
        for bond in atom.GetBonds():
            n = bond.GetOtherAtom(atom)
            i = n.GetIdx()
            if i in seen or bond.IsInRing() != site.IsInRing() or n.IsInRing() != site.IsInRing():
                continue
            if not site.IsInRing() and n.GetAtomicNum() != 6:
                continue
            seen.add(i)
            stack.append(i)
    return frozenset(seen)


@configuration_cited
def single_parent_decision(mol, Chem):
    """One carbon chain or ring that carries the senior suffixes, with
    substituent prefixes that hold rarer elements: (silolan-3-yl)acetic acid."""
    if not _plain(mol, Chem, _ALLOWED, (-1, 0, 1), configured=True) or any(
            a.GetFormalCharge() and not any(is_nitro(mol, n) for n in (a, *a.GetNeighbors()))
            for a in mol.GetAtoms()):
        return None
    groups = _with_ketones(mol, _formamides(mol, _all_groups(mol)))
    top = min((g.rank for g in groups), default=None)
    if top is None or top[0] not in (ACID, AMIDE, HYDRAZIDE, NITRILE, ALDEHYDE, KETONE, OL, AMINE):
        return None
    senior = [g for g in groups if g.rank == top]
    if not _supported(mol, senior, top, len(senior) == 1) or top[0] == KETONE and _carbonyls(
            mol, {i for g in groups for i in (g.site, *g.atoms)}):
        return None
    try:
        cores = {}
        for g in senior:
            cores.setdefault(_carbon_core(mol, g), []).append(g)

        def standing(core):         # P-44.1.1, P-44.1.2.2, P-44.3
            ring = mol.GetAtomWithIdx(next(iter(core))).IsInRing()
            return -len(cores[core]), not ring, -len(core)
        ranked = sorted(cores, key=lambda c: (standing(c), sorted(c)))
        if len(ranked) > 1 and standing(ranked[0]) == standing(ranked[1]):
            return None
        core = ranked[0]
        senior = cores[core]
        own = set(core).union(*(g.atoms for g in senior))
        pendants = [(i, n.GetIdx()) for i in core for n in mol.GetAtomWithIdx(i).GetNeighbors()
                    if n.GetIdx() not in own and n.GetAtomicNum() > 1]
        if len(senior) == 1:
            pendants += _on_amide(mol, senior[0])
        sides = [set(collect_subtree(mol, j, i)) for i, j in pendants]
        if any(side & own for side in sides) or sum(map(len, sides)) + len(own) != mol.GetNumHeavyAtoms():
            return None
        _, name, _, _ = _unit_name(mol, Chem, core, senior, None, pendants)
    except (_Declined, KeyError, IndexError):
        return None
    return _out(mol, name, [senior[0].site], 'P-44.1.1/P-65')


def _pseudo(mol, carbon, atom):
    """A bond that makes no acid, ester or amide with the carbonyl group."""
    number, i = atom.GetAtomicNum(), atom.GetIdx()
    if number == 7 and not atom.IsInRing() and (is_nitro(mol, atom) or atom.GetDegree() == 2 and any(
            n.GetAtomicNum() == 8 and _order(mol, i, n.GetIdx()) == 2 for n in atom.GetNeighbors())):
        return True                 # nitro and nitroso are prefixes only (P-61.5.1)
    if atom.IsInRing() or atom.GetFormalCharge():
        return False
    beyond = [n for n in atom.GetNeighbors() if n.GetIdx() != carbon.GetIdx()]
    if number in (14, 32, 50, 82):
        return True
    if number == 7:
        return len(beyond) == 1 and beyond[0].GetAtomicNum() == 7 and _order(mol, i, beyond[0].GetIdx()) == 2
    # P-65.3 names C-X-X-H and C-X-X-C groups as peroxy acids and esters.
    return number in _CHALCOGENS and len(beyond) == 1 and beyond[0].GetAtomicNum() in (8, *_CHALCOGENS) and any(
        n.GetAtomicNum() in _CHALCOGENS and n.GetIdx() != i for n in beyond[0].GetNeighbors()) and not any(
        b.GetBondTypeAsDouble() == 2 for b in beyond[0].GetBonds())


def _with_ketones(mol, groups):
    ones = _ketones(mol)
    sites = {g.site for g in ones}
    return [g for g in groups if not sites & g.atoms] + ones


def has_pseudoketone(mol):
    return any(n.GetAtomicNum() != 6 and n.GetIdx() not in g.atoms
               for g in _ketones(mol) for n in mol.GetAtomWithIdx(g.site).GetNeighbors())


def _ketones(mol):
    """Acyclic ketones, thiones and selones, and the pseudoketones whose carbonyl
    group is bonded to a hydride chain of a noncarbon element (P-64.3)."""
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3:
            continue
        near = atom.GetNeighbors()
        double = [n for n in near if n.GetAtomicNum() in _ONES and n.GetDegree() == 1
                  and _order(mol, atom.GetIdx(), n.GetIdx()) == 2]
        if len(double) == 1 and all(n is double[0] or n.GetAtomicNum() == 6 or _pseudo(mol, atom, n)
                                    for n in near):
            word = _ONES[double[0].GetAtomicNum()]
            out.append(Group((KETONE, tuple(_ONES.values()).index(word)), word, atom.GetIdx(),
                             frozenset({double[0].GetIdx()})))
    return out


def _formamides(mol, groups):
    """The formyl group on a nitrogen atom outside a chain or ring is an amide."""
    out = []
    for g in groups:
        site = mol.GetAtomWithIdx(g.site)
        if g.word == 'carbaldehyde' and site.GetAtomicNum() == 7 and not site.IsInRing() and all(
                n.GetAtomicNum() != 7 for n in site.GetNeighbors()):
            carbon = next(i for i in g.atoms if mol.GetAtomWithIdx(i).GetAtomicNum() == 6)
            g = Group((AMIDE, 0), 'carboxamide', carbon, g.atoms | {g.site}, (g.site,))
        out.append(g)
    return out


def _on_amide(mol, group):
    """Bonds from the nitrogen atom of an amide group to its N-substituents."""
    if group.rank[0] != AMIDE or len(group.nitrogens) != 1:
        return []
    i = group.nitrogens[0]
    return [(i, n.GetIdx()) for n in mol.GetAtomWithIdx(i).GetNeighbors()
            if n.GetIdx() not in group.atoms and n.GetIdx() != group.site and n.GetAtomicNum() > 1]


def _joined_nitrogen(mol, group):
    """An acyclic amide nitrogen atom next to a rarer element."""
    return any(not mol.GetAtomWithIdx(i).IsInRing()
               and mol.GetAtomWithIdx(j).GetAtomicNum() not in (6, 7, 8, 16)
               for i, j in _on_amide(mol, group))


def _supported(mol, senior, top, lone=False):
    if any(not g.word or mol.GetAtomWithIdx(g.site).GetAtomicNum() != 6 for g in senior):
        return False
    taken = {i for g in senior for i in g.atoms}
    if top[0] > SULFINIC and _foreign_acid(mol, taken) or top[0] > KETONE and _carbonyls(mol, taken):
        return False
    # N-substituted suffixes have writers of their own.
    if lone and top[0] == AMIDE and not mol.GetAtomWithIdx(senior[0].nitrogens[0]).IsInRing() and any(
            mol.GetAtomWithIdx(j).GetAtomicNum() not in (6, 7, 8, 16)
            for _, j in _on_amide(mol, senior[0])):
        return True                 # N-(trimethylsilyl)acetamide
    if not lone and top[0] == AMIDE and all(_joined_nitrogen(mol, g) for g in senior):
        return True                 # N,N'-(dimethylsilanediyl)diacetamide
    return top[0] not in (AMIDE, HYDRAZIDE, AMINE) or not any(
        n.GetIdx() not in g.atoms and n.GetIdx() != g.site and n.GetAtomicNum() > 1
        for g in senior for i in g.nitrogens for n in mol.GetAtomWithIdx(i).GetNeighbors())


def _hydride_units(mol, ranks):
    if _carbonyls(mol, ()) or _foreign_acid(mol, ()):
        return None
    atoms = {}
    for atom in mol.GetAtoms():
        number, i = atom.GetAtomicNum(), atom.GetIdx()
        if number == 6 or number not in _STEM or atom.IsInRing():
            if atom.IsInRing() and number in _ORDER:
                atoms[i] = -_ORDER.index(number) - 1
            continue
        if number == 7 and not any(n.GetAtomicNum() == 7 for n in atom.GetNeighbors()):
            return None
        if atom.GetTotalValence() != _VALENCE[number]:
            return None
        atoms[i] = number
    if not atoms:
        return None
    best = min(-v - 1 if v < 0 else _ORDER.index(v) for v in atoms.values())
    number = _ORDER[best]
    if number in (8, 6) or any(v < 0 and -v - 1 == best for v in atoms.values()):
        return None
    own = {i for i, v in atoms.items() if v == number}
    cores = []
    while own:
        seen, stack = set(), [own.pop()]
        while stack:
            i = stack.pop()
            seen.add(i)
            stack += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in own]
            own.difference_update(stack)
        cores.append(frozenset(seen))
    longest = max(map(len, cores))
    kinds = {}
    for core in cores:
        if len(core) == longest:
            kinds.setdefault(tuple(sorted(ranks[i] for i in core)), []).append((core, []))
    found = [rows for rows in kinds.values() if len(rows) > 1]
    if number in _CHALCOGENS and longest < 3 or len(found) > 1:
        return None
    if not found:
        found = [[(core, []) for core in cores if len(core) == longest]]
    units = {i for core, _ in found[0] for i in core}
    if any(z.GetAtomicNum() in (7, 8, *_CHALCOGENS) and z.GetIdx() not in units
           and sum(n.GetIdx() in units for n in z.GetNeighbors()) > 1 for z in mol.GetAtoms()):
        return None                 # disiloxane, not oxybis(silane)
    return found[0] if len(found[0]) > 1 else None


# ---------------------------------------------------------------- joining


def _join(mol, Chem, cores, acid='', site=''):
    everything = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    owned = {i: k for k, (core, _) in enumerate(cores) for i in core}
    rows, inside, links = [], set(), []
    for core, groups in cores:
        own = set(core)
        for g in groups:
            own |= g.atoms
        link, pendants = None, []
        for i in [*core, *(k for g in groups if len(groups) == 1 and _joined_nitrogen(mol, g) for k in g.nitrogens)]:
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                j = n.GetIdx()
                if j in own or n.GetAtomicNum() == 1:
                    continue
                branch = set(collect_subtree(mol, j, i))
                if branch & core:
                    raise _Declined
                if any(b in owned for b in branch):
                    if link is not None:
                        raise _Declined
                    link = i, j
                else:
                    pendants.append((i, j))
                    inside |= branch
        if link is None:
            raise _Declined
        inside |= own
        links.append(link)
        rows.append((core, groups, link, pendants))
    plain_amine = bool(site and re.fullmatch(
        rf"aniline|(?:cyclo)?(?:{'|'.join(ROOTS.values())})an(?:-\d+-)?amine", acid))
    spelled = {(site, acid, False, plain_amine) if acid else _unit_name(mol, Chem, *row) for row in rows}
    if len(spelled) != 1:
        raise _Declined
    locant, unit, substituted, basic = spelled.pop()
    linker = everything - inside
    if any(j not in linker for _, j in links):
        raise _Declined
    try:
        text, plain = _linker(mol, Chem, linker, links, not site and not cores[0][1])
    except _Declined:
        if len(links) != 2 or not (acid or cores[0][1]) or not all(_unusual_atom(mol, i) for i, _ in links):
            raise
        from .multiplicative_units import joining_unit

        text, plain = joining_unit(mol, Chem, links), False     # P-15.3.1.2: rings in the arms
        if not text:
            raise
    count = len(rows)
    multiplier = MULT[count] if basic and not substituted else _BIS[count]
    if multiplier in _BIS.values():
        unit = f'({unit})' if '(' not in unit else enclose_name_unit(unit)
    elif '-' in unit or unit.endswith('al') and not unit.startswith('benz'):
        unit = f'({unit})'
    where = ','.join(locant + "'" * k for k in range(count)) + '-' if locant else ''
    name = where + (text if plain else enclose_name_unit(text)) + multiplier + unit
    return _out(mol, name, [rows[0][2][0]], RULE, 'multiplicative')


def _unit_name(mol, Chem, core, groups, link, pendants):
    """(locant of the link, parent name, substituted, takes di/tri)."""
    first = mol.GetAtomWithIdx(next(iter(core)))
    options = []
    if not groups:
        options = _hydride_options(mol, core)
    elif first.IsInRing():
        options = _ring_options(mol, core, groups)
    else:
        options = _chain_options(mol, core, groups)
    best = None
    for sites, locants, name, basic in options:
        prefixes = []
        for i, j in pendants:
            row = branch_prefix(mol, Chem, j, i)
            if row is None:
                raise _Declined
            prefixes.append((locants.get(i, 'N'), row[0]))
        site = [_place(locants.get(link[0], 'N'))] if link else []
        numbers = sorted(site + [_place(w) for w, _ in prefixes])
        key = (sites, numbers, site, sorted((prefix_alphabetization_key(t), _place(w)) for w, t in prefixes))
        if best is None or key < best[0]:
            best = key, locants, name, prefixes, basic
    if best is None:
        raise _Declined
    _, locants, name, prefixes, basic = best
    single = len(core) == 1 and all(w != 'N' for w, _ in prefixes)
    if link is None and not single:
        single = _one_place(mol, core, groups, name) and all(w != 'N' for w, _ in prefixes)
    # P-14.3.4.5: one group in every free position of a hydride unit needs no locants.
    full = (link is not None and not groups and len(core) > 1 and len({t for _, t in prefixes}) == 1
            and len(prefixes) > 1 and not any(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in core))
    text = ''
    if prefixes:
        text = format_prefixes(prefixes, omit_locants=single or full, separate_unlocanted=single,
                               hierarchical_enclosures=True)
        text += '-' if name[0].isdigit() else ''
    if link is None:
        if not prefixes and len(groups) == 1 and (first.IsInRing() or len(core) < 3):
            name = name.replace('-1-', '')      # P-14.3.4
        return '', text + name, bool(prefixes), basic
    return '' if single and not groups else locants.get(link[0], 'N'), text + name, bool(prefixes), basic


def _place(locant):
    return 0 if locant == 'N' else int(locant)          # P-14.4


def _one_place(mol, core, groups, name):
    """Acetic acid and its like: one carbon atom only can be substituted."""
    return name.startswith('acet') and len(groups) == 1 and 'hydrazide' not in name


def _hydride_options(mol, core):
    path = _path(mol, core)
    for oriented in (path, path[::-1]):
        word = _parent_word(mol, oriented)
        if word is None or word[2]:
            raise _Declined
        yield (), {i: str(k) for k, i in enumerate(oriented, 1)}, word[0] + 'e', word[0] == 'hydrazin'


def _path(mol, core):
    inside = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in core]
              for i in core}
    if len(core) == 1:
        return tuple(core)
    ends = sorted(i for i in core if len(inside[i]) == 1)
    if len(ends) != 2 or any(len(v) > 2 for v in inside.values()):
        raise _Declined
    path = [ends[0]]
    while len(path) < len(core):
        path.append(next(i for i in inside[path[-1]] if i not in path))
    return tuple(path)


def _suffixed(stem, sites, word):
    """cyclohexane-1-carboxylic acid, benzene-1,2-diol."""
    count = len(sites)
    multiplier = MULT[count] if count > 1 else ''
    if multiplier.endswith('a') and word[0] in 'ao':
        multiplier = multiplier[:-1]
    word = multiplier + word
    return f'{stem[:-1] if elides_terminal_e(word) else stem}-{",".join(map(str, sites))}-{word}'


def _ring_options(mol, core, groups):
    size = len(core)
    atoms = [mol.GetAtomWithIdx(i) for i in core]
    if any(a.GetAtomicNum() != 6 or sum(b.IsInRing() for b in a.GetBonds()) != 2 for a in atoms):
        raise _Declined
    benzene = size == 6 and all(a.GetIsAromatic() for a in atoms)
    if not benzene and any(b.IsInRing() and b.GetBondTypeAsDouble() != 1
                           for a in atoms for b in a.GetBonds()):
        raise _Declined
    word = groups[0].word
    if any(g.word != word for g in groups) or size not in ROOTS:
        raise _Declined
    start = groups[0].site
    cycle = [start]
    while len(cycle) < size:
        cycle.append(next(n.GetIdx() for n in mol.GetAtomWithIdx(cycle[-1]).GetNeighbors()
                          if n.GetIdx() in core and n.GetIdx() not in cycle))
    for shift in range(size):
        turned = cycle[shift:] + cycle[:shift]
        for sequence in (turned, turned[:1] + turned[:0:-1]):
            locants = {i: str(k) for k, i in enumerate(sequence, 1)}
            sites = sorted(int(locants[g.site]) for g in groups)
            if benzene and len(groups) == 1 and word in _BENZENE:
                name = _BENZENE[word]
            else:
                name = _suffixed('benzene' if benzene else f'cyclo{ROOTS[size]}ane', sites, word)
            yield sites, locants, name, True


def _chain_options(mol, core, groups):
    path = _path(mol, core | {i for g in groups for i in g.atoms
                              if g.word in _CHAIN_ENDING and mol.GetAtomWithIdx(i).GetAtomicNum() == 6})
    if len({g.word for g in groups}) != 1 or any(_order(mol, a, b) != 1 for a, b in zip(path, path[1:])):
        raise _Declined
    word, stem = groups[0].word, ROOTS[len(path)] + 'ane'
    for oriented in (path, path[::-1]):
        locants = {i: str(k) for k, i in enumerate(oriented, 1)}
        ending = _CHAIN_ENDING.get(word)
        if ending:
            if len(groups) > 1:
                if len(groups) != 2 or len(path) < 3 or any(
                        end not in g.atoms for end, g in zip(
                            (path[0], path[-1]), sorted(groups, key=lambda g: path[0] not in g.atoms))):
                    raise _Declined
                yield [], locants, f'{stem}di{ending}'.replace(
                    'diohydrazide', 'dihydrazide'), True
                continue
            if oriented[0] not in groups[0].atoms:
                continue
            name = 'acetic acid' if ending == 'oic acid' and len(path) == 2 else \
                'formamide' if stem == 'methane' and ending == 'amide' else \
                'aceto' + ending.lstrip('o') if len(path) == 2 and ending in (
                    'nitrile', 'ohydrazide') else 'acetamide' if len(path) == 2 and ending == 'amide' \
                else 'acetaldehyde' if len(path) == 2 else (
                    stem if ending[0] not in 'aeiou' else stem[:-1]) + ending
            yield [1], locants, name, True
        elif word.startswith('carbo'):
            raise _Declined
        else:
            sites = sorted(int(locants[g.site]) for g in groups)
            if len(path) == 1:
                if len(groups) > 1:
                    raise _Declined
                yield sites, locants, ('methan' if word[0] in 'aeiou' else 'methane') + word, True
            else:
                yield sites, locants, _suffixed(stem, sites, word), True


# ---------------------------------------------------------------- linking group


def _linker(mol, Chem, atoms, links, hydrides):
    """(name, can stand without enclosing marks) of the linking group."""
    ends = sorted({j for _, j in links})
    backbone = set(ends)
    for a, b in combinations(ends, 2):
        backbone |= set(Chem.GetShortestPath(mol, a, b))
    if not backbone <= atoms:
        raise _Declined
    pieces = _pieces(mol, backbone)
    where = {i: k for k, piece in enumerate(pieces) for i in piece}
    joints = {k: [] for k in range(len(pieces))}    # (atom inside, atom outside, piece or None)
    for i, j in links:
        joints[where[j]].append((j, i, None))
    for k, piece in enumerate(pieces):
        for i in piece:
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                other = where.get(n.GetIdx())
                if other is not None and other != k:
                    joints[k].append((i, n.GetIdx(), other))
    if hydrides and 2 + sum(mol.GetAtomWithIdx(min(p)).GetAtomicNum() != 6 for p in pieces) > 3 \
            and not any(mol.GetAtomWithIdx(min(p)).IsInRing() for p in pieces):
        raise _Declined             # P-51.4: four heterounits make an 'a' chain
    if not hydrides and not any(_unusual(mol, piece) for piece in pieces) and not any(
            _unusual_atom(mol, i) for i, _ in links):
        raise _Declined
    # The central part remains when the outer parts are peeled off together.
    left = set(joints)
    while len(left) > 1:
        outer = {k for k in left if sum(o in left for _, _, o in joints[k]) <= 1}
        if not outer or outer == left:
            raise _Declined
        left -= outer
    centre = left.pop()
    text, bare = _piece(mol, Chem, pieces[centre], joints[centre], True)
    if all(o is None for _, _, o in joints[centre]):
        return text, bare
    arms = {_arm(mol, Chem, pieces, joints, o, centre) if o is not None else None
            for _, _, o in joints[centre]}
    if len(arms) != 1 or None in arms:
        raise _Declined
    if not bare and not (text.endswith('phenylene') and text[0].isdigit() and text.count('-') == 1) and ('(' in text or not text[0].isalpha()
                                                        or '-' not in text):
        text = enclose_name_unit(text)
    arm = arms.pop()
    if arm[0] == '(' and arm.find(')') == len(arm) - 1:
        return text + MULT[len(joints[centre])] + arm, False
    marked = f'({arm})' if '(' not in arm else enclose_name_unit(arm)
    return text + _BIS[len(joints[centre])] + marked, False


def _arm(mol, Chem, pieces, joints, k, origin):
    text, bare = _piece(mol, Chem, pieces[k], joints[k], False)
    if not bare:
        text = enclose_name_unit(text)
    onward = [o for _, _, o in joints[k] if o != origin]
    if all(o is None for o in onward):
        return text
    if len(onward) != 1:
        raise _Declined
    return text + _arm(mol, Chem, pieces, joints, onward[0], k)


def _unusual_atom(mol, i):
    return mol.GetAtomWithIdx(i).GetAtomicNum() not in (6, 7, 8, 16)


def _unusual(mol, piece):
    return any(_unusual_atom(mol, i) for i in piece) or len(piece) > 1 and all(
        mol.GetAtomWithIdx(i).GetAtomicNum() in (7, 16) and not mol.GetAtomWithIdx(i).IsInRing()
        for i in piece)


def _pieces(mol, backbone):
    left, out = set(backbone), []

    def grow(start, accept):
        seen, stack = {start}, [start]
        while stack:
            atom = mol.GetAtomWithIdx(stack.pop())
            for bond in atom.GetBonds():
                n = bond.GetOtherAtom(atom)
                if n.GetIdx() not in seen and accept(atom, bond, n):
                    seen.add(n.GetIdx())
                    stack.append(n.GetIdx())
        return seen
    while left:
        start = min(left)
        atom = mol.GetAtomWithIdx(start)
        if atom.IsInRing():
            piece = grow(start, lambda a, b, n: b.IsInRing())
        elif atom.GetAtomicNum() == 6:
            piece = grow(start, lambda a, b, n: n.GetIdx() in backbone and n.GetAtomicNum() == 6
                         and not n.IsInRing())
        else:
            piece = grow(start, lambda a, b, n: n.GetIdx() in backbone and n.GetAtomicNum() != 6
                         and not n.IsInRing())
            if len(piece) > 1 and not _alternating(mol, piece):
                number = atom.GetAtomicNum()
                piece = grow(start, lambda a, b, n: n.GetIdx() in backbone
                             and n.GetAtomicNum() == number and not n.IsInRing())
        if piece - left and not atom.IsInRing():
            raise _Declined
        left -= piece
        out.append(frozenset(piece))
    return out


def _alternating(mol, piece):
    """X-O-X, X-O-X-O-X ... with the heavier element at both ends (P-21.2.3.1)."""
    try:
        path = _path(mol, piece)
    except _Declined:
        return False
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    a, b = numbers[0], numbers[1]
    return (len(path) % 2 == 1 and a != b and b in _CHALCOGENS and a != 7
            and not (a in _CHALCOGENS and b >= a)
            and all(z == (b if k % 2 else a) for k, z in enumerate(numbers)))


def _piece(mol, Chem, piece, joints, central):
    first = mol.GetAtomWithIdx(next(iter(piece)))
    orders = {_order(mol, a, b) for a, b, _ in joints}
    if first.IsInRing():
        if orders != {1}:
            raise _Declined
        return _ring_piece(mol, Chem, piece, joints, central)
    pendants = []
    outside = {b for _, b, _ in joints}
    for i in piece:
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j not in piece and j not in outside and n.GetAtomicNum() > 1:
                pendants.append((i, j))
    if first.GetAtomicNum() == 6:
        return _carbon_piece(mol, Chem, piece, joints, pendants, orders, central)
    if len(piece) == 1:
        if orders != {1}:
            raise _Declined
        return _atom_piece(mol, Chem, first, len(joints), pendants)
    return _hydride_piece(mol, Chem, piece, joints, pendants, orders)


def _ring_piece(mol, Chem, piece, joints, central):
    from .heteroelement_rings import _RingNamer
    if not central:
        raise _Declined
    outside = {b for _, b, _ in joints}
    rows, texts = [], {}
    for i in piece:
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j not in piece and n.GetAtomicNum() > 1 and j not in outside:
                row = branch_prefix(mol, Chem, j, i)
                if row is None or _order(mol, i, j) != 1:
                    raise _Declined
                texts.setdefault(i, []).append(row[0])
    for s in _RingNamer(mol, Chem).ring_skeletons(frozenset(piece), None):
        if s.hydro or s.added or s.indicated or s.unsaturated:
            continue
        where = [s.locants[a] for a, _, _ in joints]
        prefixes = [(s.locants[i], t) for i, row in texts.items() for t in row]
        if all(w.isdigit() for w in (*where, *(w for w, _ in prefixes))):
            rows.append((sorted(map(int, where)), sorted(int(w) for w, _ in prefixes),
                         sorted((t, int(w)) for w, t in prefixes), s.name))
    if not rows:
        raise _Declined
    where, _, prefixes, name = min(rows)
    text = ','.join(map(str, where))
    front = format_prefixes([(str(w), t) for t, w in prefixes],
                            hierarchical_enclosures=True) if prefixes else ''
    if name == 'benzene' and len(where) == 2:
        return (front + '-' if front else '') + text + '-phenylene', False
    front += '-' if front and name[0].isdigit() else ''
    return f'{front}{name}-{text}-{_FREE[len(where)]}', False


def _carbon_piece(mol, Chem, piece, joints, pendants, orders, central):
    size, count = len(piece), len(joints)
    if orders != {1}:
        raise _Declined
    if size == 1 and len(pendants) == 1 and mol.GetAtomWithIdx(pendants[0][1]).GetAtomicNum() == 8 \
            and _order(mol, *pendants[0]) == 2:
        return 'carbonyl', True
    outside = {b for _, b, _ in joints}
    best = None
    for path in _carbon_chains(mol, piece, outside) if central else (_path(mol, piece),):
        prefixes = []
        for k, i in enumerate(path, 1):
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                j = n.GetIdx()
                if j in path or j in outside or n.GetAtomicNum() == 1:
                    continue
                row = branch_prefix(mol, Chem, j, i)
                if row is None:
                    raise _Declined
                prefixes.append((str(k), row[0]))
        if any(_order(mol, x, y) != 1 for x, y in zip(path, path[1:])):
            raise _Declined
        where = sorted(path.index(a) + 1 for a, _, _ in joints)
        key = (-len(path), where, -len(prefixes), sorted(int(w) for w, _ in prefixes),
               sorted((t, int(w)) for w, t in prefixes))
        if best is None or key < best[0]:
            best = key, where, prefixes, len(path)
    _, where, prefixes, size = best
    if not central and (prefixes or where != [1, size]):
        raise _Declined
    if size == 1:
        text = joined([t for _, t in prefixes]) if prefixes else ''
        return text + ('methylene' if count == 2 else 'methane' + _FREE[count]), not text
    if not central:
        where = where[::-1]         # P-15.3.1.2.1.2: the end towards the parent is 1
    text = format_prefixes(prefixes, hierarchical_enclosures=True) if prefixes else ''
    return f'{text}{ROOTS[size]}ane-{",".join(map(str, where))}-{_FREE[count]}', False


def alkyl_prefix(mol, Chem, root, host):
    """A substituted alkyl group with elements the general writers lack (P-46)."""
    owned = collect_subtree(mol, root, host)
    if any(mol.GetAtomWithIdx(i).GetIsotope() or int(mol.GetAtomWithIdx(i).GetChiralTag())
           or mol.GetAtomWithIdx(i).GetFormalCharge() for i in owned):
        return ''
    try:
        text, _ = _carbon_piece(mol, Chem, frozenset({root}), [(root, host, None)], [],
                                {_order(mol, root, host)}, True)
    except _Declined:
        return ''
    return re.sub(r'ane-1-yl$', 'yl', text.replace('methaneyl', 'methyl')).replace('ane-', 'an-')


def _carbon_chains(mol, piece, outside):
    """Unbranched carbon chains that hold every atom of ``piece``."""
    def onward(i, path):
        return [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                if n.GetAtomicNum() == 6 and not n.IsInRing() and n.GetIdx() not in path
                and n.GetIdx() not in outside and _order(mol, i, n.GetIdx()) == 1
                and not any(_order(mol, n.GetIdx(), m.GetIdx()) == 3 for m in n.GetNeighbors())]
    found, stack = [], [_path(mol, piece), _path(mol, piece)[::-1]]
    while stack:
        path = stack.pop()
        found.append(path)
        stack.extend(path + (n,) for n in onward(path[-1], path))
        if len(found) > 500:
            raise _Declined
    whole = []
    for path in found:
        # Extend the other end as well.
        stack = [path[::-1]]
        while stack:
            other = stack.pop()
            whole.append(other)
            whole.append(other[::-1])
            stack.extend(other + (n,) for n in onward(other[-1], other))
            if len(whole) > 2000:
                raise _Declined
    return whole


def _atom_piece(mol, Chem, atom, count, pendants):
    number, i = atom.GetAtomicNum(), atom.GetIdx()
    doubles = [j for _, j in pendants if _order(mol, i, j) != 1]
    singles = [j for _, j in pendants if j not in doubles]
    texts = []
    for j in singles:
        row = branch_prefix(mol, Chem, j, i)
        if row is None:
            raise _Declined
        texts.append(row[0])
    text = joined(texts) if texts else ''
    if doubles:
        elements = [mol.GetAtomWithIdx(j).GetAtomicNum() for j in doubles]
        if any(_order(mol, i, j) != 2 for j in doubles):
            raise _Declined
        if number in (15, 33, 51) and len(doubles) == 1 and elements[0] in _OYL_INFIX and atom.GetTotalValence() == 5:
            if atom.GetTotalNumHs():
                raise _Declined
            stem = {15: 'phosphor', 33: 'arsor', 51: 'stibor'}[number]      # P-67.1.4.1.1.4
            return f'{text}{stem}o{_OYL_INFIX[elements[0]]}yl', not text
        if any(z != 8 for z in elements):
            raise _Declined
        if number == 16 and count == 2 and not singles and atom.GetTotalValence() == 2 + 2 * len(doubles):
            return ('sulfinyl' if len(doubles) == 1 else 'sulfonyl'), True
        if number in (15, 33, 51) and len(doubles) == 1 and atom.GetTotalValence() == 5:
            stem = {15: 'phosph', 33: 'ars', 51: 'stib'}[number]
            hydrogens = atom.GetTotalNumHs()
            if hydrogens:
                if hydrogens != 1 or count != 2:
                    raise _Declined
                return stem + 'onoyl', True
            return text + stem + 'oryl', not text
        raise _Declined
    if atom.GetTotalValence() != _VALENCE[number]:
        raise _Declined
    if number == 8:
        return 'oxy', True
    if number == 7 and count == 3:
        return 'nitrilo', True
    return f'{text}{_STEM[number]}e{_FREE[count]}', not text


def centre_word(mol, Chem, cuts):
    """One multivalent centre between (outer atom, centre) bonds, dibutylstannanediyl, or ''."""
    atom = mol.GetAtomWithIdx(cuts[0][1])
    outer = {o for o, _i in cuts}
    pendants = [(atom.GetIdx(), n.GetIdx()) for n in atom.GetNeighbors() if n.GetIdx() not in outer]
    try:
        return _atom_piece(mol, Chem, atom, len(cuts), pendants)[0]
    except (_Declined, KeyError):
        return ''


def _hydride_piece(mol, Chem, piece, joints, pendants, orders):
    path = _path(mol, piece)
    if any(mol.GetAtomWithIdx(i).GetTotalValence() != _VALENCE[mol.GetAtomWithIdx(i).GetAtomicNum()]
           for i in path) or len(orders) != 1:
        raise _Declined
    if mol.GetAtomWithIdx(path[0]).GetAtomicNum() == 8:
        raise _Declined
    rows = []
    for oriented in (path, path[::-1]):
        word = _parent_word(mol, oriented)
        if word is None:
            raise _Declined
        place = {i: k for k, i in enumerate(oriented, 1)}
        prefixes = []
        for i, j in pendants:
            row = branch_prefix(mol, Chem, j, i)
            if row is None:
                raise _Declined
            prefixes.append((str(place[i]), row[0]))
        rows.append((sorted(place[a] for a, _, _ in joints), sorted(prefixes), word))
    where, prefixes, word = min(rows)
    size = len(path)
    if where != [1, size] and len(where) == 2:
        raise _Declined
    ending = _FREE[len(where)]
    if orders == {2}:
        if len(where) != 2 or size != 2 or prefixes:
            raise _Declined
        ending = 'diylidene'
    elif orders != {1}:
        raise _Declined
    number = mol.GetAtomWithIdx(path[0]).GetAtomicNum()
    if number in _CHALCOGENS or orders == {2} or size == 2 and word[2] and not prefixes:
        return word[0] + 'e' + ending, True
    text = format_prefixes(prefixes, hierarchical_enclosures=True) if prefixes else ''
    return f'{text}{word[0]}e-{",".join(map(str, where))}-{ending}', False
