"""Heteroatom hydride chains as parents of characteristic groups (P-68).

Boranes, silanes and their group 14 analogues, hydrazine, diazene and longer
nitrogen chains, polychalcogen chains and the alternating oxanes carry the
suffixes that P-41 ranks highest: silanediamine, hydrazine-1-carboxamide,
digermane-1,2-diol, triazane-1-carbonitrile, 1-methylsilanediamine. The senior
group of the whole molecule must sit on the hydride; otherwise ``None``.
"""
from __future__ import annotations

from dataclasses import dataclass

from .bluebook_ionic_acid_methods import _out, _plain
from .branch_rules import collect_subtree
from .constants import MULT
from .configuration_census import configuration_cited
from .formatting import elides_terminal_e, format_prefixes, prefix_alphabetization_key
from .heteroatom_prefixes import branch_prefix, is_nitro

RULE = 'P-41/P-44.1.1/P-68'
_VALENCE = {5: 3, 6: 4, 7: 3, 8: 2, 14: 4, 15: 3, 16: 2, 32: 4, 33: 3, 34: 2, 50: 4, 51: 3,
            52: 2, 82: 4, 83: 3}
_STEM = {5: 'boran', 7: 'azan', 14: 'silan', 15: 'phosphan', 16: 'sulfan', 32: 'german',
         33: 'arsan', 34: 'selan', 50: 'stannan', 51: 'stiban', 52: 'tellan', 82: 'plumban',
         83: 'bismuthan'}
# P-44.1.2: seniority of the parent hydrides.
_ORDER = (7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 8, 16, 34, 52, 6)
_CHALCOGENS = (8, 16, 34, 52)
_THIO = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_SYMBOL = {8: 'O', 16: 'S', 34: 'Se', 52: 'Te'}
_ALLOWED = frozenset({1, 9, 17, 35, 53, *_VALENCE})
# P-41 classes used here; lower is senior.
(ACID, SULFONIC, SULFINIC, ESTER, AMIDE, HYDRAZIDE, NITRILE, ALDEHYDE, KETONE, OL, PEROXOL,
 AMINE, IMINE, NONE) = range(14)


@dataclass(frozen=True)
class Group:
    """A characteristic group on ``site`` and the word that cites it."""
    rank: tuple
    word: str
    site: int
    atoms: frozenset
    nitrogens: tuple = ()           # atoms with the locants N and N'


def _order(mol, a, b):
    bond = mol.GetBondBetweenAtoms(a, b)
    return bond.GetBondTypeAsDouble() if bond is not None else 0


def group_at(mol, site, n):
    """The suffix group reached from ``site`` through its neighbour ``n``."""
    atom, host = mol.GetAtomWithIdx(n), mol.GetAtomWithIdx(site)
    number, order = atom.GetAtomicNum(), _order(mol, site, n)
    if atom.IsInRing() or atom.GetFormalCharge():
        return None
    kids = [k for k in atom.GetNeighbors() if k.GetIdx() != site]
    if order == 2 and number == 7 and host.GetAtomicNum() != 7 and (
            not kids or kids[0].GetAtomicNum() == 6):
        return Group((IMINE, 0), 'imine', site, frozenset({n}), (n,))
    if host.GetAtomicNum() == 8 or host.GetAtomicNum() == 7 and number in _CHALCOGENS:
        return None
    if order != 1:
        return Group((NITRILE, 1), '', site, frozenset({n})) if order == 3 and number == 7 else None
    if number == 6:
        return _carbon_group(mol, site, atom, kids)
    if number in (16, 34, 52) and len(kids) == 3 and atom.GetTotalValence() == 6:
        return _sulfonic(mol, site, atom, kids)
    if number in _CHALCOGENS and number != host.GetAtomicNum() and not kids and atom.GetTotalNumHs() == 1:
        word = {8: 'ol', 16: 'thiol', 34: 'selenol', 52: 'tellurol'}[number]
        return Group((OL, _CHALCOGENS.index(number)), word, site, frozenset({n}))
    if (number in _CHALCOGENS and len(kids) == 1 and kids[0].GetAtomicNum() in _CHALCOGENS
            and kids[0].GetDegree() == 1 and kids[0].GetTotalNumHs() == 1
            and atom.GetTotalValence() == 2):
        far = kids[0].GetAtomicNum()
        if far == host.GetAtomicNum():
            return None             # part of a longer hydride such as dithioxane
        return Group((PEROXOL, _CHALCOGENS.index(number)), _peroxol(number, far), site,
                     frozenset({n, kids[0].GetIdx()}))
    if number == 7 and atom.GetTotalValence() == 3 and (_between_like_hydrides(mol, atom) or all(
            _order(mol, n, k.GetIdx()) == 1 for k in kids)):
        if any(k.GetAtomicNum() == 7 for k in kids) or host.GetAtomicNum() == 7:
            return None
        if any(k.GetAtomicNum() == 6 and _acyl(mol, k) for k in kids):
            return None
        return Group((AMINE, 0), 'amine', site, frozenset({n}), (n,))
    return None


def _between_like_hydrides(mol, nitrogen):
    """P-21.2.3.1: nitrogen between two atoms of one hydride element makes an amine of either."""
    ends = [k.GetAtomicNum() for k in nitrogen.GetNeighbors() if k.GetAtomicNum() != 6]
    return (len(ends) > 1 and len(set(ends)) == 1 and ends[0] in _STEM and ends[0] not in (7, *_CHALCOGENS)
            and nitrogen.GetTotalValence() == 3
            and not nitrogen.IsInRing() and not nitrogen.GetFormalCharge())


def _one_amine_run(mol, groups):
    """Whether the amines follow one another in a chain such as P-N=P-N=P."""
    links = {g.nitrogens[0] for g in groups}
    if not all(_between_like_hydrides(mol, mol.GetAtomWithIdx(n)) for n in links):
        return False
    inside = links | {k.GetIdx() for n in links for k in mol.GetAtomWithIdx(n).GetNeighbors()
                      if k.GetAtomicNum() != 6}
    seen = {min(links)}
    stack = list(seen)
    while stack:
        for k in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
            if k.GetIdx() in inside - seen:
                seen.add(k.GetIdx())
                stack.append(k.GetIdx())
    return seen == inside


def _acyl(mol, atom):
    return not atom.IsInRing() and any(
        _order(mol, atom.GetIdx(), m.GetIdx()) > 1 and m.GetAtomicNum() != 6
        for m in atom.GetNeighbors())


def _peroxol(near, far):
    if (near, far) == (8, 8):
        return 'peroxol'
    if near == far:
        return f'(di{_THIO[near]}peroxol)'
    words = sorted({_THIO[z] for z in (near, far) if z != 8})
    return f'-{_SYMBOL[near]}{_SYMBOL[far]}-{"".join(words)}peroxol'


def _carbon_group(mol, site, atom, kids):
    n = atom.GetIdx()
    doubles = [k for k in kids if _order(mol, n, k.GetIdx()) == 2]
    if len(kids) == 1 and kids[0].GetAtomicNum() == 7 and _order(mol, n, kids[0].GetIdx()) == 3:
        return Group((NITRILE, 0), 'carbonitrile', site, frozenset({n, kids[0].GetIdx()}))
    if len(doubles) != 1:
        return None
    double, singles = doubles[0], [k for k in kids if k is not doubles[0]]
    z = double.GetAtomicNum()
    if z not in (*_CHALCOGENS, 7) or z != 7 and double.GetDegree() != 1:
        return None
    rank = {8: 0, 16: 1, 34: 2, 52: 3, 7: 4}[z]
    atoms = {n, double.GetIdx()}
    if not singles:
        if atom.GetTotalNumHs() != 1 or z == 7:
            return None
        word = {8: 'carbaldehyde', 16: 'carbothialdehyde', 34: 'carboselenaldehyde',
                52: 'carbotelluraldehyde'}[z]
        return Group((ALDEHYDE, rank), word, site, frozenset(atoms))
    if len(singles) != 1:
        return None
    single = singles[0]
    s, near = single.GetAtomicNum(), single.GetIdx()
    infix = {8: '', 16: 'thio', 34: 'seleno', 52: 'telluro', 7: 'imid'}[z]
    if s == 8:
        if single.GetDegree() == 1:
            word = 'carboxylic acid' if z == 8 else f'carbo{infix}ic O-acid' if z != 7 else \
                'carboximidic acid'
            if z == 7 and double.GetDegree() != 1:
                return None
            return Group((ACID, rank), word, site, frozenset({*atoms, near}))
        return Group((ESTER, rank), '', site, frozenset({*atoms, near}))
    if s in _CHALCOGENS:
        return Group((ACID if single.GetDegree() == 1 else ESTER, rank + 5), '', site,
                     frozenset({*atoms, near}))
    if s != 7 or single.IsInRing() or single.GetTotalValence() != 3 or z == 7 and double.GetDegree() != 1:
        return None
    beyond = [k for k in single.GetNeighbors() if k.GetIdx() != n and k.GetAtomicNum() == 7]
    body = 'carbox' if z in (8, 7) else 'carbo'
    if beyond:
        far = beyond[0]
        if (len(beyond) > 1 or far.IsInRing() or far.GetTotalValence() != 3 or far.GetFormalCharge()
                or z == 7):
            return None
        if _order(mol, near, far.GetIdx()) != 1:
            return None
        return Group((HYDRAZIDE, rank), f'carbo{infix}hydrazide', site,
                     frozenset({*atoms, near, far.GetIdx()}), (near, far.GetIdx()))
    if any(_order(mol, near, k.GetIdx()) != 1 for k in single.GetNeighbors()):
        return None
    return Group((AMIDE, rank), f'{body}{infix}amide', site, frozenset({*atoms, near}), (near,))


def _sulfonic(mol, site, atom, kids):
    n = atom.GetIdx()
    doubles = [k for k in kids if _order(mol, n, k.GetIdx()) == 2]
    singles = [k for k in kids if _order(mol, n, k.GetIdx()) == 1]
    if (len(doubles) != 2 or len(singles) != 1 or any(k.GetDegree() != 1 for k in kids)
            or any(k.GetAtomicNum() not in _CHALCOGENS for k in kids)):
        return None
    base = {16: 'sulfon', 34: 'selenon', 52: 'telluron'}[atom.GetAtomicNum()]
    rank = (16, 34, 52).index(atom.GetAtomicNum())
    replaced = sorted(_THIO[k.GetAtomicNum()] for k in kids if k.GetAtomicNum() != 8)
    if len(replaced) > 1:
        return None
    word = base + 'ic acid'
    if replaced:
        end = _SYMBOL[singles[0].GetAtomicNum()]
        word = f'{base}o{replaced[0]}ic {end}-acid'
    return Group((SULFONIC, rank, len(replaced)), word, site, frozenset(
        {n, *(k.GetIdx() for k in kids)}))


def _hydride_atoms(mol):
    out = {}
    for atom in mol.GetAtoms():
        number = atom.GetAtomicNum()
        if (number in _STEM and not atom.IsInRing() and not atom.GetFormalCharge()
                and atom.GetTotalValence() == _VALENCE[number] and not (number == 7 and any(
                    n.GetAtomicNum() in _CHALCOGENS and _order(mol, atom.GetIdx(), n.GetIdx()) == 2
                    for n in atom.GetNeighbors()))):    # nitroso is a prefix
            out[atom.GetIdx()] = number
    return out


def _chains(mol, atoms):
    """Homogeneous chains that cannot be extended, and alternating oxanes."""
    found = set()
    for start, number in atoms.items():
        stack = [(start,)]
        while stack:
            path = stack.pop()
            ends = [n.GetIdx() for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                    if atoms.get(n.GetIdx()) == number and n.GetIdx() not in path]
            stack.extend(path + (n,) for n in ends)
            if not ends and not any(
                    atoms.get(n.GetIdx()) == number and n.GetIdx() not in path
                    for n in mol.GetAtomWithIdx(path[0]).GetNeighbors()):
                found.add(path)
            if len(found) > 200 or len(path) > 30:
                return ()
        # a(ba)n chains: the terminal element follows the bridging one.
        stack = [(start,)]
        while stack:
            path = stack.pop()
            grown = False
            for link in mol.GetAtomWithIdx(path[-1]).GetNeighbors():
                z, i = link.GetAtomicNum(), link.GetIdx()
                if (z not in _CHALCOGENS or i in path or link.IsInRing() or link.GetDegree() != 2
                        or z in _CHALCOGENS and number in _CHALCOGENS and z >= number
                        or len(path) > 1 and mol.GetAtomWithIdx(path[1]).GetAtomicNum() != z):
                    continue
                far = next(n for n in link.GetNeighbors() if n.GetIdx() != path[-1])
                if atoms.get(far.GetIdx()) == number and far.GetIdx() not in path:
                    stack.append(path + (i, far.GetIdx()))
                    grown = True
            if not grown and len(path) > 1:
                found.add(path)
            if len(found) > 200 or len(path) > 60:
                return ()
    return sorted(found)


def _parent_word(mol, path):
    """(stem without final e, senior element, double bond count)."""
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    enes = [k for k, (a, b) in enumerate(zip(path, path[1:]), 1) if _order(mol, a, b) == 2]
    if any(_order(mol, a, b) not in (1, 2) for a, b in zip(path, path[1:])):
        return None
    size, number = len(path), numbers[0]
    if size > 1 and numbers[1] != number:
        if enes:
            return None
        count = (size + 1) // 2
        from .heterane_parent_hydrides import _NUMERAL
        link = {8: 'oxan', 16: 'thian', 34: 'selenan', 52: 'telluran'}[numbers[1]]
        term = {5: 'bor', 7: 'az', 14: 'sil', 15: 'phosph', 16: 'thi', 32: 'germ', 33: 'ars',
                34: 'selen', 50: 'stann', 51: 'stib', 52: 'tellur', 82: 'plumb',
                83: 'bism'}[number]
        joint = '' if link[0] in 'aeiou' else 'a'
        return (_NUMERAL[count] + term + joint + link, number, 0) if count in _NUMERAL else None
    if size == 1:
        return _STEM[number], number, 0
    if number == 7:
        if size == 2:
            return ('diazen' if enes else 'hydrazin'), 7, len(enes)
        if size not in MULT:
            return None
        body = MULT[size].removesuffix('a') if size > 3 else MULT[size]
        body = (MULT[size] if size > 3 else body) + 'az'
    else:
        if size not in MULT:
            return None
        body = MULT[size] + _STEM[number][:-2]
    if not enes:
        return body + 'an', number, 0
    if size == 2:
        return body + 'en', number, 1
    if len(enes) > 1:
        return f'{body}a-{",".join(map(str, enes))}-{MULT[len(enes)]}en', number, len(enes)
    return f'{body}-{enes[0]}-en', number, 1


def _all_groups(mol):
    """Characteristic groups of the molecule, each on the atom carrying it."""
    out = []
    for atom in mol.GetAtoms():
        for n in atom.GetNeighbors():
            group = group_at(mol, atom.GetIdx(), n.GetIdx())
            if group is not None:
                out.append(group)
    return out


def _carbonyls(mol, taken):
    """Ketones and pseudoketones, cyclic or not: rank of the best of them."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 6 and atom.GetIdx() not in taken and any(
                m.GetAtomicNum() in _CHALCOGENS and _order(mol, atom.GetIdx(), m.GetIdx()) == 2
                for m in atom.GetNeighbors()):
            return True
    return False


def _foreign_acid(mol, taken):
    """Acid centres that this module does not name."""
    from .halogen_oxoacids import organic_stibane_halide
    for atom in mol.GetAtoms():
        number, valence = atom.GetAtomicNum(), atom.GetTotalValence()
        if atom.GetIdx() in taken:
            continue
        around = [n.GetAtomicNum() for n in atom.GetNeighbors()]
        if organic_stibane_halide(atom):
            continue
        if number in (15, 33, 51, 83) and any(
                n.GetAtomicNum() not in (1, 6, number, 14, 5, 32, 50, 82)
                and not (valence == 3 and _between_like_hydrides(mol, n)) for n in atom.GetNeighbors()):
            return True
        if number == 7 and is_nitro(mol, atom):
            continue
        if number in (16, 34, 52, 7, 17, 35, 53) and valence > {17: 1, 35: 1, 53: 1}.get(
                number, _VALENCE.get(number, 1)):
            return True
        if number == 5 and atom.IsInRing() and all(
                b.IsInRing() or b.GetOtherAtom(atom).GetAtomicNum() in (1, 6) for b in atom.GetBonds()):
            continue                # a heterocycle, not a boronic ester
        if number == 5 and any(z in (*_CHALCOGENS, 9, 17, 35, 53) for z in around):
            return True
    return False


def hydride_suffix_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED):
        return None
    atoms = _hydride_atoms(mol)
    if not atoms:
        return None
    groups = _all_groups(mol)
    if not groups:
        return None
    # A nitrogen or chalcogen atom inside a senior group is not a parent.
    top = min(g.rank for g in groups)
    if top[0] in (ESTER, IMINE, NONE):
        return None
    senior = [g for g in groups if g.rank == top]
    taken = {i for g in senior for i in g.atoms}
    if _foreign_acid(mol, taken) or top[0] > KETONE and _carbonyls(mol, taken):
        return None
    best = None
    for path in _chains(mol, atoms):
        row = _candidate(mol, path, senior, top)
        if row is not None and (best is None or row[0] < best[0]):
            best = row
    if best is None:
        return None
    (_, element, *_), path, owned = best
    elsewhere = {}
    used = {i for g in owned for i in g.atoms}
    for g in senior:
        if g not in owned and not g.atoms & used:
            elsewhere.setdefault(_unit(mol, g.site), []).append(g)
    if top[0] == AMINE and elsewhere and _one_amine_run(mol, senior):
        elsewhere = {}              # P-45.2.1 settles it: most prefixes, in the rows below
    for unit, others in elsewhere.items():
        if len(others) > len(owned):
            return None
        if len(others) == len(owned) and _unit_rank(mol, unit) <= _ORDER.index(element):
            return None     # another parent is senior or the name is multiplicative
    rows = [_render(mol, Chem, p, own) for (key, p, own) in (
        _candidate(mol, p, senior, top) or (None, None, None)
        for p in _chains(mol, atoms)) if key == best[0]]
    rows = [r for r in rows if r]
    if not rows:
        return None
    name = min(rows)[1]
    if name.endswith(('hydrazinecarboxamide', 'hydrazinecarbothioamide')) and '(hydrazinecarb' in name:
        from .polycarbonic_names import polycarbonic_decision
        acid = polycarbonic_decision(mol, Chem)     # P-65.2.3.1.3: two hydrazides of one acid
        if acid is not None and acid.name.endswith(' dihydrazide'):
            return acid
    # Another class rule may know the group by its carbon or sulfur atom.
    return _out(mol, name, sorted({i for g in owned for i in g.atoms | {g.site}}), RULE)


def _unit(mol, site):
    """The ring system, carbon chain or hydride chain around ``site``."""
    first = mol.GetAtomWithIdx(site)
    seen, stack = {site}, [site]
    while stack:
        i = stack.pop()
        for bond in mol.GetAtomWithIdx(i).GetBonds():
            n = bond.GetOtherAtom(mol.GetAtomWithIdx(i))
            if n.GetIdx() in seen or n.IsInRing() != first.IsInRing():
                continue
            if first.IsInRing() and not bond.IsInRing():
                continue
            if not first.IsInRing() and n.GetAtomicNum() != first.GetAtomicNum():
                continue
            seen.add(n.GetIdx())
            stack.append(n.GetIdx())
    return frozenset(seen)


def _unit_rank(mol, unit):
    return min(_ORDER.index(z) if z in _ORDER else 99
               for z in (mol.GetAtomWithIdx(i).GetAtomicNum() for i in unit))


def takes_nitrile(mol, path):
    """A polysulfane or its analogue: R-S-S-CN is no cyanic acid derivative, but HS-S-CN is."""
    atoms = [mol.GetAtomWithIdx(i) for i in path]
    return (len(path) > 1 and atoms[0].GetAtomicNum() in (16, 34, 52)
            and len({a.GetAtomicNum() for a in atoms}) == 1
            and not (len(path) == 2 and any(a.GetDegree() == 1 for a in atoms))
            and not any(_acyl(mol, n) and n.GetDegree() > 2 for a in atoms for n in a.GetNeighbors()))


def _candidate(mol, path, senior, top):
    own = [g for g in senior if g.site in path and not g.atoms & set(path)]
    if not own:
        return None
    number = mol.GetAtomWithIdx(path[0]).GetAtomicNum()
    if top[0] == AMINE and number not in (5, 14, 32, 50, 82) and not (number in (15, 33, 51, 83) and all(
            _between_like_hydrides(mol, mol.GetAtomWithIdx(g.nitrogens[0])) for g in own)):
        return None                 # one phosphorus atom makes a phosphinous amide
    if top[0] == AMINE and number in (15, 33, 51, 83) and any(
            k.IsInRing() for g in own for k in mol.GetAtomWithIdx(g.nitrogens[0]).GetNeighbors()) and any(
            a.IsInRing() and a.GetAtomicNum() == 7 for a in mol.GetAtoms()):
        return None                 # P-44.1.2: a nitrogen ring may carry the amine
    if top[0] in (OL, PEROXOL) and number not in (14, 32, 50, 82, 16, 34, 52):
        return None
    if top[0] in (AMIDE, HYDRAZIDE, NITRILE, ALDEHYDE, ACID) and number in _CHALCOGENS and not (
            top[0] == NITRILE and takes_nitrile(mol, path)):
        return None                 # carbonic, cyanic and formic acid derivatives
    if top[0] == ALDEHYDE and number == 7 and len(path) == 2 and not all(
            any(_order(mol, g.site, i) == 2 for i in path) for g in own):
        return None                 # formohydrazide
    if number == 7 and len(path) == 1 or number == 5 and len(path) > 1 and _order(
            mol, path[0], path[1]) == 1 and mol.GetAtomWithIdx(path[1]).GetAtomicNum() == 5:
        return None
    if len(path) == 1 and number != 7 and top[0] < KETONE:
        from .acyclic_parent_scope import may_hold_replacement_chain
        if may_hold_replacement_chain(mol):
            return None             # P-51.4: the 'a' chain is senior
    word = _parent_word(mol, path)
    if word is None:
        return None
    key = (-len(own), number, _ORDER.index(number), -len(path), -word[2])
    return key, path, own


def _locant_key(text):
    head = text.rstrip("'")
    return (not head[:1].isdigit() and 1 or 0, int(''.join(c for c in head if c.isdigit()) or 0),
            text.count("'"))


def _render(mol, Chem, path, groups):
    locants = {atom: str(i) for i, atom in enumerate(path, 1)}
    word, number, enes = _parent_word(mol, path)
    # The double bonds need low locants after the suffixes.
    groups = sorted(groups, key=lambda g: (int(locants[g.site]), min(g.atoms)))
    options = [[]]
    by_site = {}
    for g in groups:
        by_site.setdefault(g.site, []).append(g)
    from itertools import permutations
    for site in sorted(by_site, key=lambda i: int(locants[i])):
        options = [o + list(p) for o in options for p in permutations(by_site[site])]
        if len(options) > 24:
            options = options[:24]
    best = None
    for arrangement in options:
        row = _spell(mol, Chem, path, locants, word, enes, arrangement)
        if row is not None and (best is None or row < best):
            best = row
    return best


def _spell(mol, Chem, path, locants, word, enes, groups):
    count, one_site = len(groups), len({g.site for g in groups}) == 1
    owned = set(path)
    for g in groups:
        owned |= g.atoms
    names = {}
    for k, g in enumerate(groups):
        primes = "'" * k if one_site else ''
        tag = '' if count == 1 or one_site else '^' + locants[g.site]
        for j, n in enumerate(g.nitrogens):
            names[n] = ('N' + tag + (primes if len(g.nitrogens) == 1 else "'" * (2 * k + j)
                                     if one_site else "'" * j))
    if len({locants[g.site] for g in groups}) not in (1, count):
        return None
    prefixes, covered = [], set(owned)
    for atom in owned:
        for n in mol.GetAtomWithIdx(atom).GetNeighbors():
            i = n.GetIdx()
            if i in owned or n.GetAtomicNum() == 1:
                continue
            where = locants.get(atom) or names.get(atom)
            if where is None:
                return None
            row = branch_prefix(mol, Chem, i, atom)
            if row is None or row[1] & covered:
                return None
            covered |= row[1]
            prefixes.append((where, row[0]))
    if len(covered) != mol.GetNumHeavyAtoms():
        return None
    size = len(path)
    if (mol.GetAtomWithIdx(path[0]).GetAtomicNum() in (16, 34, 52) and groups[0].rank[0] == OL and any(
            text != 'hydroperoxy' if size == 1 else text.endswith('oxy')
            or mol.GetAtomWithIdx(path[1]).GetAtomicNum() == 8 for _, text in prefixes)):
        return None                 # an oxidane or a peroxol is senior
    free = sum(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in path)
    chalcogen = mol.GetAtomWithIdx(path[0]).GetAtomicNum() in _CHALCOGENS
    on_chain = [p for p in prefixes if p[0][0] != 'N']
    on_nitrogen = [p for p in prefixes if p[0][0] == 'N']
    # P-14.3.4: no locants where one position only can be meant.
    single_way = (size == 1 or chalcogen or size == 2 and enes
                  or not on_chain and count == 1 and (size == 2 or size == 3 and mol.GetAtomWithIdx(
                      path[1]).GetAtomicNum() in _CHALCOGENS)
                  or not free and not prefixes)
    if single_way and on_chain and on_nitrogen and size > 1:
        plain, text = False, format_prefixes(prefixes, hierarchical_enclosures=True)
    elif single_way and (on_nitrogen or groups[0].rank[0] == AMINE and count == 1 and on_chain):
        plain = True
        rows = on_nitrogen + [('1', t) for _, t in on_chain]
        text = format_prefixes(rows, hierarchical_enclosures=True)
    else:
        plain = single_way
        text = format_prefixes(prefixes, omit_locants=plain, separate_unlocanted=plain,
                               hierarchical_enclosures=True)
    if prefixes and not text:
        return None
    if plain and text == 'hydroperoxy':
        text = '(hydroperoxy)'      # P-16.5.1.1: a compound prefix without a locant
    suffix, bare = groups[0].word, groups[0].word.startswith('(')
    if any(g.word != suffix for g in groups) or not suffix:
        return None
    if suffix.startswith('-') and count > 1:
        return None
    if count > 1:
        if bare:
            suffix = {2: 'bis', 3: 'tris', 4: 'tetrakis'}.get(count, '') + suffix
        else:
            multiplier = MULT[count]
            if multiplier.endswith('a') and suffix[0] in 'ao':
                multiplier = multiplier[:-1]
            suffix = multiplier + suffix
    if bare and size == 1 and count == 1:
        suffix = suffix[1:-1]
    stem = word if elides_terminal_e(suffix) else word + 'e'
    omit = plain or single_way
    if suffix.startswith('-') and not omit:
        return None
    # A suffix locant left out for the only parent of two atoms.
    where = sorted((int(locants[g.site]) for g in groups))
    name = stem + suffix if omit else f'{stem}-{",".join(map(str, where))}-{suffix}'
    if text and name[0].isdigit():
        text += '-'
    # P-31.1.4: suffixes, double bonds, prefixes together, then citation order.
    first = sorted(prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), _locant_key(p[0])))
    return ((where, word, -len(prefixes), sorted(_locant_key(p[0]) for p in prefixes),
             [_locant_key(p[0]) for p in first], text + name), text + name)


@configuration_cited
def hydride_decision(mol, Chem):
    """P-44.1.2: a hydride without suffixes that is senior to every ring and
    carbon chain. It covers one centre, a diazene and an unbranched borane."""
    from .acyclic_parent_scope import may_hold_replacement_chain

    if (not _plain(mol, Chem, _ALLOWED, configured=True) or _all_groups(mol) or _carbonyls(mol, ())
            or may_hold_replacement_chain(mol)):
        return None
    centres = {}
    for atom in mol.GetAtoms():
        number, index = atom.GetAtomicNum(), atom.GetIdx()
        if number in _STEM and number not in (16, 34, 52) and not atom.IsInRing():
            if atom.GetFormalCharge():
                return None
            bonding = atom.GetTotalValence()
            if number != 7 and any(
                    b.GetBondTypeAsDouble() != 1 and b.GetOtherAtom(atom).GetAtomicNum() != number
                    for b in atom.GetBonds()):
                return None
            if number == 7 and not any(
                    n.GetAtomicNum() == 7 and _order(mol, index, n.GetIdx()) == 2
                    for n in atom.GetNeighbors()):
                return None
            centres[index] = number, bonding
    if not centres:
        return None
    senior = min((z for z, _ in centres.values()), key=_ORDER.index)
    if senior == 14:
        return None                 # silanes have a writer of their own
    if any(a.IsInRing() and a.GetAtomicNum() in _ORDER
           and _ORDER.index(a.GetAtomicNum()) <= _ORDER.index(senior) for a in mol.GetAtoms()):
        return None
    if _foreign_acid(mol, [i for i, (z, b) in centres.items() if b != _VALENCE[z]]):
        return None
    own = sorted(i for i, (z, _) in centres.items() if z == senior)
    path = _single_chain(mol, own)
    if path is None or senior == 7 and len(path) != 2 or senior not in (5, 7) and len(path) != 1:
        return None
    bonding = centres[path[0]][1]
    if len(path) > 1 and any(centres[i][1] != _VALENCE[senior] for i in path):
        return None
    rows = []
    for oriented in {path, path[::-1]}:
        covered, prefixes = set(path), []
        for k, i in enumerate(oriented, 1):
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() in path or n.GetAtomicNum() == 1:
                    continue
                row = branch_prefix(mol, Chem, n.GetIdx(), i)
                if row is None or row[1] & covered:
                    return None
                covered |= row[1]
                prefixes.append((str(k), row[0]))
        if len(covered) != mol.GetNumHeavyAtoms():
            return None
        rows.append((sorted(int(k) for k, _ in prefixes),
                     [(prefix_alphabetization_key(t), int(k)) for k, t in sorted(
                         prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), p[0]))], prefixes))
    prefixes = min(rows)[2]
    if len(path) == 1:
        parent = _STEM[senior] + 'e'
        if bonding != _VALENCE[senior]:
            parent = f'lambda{bonding}-{parent}'
    elif senior == 7:
        parent = 'diazene'
    else:
        parent = f'{MULT[len(path)]}borane({len(path) + 2})'
    omit = len(path) == 1 or senior == 7
    text = format_prefixes(prefixes, omit_locants=omit, separate_unlocanted=omit,
                           hierarchical_enclosures=True) if prefixes else ''
    joint = '-' if text and parent.startswith('lambda') else ''
    if senior == 7 and int(mol.GetBondBetweenAtoms(*path).GetStereo()) > 1:
        from .stereochemistry import assigned_bond_stereochemistry
        text = ''.join(f'({label})-' for a, b, label in assigned_bond_stereochemistry(mol, Chem)
                       if {a, b} == set(path)) + text
    return _out(mol, text + joint + parent, path[:1], 'P-44.1.2/P-68')


def hydrazine_decision(mol, Chem):
    """P-68.3.1.2, P-44.1.2: a hydrazine that carries silicon, phosphorus or halogen
    atoms is the parent, with silylidene and similar groups as prefixes."""
    from .acyclic_parent_scope import may_hold_replacement_chain

    nitrogen = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7]
    if (len(nitrogen) != 2 or _order(mol, *nitrogen) != 1
            or not any(n.GetAtomicNum() not in (1, 6, 7) for i in nitrogen
                       for n in mol.GetAtomWithIdx(i).GetNeighbors())
            or not _plain(mol, Chem, _ALLOWED) or _all_groups(mol) or _carbonyls(mol, ())
            or _foreign_acid(mol, ()) or may_hold_replacement_chain(mol)
            or any(mol.GetAtomWithIdx(i).IsInRing() or mol.GetAtomWithIdx(i).GetTotalValence() != 3
                   or mol.GetAtomWithIdx(i).GetFormalCharge() for i in nitrogen)):
        return None
    ligands, covered = [], set(nitrogen)
    for i in nitrogen:
        row = []
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in nitrogen or n.GetAtomicNum() == 1:
                continue
            if n.GetAtomicNum() in (8, 16, 34, 52):
                return None         # hydroxylamine and sulfenamide classes
            branch = branch_prefix(mol, Chem, n.GetIdx(), i)
            if branch is None or branch[1] & covered:
                return None
            covered |= branch[1]
            row.append(branch[0])
        ligands.append(row)
    if len(covered) != mol.GetNumHeavyAtoms():
        return None
    rows = []
    for order in (ligands, ligands[::-1]):
        prefixes = [(str(k), text) for k, row in enumerate(order, 1) for text in row]
        rows.append((sorted(k for k, _ in prefixes),
                     [k for k, _ in sorted(prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), p[0]))],
                     prefixes))
    prefixes = min(rows)[2]
    # P-14.3.4.2: one prefix, or prefixes that fill the parent, need no locants.
    texts = {text for _, text in prefixes}
    # A ylidene group fills its nitrogen atom, so that one other prefix has one place.
    omit = len(prefixes) == 1 or len(prefixes) == 2 and any(
        b.GetBondTypeAsDouble() == 2 for i in nitrogen for b in mol.GetAtomWithIdx(i).GetBonds()
    ) or len(texts) == 1 and not any(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in nitrogen)
    text = format_prefixes(prefixes, omit_locants=omit, separate_unlocanted=omit, hierarchical_enclosures=True)
    return _out(mol, text + 'hydrazine', nitrogen[:1], 'P-68.3.1.2/P-44.1.2') if text else None


def _single_chain(mol, own):
    """The atoms as one unbranched chain, or None."""
    inside = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in own]
              for i in own}
    ends = [i for i in own if len(inside[i]) < 2]
    if len(own) == 1:
        return tuple(own)
    if len(ends) != 2 or any(len(v) > 2 for v in inside.values()):
        return None
    path = [ends[0]]
    while True:
        step = [n for n in inside[path[-1]] if n not in path]
        if not step:
            break
        path.append(step[0])
    return tuple(path) if len(path) == len(own) else None
