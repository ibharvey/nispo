"""The choice between two equal functional parents that lie apart in the molecule (P-45.5).

A carbamate, amide, urea or sulfonamide can occur twice with the same groups on
it, so that only the arm between the two differs. The parents then have the same
suffix, number and locants of prefixes (P-45.2), and the letters of the complete
names decide (P-45.5), then their descriptors (P-45.6). A general route may keep
the group that it met first. The arm of the parent in the name is exchanged here
for the arm seen from the other group, and the two names are compared.

Two equal esters of a noncarboxylic acid are cited on the senior alcoholic
component: ring before chain, then P-44.2, P-44.4 and P-45 (P-65.6.3.3.4.2).
Several ureas, carbonates or phosphonates with unlike groups have no
multiplicative name; one of them is the parent and the others are prefixes (P-41).
"""
from __future__ import annotations

import re

_CLASS = '[C,S,P,As,Se,B;!R](=[O,S,N,Se])[O,S,N,Se]'
_MARKS = str.maketrans('[]{}', '()()')
_MOST_ATOMS = 30


def _rooms(mol, Chem, organyl=False):
    """{form of a functional unit: [(attachment atom, first atom of the arm, atoms)]}, two and more of each.

    ``organyl`` takes the acid parts of esters, whose arm is the alcoholic component."""
    from .class_followups import _matches, _side

    groups = {frozenset(row) for row in _matches(mol, _CLASS)}
    if len({min(row) for row in groups}) < 2:
        return {}
    total, rooms = mol.GetNumAtoms(), {}
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        for host, root in ((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()), (bond.GetEndAtomIdx(), bond.GetBeginAtomIdx())):
            if mol.GetAtomWithIdx(root).GetAtomicNum() != 6:
                continue
            unit = frozenset(_side(mol, host, root))
            if not 3 <= len(unit) <= min(_MOST_ATOMS, total // 2) or not any(row <= unit for row in groups):
                continue
            # The organyl component of an ester has its own order of seniority (P-65.6.3.3.4.2).
            if (mol.GetAtomWithIdx(host).GetAtomicNum() in (8, 16, 34) and any(host in row for row in groups)) != organyl:
                continue
            rooms.setdefault((mol.GetAtomWithIdx(host).GetAtomicNum(), len(unit)), []).append((host, root, unit))
    found = {}
    for rows in rooms.values():
        for host, root, unit in rows if len(rows) > 1 else ():
            text = Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(unit), rootedAtAtom=host)
            found.setdefault(text, []).append((host, root, unit))
    return {text: rows for text, rows in found.items() if len(rows) > 1}


def _labels_in(labels, unit):
    """The descriptors of the atoms and of the double bonds of ``unit``."""
    atoms, bonds = labels
    return sorted(atoms.get(i, '') for i in unit), sorted(label for ends, label in bonds.items() if unit & set(ends))


def _place(name, text):
    """The (start, end) of the one arm ``text`` with its enclosing marks in ``name``, or None."""
    flat, arm = name.translate(_MARKS), text.translate(_MARKS)
    start = flat.find(arm)
    if start < 0 or flat.find(arm, start + 1) >= 0:
        return None
    end = start + len(arm)
    if start and flat[start - 1] == '(' and flat[end:end + 1] == ')':
        return start - 1, end + 1
    return None


def like_functional_name(mol, Chem, name):
    """The name on the functional parent that P-45.5 puts before the equal one in ``name``, or ''."""
    from .class_followups import _free_markers, marker_left
    from .like_ring_parents import _is_multiplied, _presented, spelling_key
    from .multiplicative_configuration import labels_of
    from .senior_inorganic_esters import _arm

    if _is_multiplied(name) or mol.GetNumHeavyAtoms() > 160:
        return ''
    rooms = _rooms(mol, Chem)
    if not rooms:
        return ''
    rows = []
    for units in rooms.values():
        for host, root, unit in units:
            arm = _arm(mol, Chem, root, host)
            place = _place(name, _presented(arm)) if arm else None
            if place:
                rows.append((len(arm), place, unit, units))
    marker = next((word for _number, word in _free_markers(mol) if word not in name), '')
    if not rows or not marker:
        return ''
    _size, (start, end), here, units = max(rows, key=lambda row: row[0])
    labels = labels_of(mol, Chem)
    if labels is None:
        return ''
    own = _labels_in(labels, here)
    frame, best = name[:start] + marker + name[end:], (spelling_key(name), '')
    for host, root, unit in units:
        if unit & here or _labels_in(labels, unit) != own:
            continue
        arm = _arm(mol, Chem, root, host)
        words = {marker: (arm, 1)}
        new = _exchanged(frame, words) if arm else ''
        if new and not marker_left(new, words):
            new = _first_nitrogen(_presented(new))
            best = min(best, (spelling_key(new), new))
    return best[1]


_CARBOXYLIC = ('oate', 'acetate', 'carboxylate', 'formate')


def _words(name):
    """The words of a functional class name; spaces within enclosing marks do not part them."""
    depth, words = 0, ['']
    for sign in name:
        depth += (sign in '([{') - (sign in ')]}')
        if sign == ' ' and not depth:
            words.append('')
        else:
            words[-1] += sign
    return words


def senior_component_name(mol, Chem, name):
    """The ester of two equal noncarboxylic acids on its senior alcoholic component, or '' (P-65.6.3.3.4.2)."""
    from .formatting import prefix_alphabetization_key
    from .like_ester_acids import _organyl_facts
    from .like_ring_parents import _presented
    from .multiplicative_configuration import labels_of
    from .polyester_names import EsterSite, _ring_key
    from .senior_inorganic_esters import _arm

    if not name.endswith(('ate', 'ate)', 'ate]', 'ate}')) or name.endswith(_CARBOXYLIC) or ' ' not in name or (
            mol.GetNumHeavyAtoms() > 160 or 'diyl ' in name):
        return ''
    *organyls, acid = _words(name)
    if organyls[-1] in ('hydrogen', 'dihydrogen'):
        acid = f'{organyls.pop()} {acid}'
    flat = [word.translate(_MARKS) for word in organyls]
    for units in _rooms(mol, Chem, organyl=True).values():
        rows = []
        for host, root, unit in units:
            arm = _arm(mol, Chem, root, host)
            facts = _organyl_facts(mol, EsterSite(host, host, root), arm) if arm else None
            if facts is None:
                break
            rows.append(((_ring_key(mol, root), facts), unit, arm))
        text = [_presented(row[2]).translate(_MARKS) for row in rows]
        place = next(((k, i) for i, arm in enumerate(text) for k, word in enumerate(flat) if word in (arm, f'({arm})')), None)
        if len(rows) != len(units) or place is None:
            continue
        old, new = rows[place[1]], min(rows, key=lambda row: row[0])
        labels = labels_of(mol, Chem)
        if new[0] >= old[0] or labels is None or new[1] & old[1] or (
                _labels_in(labels, new[1]) != _labels_in(labels, old[1])):
            continue
        organyls[place[0]] = new[2]
        organyls.sort(key=lambda word: prefix_alphabetization_key(re.sub('^di(?=[a-z]+$)', '', word)))
        return _presented(' '.join([*organyls, acid]))
    return ''


# (class word, SMARTS with the first atom of the arm, the attachment atom and the centre of the group)
_SEVERAL = (
    ('urea', '[#6;!$([CX3]=[O,S,N,Se])][NX3;!R][CX3;!R](=[OX1,SX1,$([SeX1])])[NX3;!R]'),
    ('phosphonate', '[#6][PX4;!R;$(P(=[OX1])([OX2][#6])[OX2][#6])]'),
    ('carbonate', '[#6;!$([CX3]=[O,S,N])][OX2;!R][CX3;!R;$([CX3](=[OX1])([OX2][#6])[OX2][#6])]'),
)


def _exchanged(text, words):
    """`_swap` that also enters the one group in marks before an acid word, [(4-iodophenyl)methyl]phosphonate."""
    from .senior_class_repairs import _swap

    parts = []
    for word in _words(text):
        inner = re.fullmatch(r'[(\[{](.*)[)\]}](phosphonate|carbamate|phosphate)', word)
        new = _swap(word, words) or (_swap(inner[1], words) if inner else '')
        if not new:
            return ''
        parts.append(f'({new}){inner[2]}' if inner and not new.endswith(inner[2]) else new)
    return ' '.join(parts)


_NITROGEN = re.compile(r"N(['′]?)(?=[,-])")


def _first_nitrogen(name):
    """P-14.4 (g): of two nitrogen atoms with equal numbers of groups, the one cited first has the locant N."""
    if not re.search('urea$', name):
        return name
    depth, places = 0, []
    for i, sign in enumerate(name):
        depth += (sign in '([{') - (sign in ')]}')
        match = _NITROGEN.match(name, i) if not depth and (not i or name[i - 1] in '-,') else None
        if match:
            places.append(match)
    primes = [match[1] for match in places]
    prime = next(filter(None, primes), '')
    if not primes or not primes[0] or 2 * primes.count('') != len(primes):
        return name
    for match in reversed(places):
        name = name[:match.start()] + ('N' if match[1] else 'N' + prime) + name[match.end():]
    return name


def _others_as_prefixes(mol, Chem, cuts):
    """The name of the compound with the groups of ``cuts`` [(attachment atom, first atom, atoms)] as prefixes, or ''."""
    from .class_followups import _free_markers, _name, marker_left
    from .senior_class_repairs import _same_labels
    from .senior_inorganic_esters import _arm

    copy, words, gone, free = Chem.RWMol(mol), {}, set(), _free_markers(mol)
    if all(a.GetAtomicNum() != 14 for a in mol.GetAtoms()):
        free.append((14, 'silyl'))
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    for host, root, side in cuts:
        text = _arm(mol, Chem, root, host)
        # The nearest letter keeps the order of citation, which can decide the locants (P-14.4 (g)).
        marker = min((row for row in free if words.get(row[1], (text, 1)) == (text, 1)), default=None,
                     key=lambda row: (row[1] not in words, abs(ord(row[1][0]) - ord(text.lstrip('([{')[0]))))
        if not text or marker is None:
            return ''
        words[marker[1]] = text, 1
        copy.ReplaceAtom(root, Chem.Atom(marker[0]), preserveProps=True)
        gone |= side - {root}
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    rest = copy.GetMol()
    if Chem.SanitizeMol(rest, catchErrors=True) or not _same_labels(source, rest, Chem, {cut[1] for cut in cuts}):
        return ''
    new = _exchanged(_name(Chem.RWMol(rest), Chem), words)
    return new if new and not marker_left(new, words) else ''


def _equal_ureas(mol, Chem, cores):
    """P-51.3.1: two equal ureas N′-R on the equal places of one group, or ''."""
    from .configuration_census import cites_configuration
    from .formatting import enclose_name_unit
    from .like_ring_parents import _presented
    from .multiplied_noncarbon_esters import linker_text
    from .senior_inorganic_esters import _arm

    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    if len(cores) != 2 or ranks[cores[0]] != ranks[cores[1]]:
        return ''
    path, joints, ends = Chem.GetShortestPath(mol, *cores), [], set()
    for core, inner, root in (path[:3], path[:-4:-1]):
        nitrogens = [n for n in mol.GetAtomWithIdx(core).GetNeighbors() if n.GetAtomicNum() == 7 and n.GetIdx() != inner]
        if (len(path) < 5 or mol.GetAtomWithIdx(inner).GetDegree() != 2 or len(nitrogens) != 1
                or nitrogens[0].GetDegree() != 2 or not any(
                    n.GetAtomicNum() == 8 for n in mol.GetAtomWithIdx(core).GetNeighbors())):
            return ''
        joints.append((None, inner, root))
        outer = next(n.GetIdx() for n in nitrogens[0].GetNeighbors() if n.GetIdx() != core)
        ends.add(_arm(mol, Chem, outer, nitrogens[0].GetIdx()))
    linker = linker_text(mol, Chem, joints)
    if len(ends) != 1 or not all(ends) or not linker:
        return ''
    unit = "N'-" + enclose_name_unit(*ends) + 'urea'
    name = _presented(f"N,N''-{enclose_name_unit(linker)}bis{enclose_name_unit(unit)}")
    return name if cites_configuration(mol, Chem, name) else ''


def several_functional_name(mol, Chem, name):
    """P-41, P-45: a name on one of several like groups that ``name`` cites all as prefixes, or ''."""
    from .class_followups import _matches, _side
    from .like_ring_parents import _presented, spelling_key
    from .polyester_names import _ring_key

    if ' ' in name or not re.search('carbamo(?:yl|thioyl|selenoyl)|phosphoryl|carbonyl', name):
        return ''
    for word, query in _SEVERAL:
        rows = _matches(mol, query)
        centre = 1 if word == 'phosphonate' else 2
        cores = sorted({row[centre] for row in rows})
        if not 2 <= len(cores) <= 4:
            continue
        if word == 'urea' and (new := _equal_ureas(mol, Chem, cores)):
            return new
        found = []
        for core in cores:
            cuts = {}
            for row in rows:
                side = _side(mol, row[1], row[0])
                if row[centre] != core and core not in side and row[centre] in side:
                    cuts[row[centre]] = (row[0], row[1], side)
            cuts = [cut for cut in cuts.values() if not any(cut[2] < other[2] for other in cuts.values())]
            new = _others_as_prefixes(mol, Chem, cuts) if cuts else ''
            if not new or not re.search(rf'{word}[)\]}}]*$', new):
                continue
            root = min((_ring_key(mol, row[0]) for row in rows if row[centre] == core), default=())
            new = _first_nitrogen(_presented(new))
            # P-45.2.1: the parent with the most groups on its nitrogen atoms.
            groups = sum(n.GetDegree() - 1 for n in mol.GetAtomWithIdx(core).GetNeighbors() if word == 'urea')
            found.append(((root if word == 'carbonate' else (), -groups, spelling_key(new)), new))
        if len(found) == len(cores):
            return min(found)[1]
    return ''
