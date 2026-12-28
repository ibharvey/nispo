"""P-15.3 and P-51.3: multiplicative names built from identical units.

Every principal characteristic group (or, without one, every senior ring)
lies on one of two or more identical units, joined through one multivalent
linker. The unit is named with a marker group at the joint, which gives both
its own numbering and the locant of the joint. The linker is one multivalent
group, or a central group followed by the same bivalent segments towards each
unit, each segment numbered with the lower locant towards the unit.
"""
from __future__ import annotations

import re
from contextvars import ContextVar
from itertools import combinations

from .branch_rules import collect_subtree
from .constants import MULT, ROOTS
from .formatting import COMPLEX_MULT, enclose_name_unit, format_prefixes
from .modified_acid_names import _enclosed_end, _nitro_only, _unmodelled, order, split_prefixes
from .multiplicative_configuration import Labels, Linker, configured_fragment, joined_front, split_front
from .naming_methods import MethodDecision
from .output_typography import inside_naming

RULE = 'P-15.3/P-51.3'
_LINKER = ContextVar('nispo_multiplicative_linker', default=None)
_WITHIN_LINKER = ContextVar('nispo_within_multiplicative_linker', default=False)
_HETERO = {8: 'oxy', 16: 'sulfanediyl', 34: 'selanediyl', 52: 'tellanediyl', 7: 'azanediyl'}
_SENIOR_HYDRIDES = frozenset({5, 13, 14, 15, 31, 32, 33, 49, 50, 51, 81, 82, 83})
_HALOGENS = (9, 17, 35, 53)
_FUSED = re.compile(r"\[(?:[\d,:']+-)?[a-z][a-z,:'\d-]*\]")
_KINDS = frozenset({'acid', 'sulfonic-acid', 'sulfinic-acid', 'phosphonic-acid', 'amide', 'sulfonamide', 'nitrile',
                    'aldehyde', 'ketone', 'alcohol', 'phenol', 'thiol', 'selenol', 'amine', 'hydrazide', 'urea', 'lactam',
                    'lactone', 'ammonium'})
_MOST_UNITS, _MOST_ATOMS = 12, 160
_NITROGEN_KINDS = frozenset({'amide', 'sulfonamide', 'hydrazide', 'urea'})
_ONES = frozenset({'ketone', 'lactone', 'lactam'})      # one suffix of a ring for these, P-65.6.3.5.1
_MARKER = {9: 'fluoro', 17: 'chloro', 35: 'bromo', 53: 'iodo'}


def _ring_systems(mol):
    systems = []
    for ring in mol.GetRingInfo().AtomRings():
        merged, rest = set(ring), []
        for other in systems:
            if other & merged:
                merged |= other
            else:
                rest.append(other)
        systems = [*rest, merged]
    return [frozenset(s) for s in systems]


def _signature(mol, Chem, atoms, root):
    query = Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(atoms), rootedAtAtom=root)
    return query, len(atoms)


def _ring_core(mol, Chem, core):
    return Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(core))


def _exits(mol, core, others):
    """The (root, connector) bonds of a core that lead to other cores."""
    found = []
    for idx in core:
        for atom in mol.GetAtomWithIdx(idx).GetNeighbors():
            other = atom.GetIdx()
            if other in core or mol.GetBondBetweenAtoms(idx, other).IsInRing():
                continue
            side = set(collect_subtree(mol, other, idx))
            if any(target & side for target in others):
                found.append((idx, other))
    return found


def _chain_exit(mol, center, others, systems):
    """Extend a chain unit from its group to the last carbon before the linker."""
    ring_of = {i: s for s in systems for i in s}
    previous, current = None, center
    while True:
        forward = []
        for atom in mol.GetAtomWithIdx(current).GetNeighbors():
            idx = atom.GetIdx()
            if idx != previous and any(set(target) & set(collect_subtree(mol, idx, current)) for target in others):
                forward.append(atom)
        if len(forward) != 1:
            return None
        ahead = forward[0]
        if ahead.GetIdx() in ring_of:
            if previous is None:
                exits = _exits(mol, ring_of[ahead.GetIdx()], others)
                return (exits[0], 'ring') if len(exits) == 1 else None
            return (current, ahead.GetIdx()), 'chain'
        if ahead.GetAtomicNum() != 6:
            return ((current, ahead.GetIdx()), 'chain') if current != center or mol.GetAtomWithIdx(
                center).GetAtomicNum() == 6 else None
        onward = [n for n in ahead.GetNeighbors() if n.GetIdx() != current and any(
            set(target) & set(collect_subtree(mol, n.GetIdx(), ahead.GetIdx())) for target in others)]
        if len(onward) != 1:
            return (current, ahead.GetIdx()), 'chain'
        previous, current = current, ahead.GetIdx()


def _joints(mol, Chem, inventory, systems):
    """One (root, connector) per unit, or None.

    Primary amines on rings have a writer of their own, which cites no configuration."""
    groups = inventory.principal
    ring_of = {i: s for s in systems for i in s}
    if not groups:
        if any(a.GetAtomicNum() in _SENIOR_HYDRIDES for a in mol.GetAtoms()) or len(systems) < 2:
            return None
        from .polyester_names import _ring_key
        ranks = {s: _ring_key(mol, min(s)) for s in systems}
        top = [s for s in systems if ranks[s] == min(ranks.values())]
        joints = []
        for core in top:
            exits = _exits(mol, core, [s for s in top if s != core])
            if len(exits) == 1:
                joints.append(exits[0])
        return joints if len({_ring_core(mol, Chem, s) for s in top}) == 1 else None
    if len({'one' if g.kind in _ONES else g.kind for g in groups}) != 1:
        return None
    amines = groups[0].kind == 'amine'
    if amines:
        joints = _amine_joints(mol, groups, ring_of)
        if joints or any(g.center in ring_of for g in groups):
            return joints
    cores = {}
    for group in groups:
        center = group.center
        host = ring_of.get(center)
        if amines:
            # The aniline ring of a diarylamine is the one that leads to the other units.
            ahead = {Chem.GetShortestPath(mol, center, g.center)[1] for g in groups if g.center != center}
            if len(ahead) != 1 or (host := ring_of.get(next(iter(ahead)))) is None:
                return None
        elif host is None:
            host = next((ring_of[n.GetIdx()] for n in mol.GetAtomWithIdx(center).GetNeighbors()
                         if n.GetIdx() in ring_of and n.GetAtomicNum() == 6), None)
        cores.setdefault(host if host is not None else frozenset({center}), []).append(center)
    if len(cores) < 2 or len({len(v) for v in cores.values()}) != 1:
        return None
    joints = []
    for core in cores:
        others = [c for c in cores if c != core]
        if core in systems:
            exits = _exits(mol, core, others)
            if len(exits) != 1:
                return None
            joints.append(exits[0])
            continue
        found = _chain_exit(mol, next(iter(core)), others, systems)
        if found is None:
            return None
        (_root, connector), kind = found
        if kind == 'chain' and connector not in ring_of and mol.GetAtomWithIdx(connector).GetAtomicNum() == 6:
            return None  # the chain goes on and holds more groups itself, P-44.1.1
        joints.append(found[0])
    return joints


def _short_chain_joints(mol, inventory, systems):
    """Suffixes on carbon chains that end at a ring or hetero atom of the linker: methanol, ethanamine."""
    groups = inventory.principal
    if len({g.kind for g in groups}) != 1 or groups[0].kind not in {'alcohol', 'thiol', 'selenol', 'amine'} or not (
            2 <= len(groups) <= 6):
        return None
    rings = frozenset().union(*systems)
    centers, joints = {g.center for g in groups}, []
    for center in centers:
        previous, current = None, center
        while True:
            ahead = [n for n in mol.GetAtomWithIdx(current).GetNeighbors() if n.GetIdx() != previous
                     and centers - {center} <= set(collect_subtree(mol, n.GetIdx(), current))]
            if len(ahead) != 1 or current in rings:
                return None
            after = ahead[0]
            if after.GetIdx() in rings or after.GetAtomicNum() != 6:
                break
            previous, current = current, after.GetIdx()
        if mol.GetAtomWithIdx(current).GetAtomicNum() != 6:
            return None
        joints.append((current, after.GetIdx()))
    return joints


def _amine_joints(mol, groups, ring_of):
    """N,N'-linked amines: the linker is attached to the amine nitrogen."""
    joints, centers = [], [g.center for g in groups]
    if len(centers) != 2 or any(c in ring_of for c in centers):
        return None
    for center, other in zip(centers, centers[::-1], strict=True):
        row = [n.GetIdx() for n in mol.GetAtomWithIdx(center).GetNeighbors()
               if other in collect_subtree(mol, n.GetIdx(), center)]
        if len(row) != 1 or row[0] in ring_of or mol.GetAtomWithIdx(row[0]).GetDegree() != 2:
            return None
        joints.append((center, row[0]))
    # Both nitrogen atoms on one carbon make a geminal diamine only when no
    # larger parent holds an amine of its own (P-62.2.4.1.2).
    if joints[0][1] != joints[1][1]:
        return None
    for center, connector in joints:
        rest = [n for n in mol.GetAtomWithIdx(center).GetNeighbors() if n.GetIdx() != connector]
        if len(rest) != 1 or rest[0].GetAtomicNum() != 6:
            return None
        if rest[0].GetIdx() not in ring_of and rest[0].GetDegree() == 1:
            return None
    return joints


def _unit_on_ring(mol, root):
    """Whether the joint of a unit is a ring atom, or the nitrogen atom of an amide group on a ring."""
    atom = mol.GetAtomWithIdx(root)
    return atom.IsInRing() or atom.GetAtomicNum() == 7 and any(
        n.GetAtomicNum() == 6 and any(b.GetBondTypeAsDouble() == 2 for b in n.GetBonds())
        and any(x.IsInRing() and x.GetAtomicNum() == 6 for x in n.GetNeighbors()) for n in atom.GetNeighbors())


def _ring_amides(mol, inventory):
    """P-44.1.2.2: the amide groups on rings, when a chain between them has further amide groups, or ()."""
    groups = inventory.principal
    if any(g.kind != 'amide' for g in groups):
        return ()
    held = [g for g in groups if any(n.IsInRing() and n.GetAtomicNum() == 6
                                     for n in mol.GetAtomWithIdx(g.center).GetNeighbors())]
    return held if len(held) < len(groups) else ()


def _nitrogen_joints(mol, groups):
    """Amides, hydrazides and ureas joined through their outermost nitrogen atoms:
    N,N′-(ethane-1,2-diyl)diacetamide."""
    if not groups or len({g.kind for g in groups}) != 1 or groups[0].kind not in _NITROGEN_KINDS or not 2 <= len(groups) <= _MOST_UNITS:
        return None
    centers = [g.center for g in groups]
    joints = []
    for center in centers:
        others = set(centers) - {center}
        found = []
        for atom in mol.GetAtomWithIdx(center).GetNeighbors():
            previous, here = center, atom
            while (here.GetAtomicNum() == 7 and not here.IsInRing() and not here.GetFormalCharge()
                   and here.GetTotalValence() == 3 and order(mol, previous, here.GetIdx()) == 1):
                ahead = [n for n in here.GetNeighbors() if n.GetIdx() != previous
                         and others <= set(collect_subtree(mol, n.GetIdx(), here.GetIdx()))]
                if len(ahead) != 1:
                    break
                if groups[0].kind == 'hydrazide' and previous == center:
                    if ahead[0].GetAtomicNum() != 7:
                        return None
                    previous, here = here.GetIdx(), ahead[0]
                    continue
                if order(mol, here.GetIdx(), ahead[0].GetIdx()) == 1 and ahead[0].GetIdx() not in others:
                    found.append((here.GetIdx(), ahead[0].GetIdx()))
                break
        if len(found) != 1:
            return None
        joints.append(found[0])
    return joints


# ------------------------------------------------------------------- units

def _fragment(mol, Chem, atoms, root, marker, labels=None):
    """The unit capped at its joint by hydrogen, a halogen or a sulfo group."""
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx() if atom.GetIdx() in atoms else -1)
    if marker:
        cap = copy.AddAtom(Chem.Atom(marker))
        copy.AddBond(root, cap, Chem.BondType.SINGLE)
        if marker == 16:
            for kind in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
                copy.AddBond(cap, copy.AddAtom(Chem.Atom(8)), kind)
    else:
        atom = copy.GetAtomWithIdx(root)
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() + (1 if atom.GetNoImplicit() else 0))
    for idx in sorted(set(range(mol.GetNumAtoms())) - set(atoms), reverse=True):
        copy.RemoveAtom(idx)
    out = copy.GetMol()
    if Chem.SanitizeMol(out, catchErrors=True):
        return ''
    if labels:
        place = {a.GetIntProp('_source'): a.GetIdx() for a in out.GetAtoms() if a.HasProp('_source')}
        return configured_fragment(out, Chem, {place[i]: d for i, d in labels[0].items() if i in atoms},
                                   {frozenset(place[i] for i in pair): d for pair, d in labels[1].items()
                                    if pair <= atoms})
    return Chem.MolToSmiles(out)


def _configured_unit(mol, Chem, units, joints, has_group, labels):
    """(unit, front descriptors) when the units agree in all but those descriptors."""
    rows, fronts = [], []
    for atoms, (root, _connector) in zip(units, joints, strict=True):
        front = []
        rows.append(_unit_name(mol, Chem, atoms, root, has_group, labels, front))
        fronts.append(tuple(front))
    if rows[0] is None or any(row != rows[0] for row in rows):
        return None, ''
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    return rows[0], joined_front(fronts, len({ranks[root] for root, _c in joints}) == 1)


def _heterone(mol, atoms):
    """P-64.4: whether a ring heteroatom of the unit has =O, whose suffix 'one' is numbered before the joint."""
    from .ring_parents import _ring_heterones

    return bool(_ring_heterones(mol, frozenset(i for i in atoms if mol.GetAtomWithIdx(i).IsInRing())))


def _amide_at_joint(mol, Chem, atoms, root, labels):
    """P-15.3.2.1: the unit whose suffix nitrogen atom is the joint, for a unit with further nitrogen atoms, or ''.

    N-(2-amino-2-oxoethyl)acetamide names CH3-CO-NH-CH2-CO-NH2 without its joint. When that is the NH2 group,
    the unit is 2-acetamidoacetamide: a halogen atom at the joint has a locant N of the parent only there.
    """
    from .modified_acid_prefixes import _named as name_smiles

    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    marker = next((z for z in _HALOGENS if z not in present), 0)
    smiles = _fragment(mol, Chem, atoms, root, marker, labels) if marker else ''
    split = split_prefixes(split_front(name_smiles(smiles))[1]) if smiles else None
    if split is None or split[0].count(('N', _MARKER[marker])) != 1:
        return ''
    rest = [row for row in split[0] if row != ('N', _MARKER[marker])]
    head = format_prefixes(rest, hierarchical_enclosures=True)
    return head + ('-' if head and split[1][:1].isdigit() else '') + split[1]


def _unit_name(mol, Chem, atoms, root, has_group, labels=None, front=None):
    """(parent text, joint locant, substituted) of one unit."""
    from .modified_acid_prefixes import _named as name_smiles

    def _named(smiles):
        rows, name = split_front(name_smiles(smiles)) if smiles else ((), '')
        if front is not None:
            front.extend(rows)
        return name

    if mol.GetAtomWithIdx(root).GetAtomicNum() == 7 and not mol.GetAtomWithIdx(root).IsInRing():
        name = _named(_fragment(mol, Chem, atoms, root, 0, labels))
        split = split_prefixes(name)
        if split is None or not re.search(r'(?:amine|(?<!i)amide|hydrazide|urea)$', name) or re.search(
                r'(?:di|tri|tetra)(?:carbox)?(?:amide|hydrazide)$|sulfin', split[1]):
            return None
        locants = [loc for loc, _text in split[0]]
        if name.endswith('hydrazide'):
            # Each unit has the nitrogen locants N and N′; no other form shows which one is meant.
            return None if any(loc[0] == 'N' for loc in locants) else (name, 'N′', bool(split[0]))
        if name.endswith('urea') and name != 'urea':
            return None
        if name.endswith('amide') and sum(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in atoms) > 1:
            marked = _amide_at_joint(mol, Chem, atoms, root, labels)
            if not marked:
                return None
            if marked != name:
                name, split = marked, split_prefixes(marked)
        return name, 'N′′' if name.endswith('urea') else 'N', bool(split[0])
    if not has_group and not _heterone(mol, atoms):
        name = _named(_fragment(mol, Chem, atoms, root, 16, labels))
        match = re.fullmatch(r"(.+?)(?:-(\d+[a-z]?'*))?-?sulfonic acid", name)
        if match is None or 'sulf' in match[1]:
            return None
        # Double bonds of a cycloalkene are numbered before the joint (P-14.4).
        if not re.search(r'cyclo[a-z]+-[\d,]+-[a-z]*(?:ene|yne)$', match[1]):
            rows = split_prefixes(match[1])
            if re.fullmatch(r'1-azacyclo[a-z]+ane', match[1]):
                return match[1][2:], match[2] or '1', False  # bis(azacyclododecane), P-16.3.6
            return match[1], match[2] or '1', bool(rows and rows[0]) or re.match(r'[a-z(]+(?:o|yl)\)?benzene', match[1])
        if front:
            front.clear()           # the descriptors of the renumbered unit follow
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    marker = next((z for z in _HALOGENS if z not in present), 0)
    if not marker:
        return None
    name, word = _named(_fragment(mol, Chem, atoms, root, marker, labels)), _MARKER[marker]
    if name.startswith(word) and re.fullmatch(r'[a-z ]+', name):
        rest = name[len(word):]
        if rest in {'methanol', 'methanamine', 'methanethiol', 'methaneselenol'}:
            return rest, '', False  # P-14.3.4.6: a mononuclear parent hydride has no locants
        return (rest, '2', False) if rest in _ONE_PLACE else None
    split = split_prefixes(name)
    if split is None:
        return None
    rows, parent = split
    joints = [loc for loc, text in rows if text == word]
    if len(joints) != 1:
        return None
    rest = [row for row in rows if row[1] != word]
    head = format_prefixes(rest, hierarchical_enclosures=True)
    if any(text not in _DETACHABLE and re.search(r'\d', text) is None and '(' in text for _l, text in rest):
        return None
    return head + ('-' if head and parent[:1].isdigit() else '') + parent, joints[0], bool(rest)


# P-14.3.4.3: the parents whose hydrogen atoms are all alike take one prefix without a locant.
_ONE_PLACE = frozenset({'acetic acid', 'acetonitrile', 'propanedioic acid', 'butanedioic acid'})
_DETACHABLE = frozenset(_MARKER.values())


# ------------------------------------------------------------------ linker

def _segments(mol, path, systems):
    """Split a linker path into hetero atoms, ring systems and carbon runs."""
    ring_of = {i: s for s in systems for i in s}
    rows = []
    for idx in path:
        atom = mol.GetAtomWithIdx(idx)
        ring = ring_of.get(idx)
        if ring is not None:
            kind = ring
        elif atom.GetAtomicNum() == 6:
            kind = 'acyl' if _oxo(mol, atom) else 'carbon'
        else:
            kind = 'hetero'
        if rows and (rows[-1][0] == kind and kind != 'hetero' or {rows[-1][0], kind} == {'acyl', 'carbon'}):
            rows[-1][1].append(idx)
            if kind == 'acyl' or rows[-1][0] == 'acyl':
                rows[-1][0] = 'acyl' if kind == rows[-1][0] else 'mixed'
        elif rows and rows[-1][0] == 'mixed' and kind in {'acyl', 'carbon'} or (rows and kind == 'hetero' == rows[-1][0] and atom.GetAtomicNum() in {8, 16, 34, 52}
              and mol.GetAtomWithIdx(rows[-1][1][-1]).GetAtomicNum() == atom.GetAtomicNum()) or (
                  rows and kind == 'hetero' and _azine(mol, rows[-1][1][-1], idx)):
            rows[-1][1].append(idx)
        else:
            rows.append([kind, [idx]])
    return _replacement_runs(mol, rows)


def _replacement_runs(mol, rows):
    """P-51.4: four or more heterounits between carbon atoms make one 'a' chain, tetraoxatetradecane."""
    def plain(kind, atoms):
        return kind in {'carbon', 'hetero'} and all(
            a.GetDegree() == 2 and not a.IsInRing() and not a.GetFormalCharge()
            and a.GetTotalValence() == {6: 4, 7: 3}.get(a.GetAtomicNum(), 2)
            and (a.GetAtomicNum() == 6 or a.GetAtomicNum() in _HETERO)
            and all(b.GetBondTypeAsDouble() == 1 for b in a.GetBonds())
            for a in map(mol.GetAtomWithIdx, atoms))
    out, at = [], 0
    while at < len(rows):
        end = at
        while end < len(rows) and plain(*rows[end]):
            end += 1
        run = rows[at:end]
        lead = 0 if run and run[0][0] == 'carbon' else 1
        tail = len(run) if run and run[-1][0] == 'carbon' else len(run) - 1
        chain = run[lead:tail]
        size = sum(len(atoms) for _k, atoms in chain)
        if sum(kind == 'hetero' for kind, _a in chain) > 3 and size in ROOTS:
            out += [*run[:lead], ['chain', [i for _k, atoms in chain for i in atoms]], *run[tail:]]
        else:
            out += run
        at = end
        if at < len(rows):
            out.append(rows[at])
            at += 1
    return out


def _chain_word(mol, atoms, central):
    """The divalent 'a' chain, the atom nearest the centre first."""
    from .heterochain_parents import _A
    size, options = len(atoms), []
    for path, flipped in ((atoms, False), (atoms[::-1], True)):
        where = {}
        for place, idx in enumerate(path, 1):
            number = mol.GetAtomWithIdx(idx).GetAtomicNum()
            if number != 6:
                where.setdefault(number, []).append(place)
        rows = [(number, where[number]) for number in _A if number in where]
        if any(len(places) > 1 and len(places) not in MULT for _n, places in rows):
            return ''
        # P-22.2.3.2: heteroatoms low together, then in the order of the 'a' prefixes, then the unit.
        options.append((sorted(p for _n, places in rows for p in places), [places for _n, places in rows],
                        not flipped, rows))
    *_key_parts, unflipped, rows = min(options)
    text = '-'.join(','.join(map(str, places)) + '-' + (MULT[len(places)] if len(places) > 1 else '') + _A[number]
                    for number, places in rows)
    return f'{text}{ROOTS[size]}ane-' + (f'1,{size}' if central or unflipped else f'{size},1') + '-diyl'


def _azine(mol, first, second):
    """The two nitrogen atoms of C=N-N=C, one hydrazinediylidene group."""
    return all(a.GetAtomicNum() == 7 and a.GetDegree() == 2 and not a.IsInRing() and any(
        b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(a).GetAtomicNum() == 6 for b in a.GetBonds())
        for a in (mol.GetAtomWithIdx(first), mol.GetAtomWithIdx(second))) and order(mol, first, second) == 1


def _oxo(mol, atom):
    return any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() == 8
               and b.GetOtherAtom(atom).GetDegree() == 1 for b in atom.GetBonds())


def _hetero_word(mol, Chem, atoms, before, after):
    first = mol.GetAtomWithIdx(atoms[0])
    number = first.GetAtomicNum()
    if len(atoms) == 2 and number == 7:
        return 'hydrazinediylidene'
    if len(atoms) == 2:
        return {8: 'peroxy', 16: 'disulfanediyl', 34: 'diselanediyl', 52: 'ditellanediyl'}.get(number, '')
    if len(atoms) > 2 or number not in _HETERO and number != 15:
        return ''
    bonds = sorted(order(mol, atoms[0], n) for n in (before, after))
    extra = [n for n in first.GetNeighbors() if n.GetIdx() not in {before, after}]
    if number == 7:
        if first.GetTotalValence() != 3:
            return ''
        if bonds == [1, 2] and not extra:
            return 'azanylylidene'
        if bonds != [1, 1]:
            return ''
        if extra:
            from .modified_acid_names import arm_text
            text = arm_text(mol, Chem, extra[0].GetIdx(), atoms[0])
            if not text or extra[0].GetAtomicNum() != 6:
                return ''
            from .formatting import _prefix_needs_parentheses
            plain = text.isalpha() and not _prefix_needs_parentheses(text)
            return (text if plain else enclose_name_unit(text)) + 'azanediyl'
        return 'azanediyl'
    if number == 15:
        return _phosphoryl(mol, Chem, atoms[0], extra) if bonds == [1, 1] else ''
    if number == 16 and extra:
        oxygens = [n for n in extra if n.GetAtomicNum() == 8 and n.GetDegree() == 1
                   and order(mol, atoms[0], n.GetIdx()) == 2]
        if len(oxygens) != len(extra) or bonds != [1, 1]:
            return ''
        return {1: 'sulfinyl', 2: 'sulfonyl'}[len(extra)]
    return _HETERO[number] if bonds == [1, 1] and not extra and first.GetTotalValence() == 2 else ''


def _phosphoryl(mol, Chem, centre, extra):
    """P-67.1.4.1.1.2: the phosphorus atom of a linker with its oxo group and one other group, hydroxyphosphoryl."""
    from .heteroatom_prefixes import joined
    from .modified_acid_names import _arm_name

    oxo = [n for n in extra if n.GetAtomicNum() == 8 and n.GetDegree() == 1 and order(mol, centre, n.GetIdx()) == 2]
    rest = [n.GetIdx() for n in extra if n not in oxo]
    if len(oxo) != 1 or len(rest) != 1 or mol.GetAtomWithIdx(centre).IsInRing():
        return ''
    text = _arm_name(mol, Chem, rest[0], centre)
    return enclose_name_unit(joined([text]) + 'phosphoryl') if text else ''


def _carbon_word(mol, Chem, inner, outer, before, after):
    """A carbon or ring segment, inner locant first (ethane-2,1-diyl)."""
    from .polyester_names import _unit_with_locants
    bonds = order(mol, before, inner), order(mol, outer, after)
    if bonds == (2, 2):
        return _diylidene(mol, Chem.GetShortestPath(mol, inner, outer) if inner != outer else (inner,))
    if bonds != (1, 1):
        if inner != outer or mol.GetAtomWithIdx(inner).GetDegree() != 2:
            return ''
        return 'methanylylidene' if sorted(bonds) == [1, 2] else ''
    record = _LINKER.get()
    unit, maps = _unit_with_locants(mol, Chem, [(before, inner), (after, outer)], every=record is not None)
    if not unit:
        return ''
    members = _own(mol, [inner, outer], before, after) if record is not None else ()
    if inner == outer:
        if record is None:
            return _one_carbon(unit)
        place = re.search(r'-(\d+),\1-diyl$', unit)
        place = place[1] if place else '' if unit.endswith('methylene') else None
        return record.write(mol, _one_carbon(unit), {inner: place}, members)
    if not maps:
        return ''
    best = min(maps, key=lambda row: (_key(row[outer]), _key(row[inner])))
    if _key(best[inner]) < _key(best[outer]):
        flipped = _flip_chain(unit, best[outer])
        if flipped:
            size = int(best[outer]) + 1
            unit, best = flipped, {i: str(size - int(loc)) for i, loc in best.items() if str(loc).isdigit()}
    pair = f'{best[inner]},{best[outer]}'
    unit = re.sub(r"[\d,a-z']+(?=(?:\([\d,a-z'H]+\))?-(?:diyl|phenylene)$)", pair, unit)
    return unit if record is None else record.write(mol, unit, best, members)


def _diylidene(mol, path):
    """=CH-CH= is ethanediylidene, =CH-CH2-CH= propane-1,3-diylidene."""
    if len(path) not in ROOTS or any(mol.GetAtomWithIdx(i).GetDegree() != 2 or mol.GetAtomWithIdx(i).IsInRing()
                                     for i in path) or any(order(mol, a, b) != 1 for a, b in zip(path, path[1:])):
        return ''
    return f'{ROOTS[len(path)]}ane' + ('' if len(path) < 3 else f'-1,{len(path)}-') + 'diylidene'


def _flip_chain(unit, last):
    """Number a substituted alkane segment from its outer end; its chain must not go on beyond that."""
    match = re.fullmatch(r'(.+?)([a-z]+ane)-1,(\d+)-diyl', unit)
    split = split_prefixes(unit)
    if match is None or split is None or match[3] != str(last):
        return ''
    rows, parent = split
    if not rows or parent != f'{ROOTS.get(int(last))}ane-1,{last}-diyl' or not all(loc.isdigit() for loc, _t in rows):
        return ''
    return format_prefixes([(str(int(last) + 1 - int(loc)), text) for loc, text in rows],
                           hierarchical_enclosures=True) + parent


def _acyl_chain_word(mol, Chem, path, before, after):
    """A segment with one carbonyl end, -CO-CH2- as 2-oxoethane-2,1-diyl: locant 1 towards the unit (P-15.3.1.2.2.4)."""
    from .modified_acid_names import arm_text

    size, rows, located = len(path), [], {}
    if size not in ROOTS or any(order(mol, a, b) != 1 for a, b in zip((before, *path), (*path, after))):
        return ''
    for place, idx in zip(range(size, 0, -1), path):
        located[idx] = str(place)
        atom = mol.GetAtomWithIdx(idx)
        if atom.IsInRing():
            return ''
        for n in atom.GetNeighbors():
            if n.GetIdx() in {before, after, *path}:
                continue
            if order(mol, idx, n.GetIdx()) == 2:
                text = 'oxo' if n.GetAtomicNum() == 8 else ''
            elif idx in (path[0], path[-1]) and n.GetAtomicNum() == 6 and not n.IsInRing():
                return ''           # the chain of the segment would go on there
            else:
                text = arm_text(mol, Chem, n.GetIdx(), idx)
            if not text:
                return ''
            rows.append((str(place), text))
    unit = f'{format_prefixes(rows, hierarchical_enclosures=True)}{ROOTS[size]}ane-{size},1-diyl'
    record = _LINKER.get()
    return unit if record is None else record.write(mol, unit, located, _own(mol, [path[0], path[-1]], before, after))


def _key(locant):
    match = re.match(r'(\d*)(.*)', str(locant))
    return int(match[1] or 0), match[2]


def _word(mol, Chem, segment, before, after, central=False):
    kind, atoms = segment
    if kind == 'chain':
        return _chain_word(mol, atoms, central)
    if kind == 'hetero':
        return _hetero_word(mol, Chem, atoms, before, after)
    if kind == 'acyl' and len(atoms) == 1:
        return 'carbonyl'
    ends = [_oxo(mol, mol.GetAtomWithIdx(i)) for i in (atoms[0], atoms[-1])]
    if kind == 'acyl' or all(ends):
        return _acyl_core(mol, Chem, atoms, before, after)
    if any(ends):
        return _acyl_chain_word(mol, Chem, atoms, before, after)
    return _carbon_word(mol, Chem, atoms[0], atoms[-1], before, after)


def _central(mol, Chem, cuts, scope):
    """One multivalent group that holds every cut: (outside atom, inside atom)."""
    inside = [i for _o, i in cuts]
    if any(order(mol, o, i) != 1 for o, i in cuts):
        return ''
    if len(set(inside)) == 1 and mol.GetAtomWithIdx(inside[0]).GetAtomicNum() != 6:
        atom = mol.GetAtomWithIdx(inside[0])
        if len(cuts) == 3 and atom.GetAtomicNum() == 7 and atom.GetDegree() == 3:
            return 'nitrilo'
        return _hetero_word(mol, Chem, [inside[0]], *[o for o, _i in cuts]) if len(cuts) == 2 else ''
    if any(a.GetAtomicNum() != 6 and not (a.GetAtomicNum() == 7 and a.IsInRing() and a.GetTotalValence() == 3)
           for a in map(mol.GetAtomWithIdx, inside)):
        return ''
    if len(cuts) == 2 and inside[0] == inside[1] and mol.GetAtomWithIdx(inside[0]).GetDegree() == 3 and _oxo(
            mol, mol.GetAtomWithIdx(inside[0])):
        return 'carbonyl'
    if len(cuts) == 2 and {inside[0], inside[1]} == {
            i for i in scope if mol.GetAtomWithIdx(i).GetAtomicNum() == 6} and len(scope) == 4 and all(
            _oxo(mol, mol.GetAtomWithIdx(i)) for i in inside):
        return 'oxalyl'
    if any(_oxo(mol, mol.GetAtomWithIdx(i)) for i in inside):
        return ''
    from .acid_class_seniority import _multivalent_prefix
    if len(set(inside)) == 1 and len(cuts) == 3 and mol.GetAtomWithIdx(inside[0]).GetDegree() <= 4 and scope == {
            inside[0]}:
        return 'methanetriyl'
    record = _LINKER.get()
    if record is None:
        return _one_carbon(_multivalent_prefix(mol, Chem, cuts) or _substituted_carbon(mol, Chem, cuts))
    from .polyester_names import _unit_with_locants
    unit, maps = _unit_with_locants(mol, Chem, cuts, every=True)
    members = set(collect_subtree(mol, inside[0], cuts[0][0]))
    for outer, inner in cuts:
        members -= set(collect_subtree(mol, outer, inner))
    if unit and maps:
        ends = {i for _o, i in cuts}
        located = min(maps, key=lambda row: (sorted(_key(row[i]) for i in ends), sorted(
            (_key(loc), record.atoms.get(i, '')) for i, loc in row.items() if i in record.atoms), record.low_labels(row)))
        return record.write(mol, unit, located, members)
    return record.write(mol, unit, {}, members) if unit else ''


def _one_carbon(unit):
    """A single carbon atom takes no locants: (4-bromophenyl)fluoromethylene."""
    unit = re.sub(r'methane-1,1,1-triyl$', 'methanetriyl', unit)
    if not unit.endswith(('methylene', 'methanetriyl')):
        return unit
    text, depth, place = '', 0, 0
    while place < len(unit):
        ones = re.compile(r'-?1(?:,1)*-').match(unit, place) if depth == 0 else None
        if ones and (place == 0 or unit[place] == '-'):
            place = ones.end()
            # chloro(methoxy)methylene: without its locant the second prefix needs marks.
            word = re.compile(r'(?!fluoro|chloro|bromo|iodo|hydroxy)[a-z]+?(?=methylene$)').match(unit, place)
            if word and text:
                return f'{text}({word[0]})methylene'
            continue
        depth += (unit[place] in '([{') - (unit[place] in ')]}')
        text += unit[place]
        place += 1
    return text


def _substituted_carbon(mol, Chem, cuts):
    """A carbon atom whose substituents hold the lower-ranked groups of the class."""
    from .component_mapping import mapped_general_branch
    if len({i for _o, i in cuts}) != 1:
        return ''
    centre = mol.GetAtomWithIdx(cuts[0][1])
    if centre.IsInRing():
        return ''
    texts, valence = [], len(cuts) + centre.GetTotalNumHs()
    for atom in centre.GetNeighbors():
        if atom.GetIdx() in {o for o, _i in cuts}:
            continue
        valence += order(mol, atom.GetIdx(), centre.GetIdx())
        text, atoms = mapped_general_branch(mol, Chem, atom.GetIdx(), centre.GetIdx())
        if not text or set(atoms) != set(collect_subtree(mol, atom.GetIdx(), centre.GetIdx())):
            return ''
        texts.append(('1', text))
    if valence != 4 or not texts:
        return ''
    if len(cuts) not in {2, 3}:
        return ''
    return format_prefixes(texts, hierarchical_enclosures=True) + {2: 'methylene', 3: 'methanetriyl'}[len(cuts)]


def _plain_word(word):
    return re.fullmatch(r'[a-z]+', word) is not None and (
        not word.endswith('methylene') or word == 'methylene')


def _centre_and_arms(mol, Chem, joints, scope, systems):
    """(central group, words of one arm from the centre outward, number of arms), or None."""
    if _single_parent(mol, joints, scope, systems):
        name = _central(mol, Chem, joints, scope)
        if name:
            return name, [], 0
    if len(joints) > 2:
        return _hub(mol, Chem, joints, scope, systems)
    path = [i for i in Chem.GetShortestPath(mol, joints[0][0], joints[1][0])][1:-1]
    segments = _segments(mol, path, systems)
    if len(segments) == 1 and segments[0][0] == 'chain':
        return _chain_word(mol, path, True), [], 0
    if len(path) == 2 and len(scope) == 2 and len(segments) == 1 and segments[0][0] == 'hetero' and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() in {8, 16, 34, 52} for i in path):
        return _word(mol, Chem, segments[0], joints[0][0], joints[1][0]), [], 0  # P-63.3.1: disulfanediyl
    if len(segments) % 2 == 0 or len(segments) < 3:
        return None
    middle = len(segments) // 2
    flat = [joints[0][0], *path, joints[1][0]]
    half = segments[middle + 1:]
    words = _arm_words(mol, Chem, half, segments[middle][1][-1], joints[1][0])
    mirror = _arm_words(mol, Chem, [[k, a[::-1]] for k, a in segments[:middle]][::-1],
                        segments[middle][1][0], joints[0][0])
    core = segments[middle][1]
    before = flat[flat.index(core[0]) - 1]
    after = flat[flat.index(core[-1]) + 1]
    if words != mirror or not words:
        return None
    if segments[middle][0] in {'acyl', 'mixed'} and len(core) > 1:
        return _acyl_core(mol, Chem, core, before, after), words, 2
    if segments[middle][0] == 'chain':
        return _chain_word(mol, core, True), words, 2
    if segments[middle][0] == 'hetero' or order(mol, before, core[0]) != 1:
        return _word(mol, Chem, segments[middle], before, after), words, 2
    return _central(mol, Chem, [(before, core[0]), (after, core[-1])], _own(mol, core, before, after)), words, 2


def _carbon_part(mol, start, scope):
    """The acyclic carbon atoms of the linker joined to ``start``."""
    seen, pending = {start}, [start]
    while pending:
        for n in mol.GetAtomWithIdx(pending.pop()).GetNeighbors():
            if n.GetIdx() in scope and n.GetIdx() not in seen and n.GetAtomicNum() == 6 and not n.IsInRing():
                seen.add(n.GetIdx())
                pending.append(n.GetIdx())
    return seen


def _nested(mol, Chem, joints, scope, systems):
    """A central group whose equal arms each end in a group that holds several units.

    P-15.3.1.2: the arm is ethane-1,2-diyldinitrilo, or oxydi(pyridine-4,2,6-triyl)
    with the locant of the bond to the centre first.
    """
    distances = Chem.GetDistanceMatrix(mol)
    roots = [root for root, _c in joints]
    clusters = set()
    for root in roots:
        near = min(distances[root][r] for r in roots if r != root)
        clusters.add(frozenset(r for r in roots if r == root or distances[root][r] == near))
    size = len(next(iter(clusters)))
    if size < 2 or len(clusters) < 2 or any(len(c) != size for c in clusters) or size * len(clusters) != len(roots):
        return None
    ring_of = {i: s for s in systems for i in s}
    inner, words, taken = [], set(), set()
    for cluster in clusters:
        outsider = next(r for r in roots if r not in cluster)
        ends = [*sorted(cluster), outsider]
        nodes = [{ring_of.get(i, i) for i in Chem.GetShortestPath(mol, a, b)[1:-1]} for a, b in combinations(ends, 2)]
        shared = set.intersection(*nodes)
        if len(shared) != 1:
            return None
        hub = shared.pop()
        if not isinstance(hub, frozenset):
            hub = _carbon_part(mol, hub, scope) if mol.GetAtomWithIdx(hub).GetAtomicNum() == 6 else {hub}
        cuts, arms = [], []
        for end in ends:
            path = list(Chem.GetShortestPath(mol, end, min(hub)))
            first = next((n for n, i in enumerate(path) if i in hub), 0)
            if not first:
                return None
            cuts.append((path[first - 1], path[first]))
            if end != outsider:
                arm = path[1:first][::-1]
                arms.append(_arm_words(mol, Chem, _segments(mol, arm, systems), path[first], end) if arm else [])
                if arm and not arms[-1]:
                    return None
        inward = cuts.pop()
        word = _hub_word(mol, Chem, inward, cuts, scope)
        if not word or any(arm != arms[0] for arm in arms) or inward[0] not in scope:
            return None
        if arms[0]:
            word = _outward(word, arms[0], size)
        words.add(word)
        inner.append(inward[::-1])
        taken |= hub.union(*(collect_subtree(mol, o, i) for o, i in cuts))
    if len(words) != 1 or any(o in taken for _i, o in inner):
        return None
    found = _centre_and_arms(mol, Chem, inner, scope - taken, systems)
    return (found[0], [*found[1], words.pop()], len(inner)) if found and found[0] else None


def _hub_word(mol, Chem, inward, cuts, scope):
    """The group that holds several units, with the locant of its inward bond first."""
    if inward[1] == cuts[0][1] and len({i for _o, i in cuts}) == 1 and not mol.GetAtomWithIdx(inward[1]).IsInRing():
        whole = _own_atoms(mol, inward[1], [inward, *cuts])
        if mol.GetAtomWithIdx(inward[1]).GetAtomicNum() != 6 or len(whole) == 1:
            return _central(mol, Chem, [inward, *cuts], whole)
    if any(order(mol, o, i) != 1 or mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for o, i in (inward, *cuts)):
        return ''
    from .polyester_names import _unit_with_locants
    record = _LINKER.get()
    unit, maps = _unit_with_locants(mol, Chem, [inward, *cuts], every=record is not None)
    match = re.fullmatch(r"(.+?-)((?:\d+[a-z]?,)+\d+[a-z]?)(-(?:tri|tetra|penta)yl)", unit)
    if match is None or not maps:
        return ''
    rows = [(sorted((row[i] for _o, i in cuts), key=_key), row[inward[1]], row) for row in maps]
    outer, first, located = min(rows, key=lambda row: ([_key(loc) for loc in row[0]], _key(row[1])))
    unit = match[1] + ','.join([first, *outer]) + match[3]
    return record.write(mol, unit, located, _own_atoms(mol, inward[1], [inward, *cuts])) if record else unit


def _own_atoms(mol, centre, cuts):
    members = set(collect_subtree(mol, centre, cuts[0][0]))
    for outer, inner in cuts:
        members -= set(collect_subtree(mol, outer, inner))
    return members


def _substituted_replacement_chain(mol, Chem, joints, scope):
    """P-51.4.1.1: a divalent 'a' chain with substituents, such as
    3,7,13,17-tetraoxo-4,8,12,16-tetraazanonadecane-1,19-diyl, or ''.

    Sulfonic acid groups stand at its ends: they have the locants of the free valences."""
    from .modified_acid_prefixes import _named as name_smiles

    ends = [connector for _root, connector in joints]
    path = Chem.GetShortestPath(mol, *ends) if ends[0] != ends[1] else ()
    if sum(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in path) < 4 or any(
            mol.GetAtomWithIdx(i).IsInRing() for i in path) or any(
            mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in ends) or any(
            mol.GetAtomWithIdx(i).GetFormalCharge() for i in scope):
        return ''
    copy = Chem.RWMol(mol)
    for end in ends:
        cap = copy.AddAtom(Chem.Atom(16))
        copy.AddBond(end, cap, Chem.BondType.SINGLE)
        for kind in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            copy.AddBond(cap, copy.AddAtom(Chem.Atom(8)), kind)
    for i in sorted(set(range(mol.GetNumAtoms())) - set(scope), reverse=True):
        copy.RemoveAtom(i)
    chain = copy.GetMol()
    if Chem.SanitizeMol(chain, catchErrors=True):
        return ''
    match = re.fullmatch(rf'(.*(?:aza|oxa|thia)[a-z]+ane-1,{len(path)})-disulfonic acid',
                         name_smiles(Chem.MolToSmiles(chain)))
    return f'{match[1]}-diyl' if match else ''


def _linker_name(mol, Chem, joints, scope, systems, suffixed):
    """Return the name of the group that joins the units, or ''.

    Four or more units without suffixes are not all multiplied when a smaller
    set lies nearest to one central atom (P-51.3.2.2)."""
    found = _centre_and_arms(mol, Chem, joints, scope, systems)
    if (found is None or not found[0]) and suffixed and len(joints) >= 4:
        found = _nested(mol, Chem, joints, scope, systems)
    if not found or not found[0] or not all(found[1]):
        return _substituted_replacement_chain(mol, Chem, joints, scope) if len(joints) == 2 and suffixed else ''
    return _outward(*found) if found[1] else _one_carbon(found[0])


def joining_unit(mol, Chem, cuts, *, class_name=True):
    """The multivalent group between (outer atom, inner atom) bonds, as cited in polyesters, or ''.

    ``class_name`` tells that the name of a class follows, and no multiplied parent."""
    outside = frozenset().union(*(collect_subtree(mol, outer, inner) for outer, inner in cuts))
    scope = frozenset(range(mol.GetNumAtoms())) - outside
    if any(inner not in scope for _o, inner in cuts):
        return ''
    if len({inner for _o, inner in cuts}) == 1 and mol.GetAtomWithIdx(cuts[0][1]).GetAtomicNum() in {14, 32, 50, 82}:
        from .heteroatom_multiplicative import centre_word
        return centre_word(mol, Chem, cuts)
    name = _configured_joining_unit(mol, Chem, cuts, scope)
    if not name:
        systems = _ring_systems(mol)
        name = _linker_name(mol, Chem, cuts, scope, _paired(mol, Chem, scope, systems), True)
    return before_the_anion(name) if class_name else name


def before_the_anion(name):
    """P-65.6.3.3.4.2: in front of the anion the substituted centre has no marks, 2-methylpropane-1,3-diylbis(oxy...)."""
    end = _enclosed_end(name, 0) if name[:1] in {'(', '[', '{'} else 0
    if end and name[1:end - 1][-1:] == 'l' and re.search(r'-\d+(?:,\d+)+-[a-z]+yl$', name[1:end - 1]):
        name = name[1:end - 1] + name[end:]
    return name


def _configured_joining_unit(mol, Chem, cuts, scope):
    """The unit with the labels of its segments added to flat ones, numbered for their places (P-15.3.1.2.2.4), or ''."""
    if _LINKER.get() is not None or not any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in scope):
        return ''
    labels = Labels.of(mol, Chem)
    if labels is None:
        return ''
    record = Linker({i: d for i, d in labels[0].items() if i in scope},
                    {pair: d for pair, d in labels[1].items() if pair <= scope})
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    systems = _ring_systems(flat)
    token = _LINKER.set(record)
    try:
        name = _linker_name(flat, Chem, cuts, scope, _paired(flat, Chem, scope, systems), True)
    finally:
        _LINKER.reset(token)
    return name if record.complete() else ''


def _acyl_core(mol, Chem, atoms, before, after):
    """The acyl group of a dicarboxylic acid between two hetero atoms: butanedioyl, oxalyl."""
    first, last = atoms[0], atoms[-1]
    if first == last or not all(_oxo(mol, mol.GetAtomWithIdx(i)) for i in (first, last)) or any(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in (before, after)):
        return ''
    copy = Chem.RWMol(mol)
    for i in (first, last):
        copy.AddBond(i, copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    for i in sorted(set(range(mol.GetNumAtoms())) - _own(mol, atoms, before, after), reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    from .modified_acid_prefixes import _named
    name = _named(Chem.MolToSmiles(acid))
    if name == 'oxalic acid':
        return 'oxalyl'
    match = re.fullmatch(r'(\S+an)edioic acid', name)
    return match[1] + 'edioyl' if match else ''


def _outward(center, words, count):
    """Join the central group and its ``count`` equal arms."""
    center = _one_carbon(center)
    split = split_prefixes(split_front(center)[1])
    if split and split[0] or center.endswith((')methylene', ')azanediyl')) or (
            center.endswith('methylene') and center != 'methylene'):
        center = enclose_name_unit(center)
    if len(words) == 1 and words[0].endswith('methylene') and words[0] != 'methylene':
        return f'{center}{COMPLEX_MULT[count]}{enclose_name_unit(words[0])}'
    if words == ['nitrilo']:
        return f'{center}{MULT[count]}nitrilo'
    simple = len(words) == 1 and (words[0].endswith('phenylene') or re.fullmatch(
        r'(?:[a-z]+ane)-\d+,1-diyl|[a-z]+-\d+(?:,\d+)+-(?:di|tri|tetra)yl', words[0]) and words[0] != 'ethane-2,1-diyl')
    multiplier = MULT[count] if simple else COMPLEX_MULT[count]
    parts = []
    for word in words:
        plain = split_front(word)[1]
        rows = split_prefixes(plain)
        # P-15.3.1.2.2.4: a substituted segment is enclosed, bis[(1-chloroethane-2,1-diyl)oxy].
        bare = _plain_word(plain) or re.fullmatch(r"[a-z]+-[\d,']+-[a-z]+", plain) or plain[0].isdigit() and (
            len(words) == 1 or not rows or not rows[0])
        parts.append(word if bare and (not parts or plain == word) else enclose_name_unit(word))
    text = parts[0]
    for before, part in zip(parts, parts[1:]):
        # A locant next to a plain word is kept apart from it: oxy(2,1-phenylene).
        text += part if not part[0].isdigit() else f'({part})' if before.isalpha() else f'-{part}'
    return f'{center}{multiplier}({text})' if not re.search(r'[(\[{]', text) else (
        f'{center}{multiplier}{enclose_name_unit(text)}')


def _paired(mol, Chem, linker, systems):
    """Ring systems with two like ones of the linker read as one assembly: [1,1'-biphenyl]-4,4'-diyl."""
    inside = [s for s in systems if s <= linker]
    ring_of = {i: s for s in inside for i in s}
    near = {}
    for bond in mol.GetBonds():
        a, b = ring_of.get(bond.GetBeginAtomIdx()), ring_of.get(bond.GetEndAtomIdx())
        if a and b and a != b and bond.GetBondTypeAsDouble() == 1:
            near.setdefault(a, []).append(b)
            near.setdefault(b, []).append(a)
    pairs = {frozenset((a, b)) for a, rows in near.items() for b in rows
             if len(rows) == len(near[b]) == 1 and _ring_core(mol, Chem, a) == _ring_core(mol, Chem, b)}
    joined = {s for pair in pairs for s in pair}
    return [s for s in systems if s not in joined] + [a | b for a, b in map(tuple, pairs)]


def _phane_chain(mol, Chem, systems, barred=frozenset()):
    """P-52.2.5.1: four rings and seven nodes in one line make a phane; `barred` atoms are no nodes."""
    ring_of = {i: s for s in systems for i in s}
    for n, first in enumerate(systems):
        for second in systems[:n]:
            path = Chem.GetShortestPath(mol, min(first), min(second))
            rings = {ring_of[i] for i in path if i in ring_of}
            if not barred.isdisjoint(path):
                continue
            if len(rings) >= 4 and len(rings) + sum(i not in ring_of for i in path) >= 7:
                return True
    return False


def _own(mol, core, before, after):
    return set(collect_subtree(mol, core[0], before)) - set(collect_subtree(mol, after, core[-1]))


def _azo(mol, first, second):
    """Whether two one-atom segments are the group -N=N-."""
    pair = first[1] + second[1]
    return (first[0] == second[0] == 'hetero' and len(pair) == 2 and order(mol, *pair) == 2 and all(
        mol.GetAtomWithIdx(i).GetAtomicNum() == 7 and mol.GetAtomWithIdx(i).GetDegree() == 2
        and not mol.GetAtomWithIdx(i).GetFormalCharge() for i in pair))


def _arm_words(mol, Chem, segments, before, end):
    words, skipped = [], False
    for n, segment in enumerate(segments):
        after = segments[n + 1][1][0] if n + 1 < len(segments) else end
        if skipped:
            skipped, before = False, segment[1][-1]
            continue
        if n + 1 < len(segments) and _azo(mol, segment, segments[n + 1]):
            words.append('diazenediyl')         # P-68.3.1.3.2.2
            skipped, before = True, segment[1][-1]
            continue
        word = _word(mol, Chem, segment, before, after)
        if not word:
            return []
        words.append(word)
        before = segment[1][-1]
    return words


def _single_parent(mol, joints, scope, systems):
    """The joints lie on one carbon chain, one ring or one atom of the linker."""
    inside = {i for _o, i in joints}
    if len(inside) == 1:
        return True
    ring_of = {i: s for s in systems for i in s}
    rings = {ring_of.get(i) for i in inside}
    if len(rings) == 1 and None not in rings:
        return True
    if rings != {None}:
        return False
    first = min(inside)
    seen, pending = set(), [first]
    while pending:
        i = pending.pop()
        if i in seen:
            continue
        seen.add(i)
        pending += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                    if n.GetIdx() in scope and n.GetAtomicNum() == 6 and not n.IsInRing()]
    return inside <= seen


def _hub(mol, Chem, joints, scope, systems):
    """A central group with three or more identical arms."""
    from functools import reduce
    paths = [[*Chem.GetShortestPath(mol, joints[0][0], j[0])] for j in joints[1:]]
    shared = reduce(lambda a, b: a & b, (set(p) for p in paths))
    ring_of = {i: s for s in systems for i in s}
    hub = next((ring_of[i] for i in shared if i in ring_of), None)
    if hub is None:
        common = [i for i in paths[0] if i in shared]
        turning = common[-1]
        hub = {turning}
        if mol.GetAtomWithIdx(turning).GetAtomicNum() == 6:
            pending = [turning]
            while pending:
                i = pending.pop()
                for n in mol.GetAtomWithIdx(i).GetNeighbors():
                    if (n.GetIdx() in scope and n.GetIdx() not in hub and n.GetAtomicNum() == 6
                            and not n.IsInRing()):
                        hub.add(n.GetIdx())
                        pending.append(n.GetIdx())
    cuts, arms = [], []
    for root, _connector in joints:
        if root in hub:
            return None
        path = [*Chem.GetShortestPath(mol, root, next(iter(hub)))]
        first = next(n for n, i in enumerate(path) if i in hub)
        if not first:
            return None
        cuts.append((path[first - 1], path[first]))
        arm = path[1:first][::-1]
        if not arm or sum(kind == 'hetero' for kind, _a in _segments(mol, arm, systems)) > 4:
            return None
        arms.append(_arm_words(mol, Chem, _segments(mol, arm, systems), path[first], root))
    if any(arm != arms[0] or not arm for arm in arms):
        return None
    return _central(mol, Chem, cuts, scope), arms[0], len(joints)


# ---------------------------------------------------------------- decision

def _partial_joints(mol, Chem, inventory, systems, ranks):
    """Joints of identical ring units when further rings of the same rank remain, most units first.

    P-51.3 multiplies the units that are alike and leaves the other rings as
    substituents of the linker: 1,1'-[(4-chlorophenyl)methylene]dibenzene.
    """
    from .polyester_names import _ring_key

    groups = inventory.principal
    if not 3 <= len(systems) <= 8 or any(a.GetAtomicNum() in _SENIOR_HYDRIDES for a in mol.GetAtoms()):
        return
    ring_of = {i: s for s in systems for i in s}
    if groups:
        if len({g.kind for g in groups}) != 1 or groups[0].kind == 'amine':
            return
        cores, on_atom = {}, groups[0].kind in {'alcohol', 'phenol', 'thiol', 'selenol', 'ketone'}
        for group in groups:
            if on_atom and group.center not in ring_of and any(g.center in ring_of for g in groups):
                continue            # a hydroxymethyl group is no suffix of the ring
            hosts = [n.GetIdx() for n in mol.GetAtomWithIdx(group.center).GetNeighbors() if n.GetIdx() in ring_of]
            host = ring_of.get(group.center, ring_of[hosts[0]] if len(hosts) == 1 else None)
            if host is None:
                return
            cores.setdefault(host, []).append(group.center)
        most = max(map(len, cores.values()))
        top = [core for core, centers in cores.items() if len(centers) == most]
    else:
        top = systems
    seniority = {s: _ring_key(mol, min(s)) for s in top}             # P-44.2, also after the number of groups
    top = [s for s in top if seniority[s] == min(seniority.values())]
    if any(ring_of.get(b.GetBeginAtomIdx()) != ring_of.get(b.GetEndAtomIdx())
           and ring_of.get(b.GetBeginAtomIdx()) in top and ring_of.get(b.GetEndAtomIdx()) in top for b in mol.GetBonds()):
        return  # a ring assembly is the senior parent, P-44.2.1.2
    distances = Chem.GetDistanceMatrix(mol)
    for size in range(min(len(top), 4), 1, -1):
        choices = {}
        for chosen in combinations(top, size):
            joints = []
            for core in chosen:
                exits = _exits(mol, core, [s for s in chosen if s != core])
                if len(exits) != 1:
                    break
                joints.append(exits[0])
            if len(joints) == size:
                key = (tuple(sorted((ranks[root], ranks[c]) for root, c in joints)),
                       tuple(sorted(distances[a][b] for (a, _c), (b, _d) in combinations(joints, 2))))
                choices.setdefault(key, joints)
        yield choices.values()


def _most_equal_arms(mol, Chem, systems, joints, ranks):
    """P-45.1.2: symmetry-equivalent chain units of a polyacid, the most numerous sets first.

    The acids left over are substituents of the central group, as in
    2,2'-({2-[(carboxymethyl)amino]ethyl}azanediyl)diacetic acid (P-16.5.3).
    """
    if not 3 <= len(joints) <= 8 or any(root in s for root, _c in joints for s in systems):
        return []
    everything, units = frozenset(range(mol.GetNumAtoms())), {}
    for root, connector in joints:
        if order(mol, root, connector) != 1:
            return []
        atoms = everything - set(collect_subtree(mol, connector, root))
        units[root, connector] = _signature(mol, Chem, atoms, root)
    if len(set(units.values())) != 1:
        return []
    classes = {}
    for root, connector in joints:
        classes.setdefault((ranks[root], ranks[connector]), []).append((root, connector))
    rows = [sum(chosen, []) for n in range(1, len(classes)) for chosen in combinations(classes.values(), n)]
    return sorted((row for row in rows if 2 <= len(row) <= 6), key=len, reverse=True)


def _nearest_units(mol, Chem, inventory, systems):
    """P-51.3.2.2: with four or more like parents, those on one central atom are multiplied.

    The parents farther away are substituents of the multiplied ones, cited with
    the primes of the unit that holds them:
    a further acid arm stays a substituent of one of the multiplied acids.
    """
    groups, ring_of = inventory.principal, {i: s for s in systems for i in s}
    if len(groups) < 4 or len({g.kind for g in groups}) != 1 or groups[0].kind == 'amine':
        return ''
    cores = {}
    for group in groups:
        near = [group.center, *(n.GetIdx() for n in mol.GetAtomWithIdx(group.center).GetNeighbors())]
        host = next((ring_of[i] for i in near if i in ring_of), None)
        if host is None:
            return ''
        cores.setdefault(host, []).append(group.center)
    if len(cores) < 4 or len({len(v) for v in cores.values()}) != 1:
        return ''
    around = {}
    for core in cores:
        for idx in core:
            for n in mol.GetAtomWithIdx(idx).GetNeighbors():
                if n.GetIdx() not in ring_of:
                    around.setdefault(n.GetIdx(), []).append((idx, n.GetIdx(), core))
    most = max(map(len, around.values()), default=0)
    central = [rows for rows in around.values() if len(rows) == most]
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    free = [z for z in _HALOGENS if z not in present]
    if not 3 <= most <= 4 or len(central) != 1 or len(free) < 2:
        return ''
    rows = []
    for root, connector, core in central[0]:
        whole = frozenset(range(mol.GetNumAtoms())) - set(collect_subtree(mol, connector, root))
        outer = [(i, n.GetIdx()) for i in core for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() != connector
                 and n.GetIdx() not in core and any(c <= set(collect_subtree(mol, n.GetIdx(), i))
                                                    for c in cores if c != core)]
        bare = whole.difference(*(collect_subtree(mol, o, i) for i, o in outer))
        plain = _unit_name(mol, Chem, bare, root, True)
        if len(outer) > 1 or plain is None:
            return ''
        prefix = ()
        if outer:
            host, first = outer[0]
            from .modified_acid_names import arm_text
            text = arm_text(mol, Chem, first, host)
            place = _marked_locants(mol, Chem, bare, {root: free[0], host: free[1]})
            if not text or place is None or place[root] != plain[1]:
                return ''
            prefix = (place[host], text)
        rows.append((plain, prefix, _signature(mol, Chem, bare, root)))
    if len({(plain, signature) for plain, _p, signature in rows}) != 1 or not any(p for _n, p, _s in rows):
        return ''
    (parent, locant, substituted), _prefix, _s = rows[0]
    if substituted or not locant:
        return ''
    linker = frozenset(collect_subtree(mol, central[0][0][1], central[0][0][0])).difference(
        *(collect_subtree(mol, root, c) for root, c, _core in central[0]))
    joints = [(root, c) for root, c, _core in central[0]]
    bridge = _linker_name(mol, Chem, joints, linker, systems, True)
    if not bridge:
        return ''
    from .multiplicative_parent_extensions import _assembly_name
    prefixes = sorted((p for _n, p, _s in rows if p), key=lambda row: (_key(row[0]), row[1]))
    front = format_prefixes([(loc + "'" * n, text) for n, (loc, text) in enumerate(prefixes)],
                            hierarchical_enclosures=True)
    name = _assembly_name(parent, locant, bridge, most, simple_bridge=bridge in {'nitrilo', 'methanetriyl'})
    return front + ('-' if name[:1].isdigit() else '') + name


def _marked_locants(mol, Chem, atoms, markers):
    """Locants of the given atoms when each holds its own halogen marker, or None."""
    from .modified_acid_prefixes import _named
    copy = Chem.RWMol(mol)
    for root, number in markers.items():
        copy.AddBond(root, copy.AddAtom(Chem.Atom(number)), Chem.BondType.SINGLE)
    for idx in sorted(set(range(mol.GetNumAtoms())) - set(atoms), reverse=True):
        copy.RemoveAtom(idx)
    out = copy.GetMol()
    if Chem.SanitizeMol(out, catchErrors=True):
        return None
    split = split_prefixes(_named(Chem.MolToSmiles(out)))
    if split is None:
        return None
    found = {root: [loc for loc, text in split[0] if text == _MARKER[number]] for root, number in markers.items()}
    return {root: row[0] for root, row in found.items()} if all(len(row) == 1 for row in found.values()) else None


def _heterounits(mol, atoms):
    """P-51.4.1.1: the number of heterounits, among which -SS-, -OO- and -N=N- count once."""
    rows = {i for i in atoms if mol.GetAtomWithIdx(i).GetAtomicNum() not in {1, 6, *_HALOGENS}
            and not mol.GetAtomWithIdx(i).IsInRing()}
    pairs = [b for b in mol.GetBonds() if {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= rows
             and b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum()]
    return len(rows) - len(pairs)


def _assembled(mol, Chem, inventory, systems, joints, labels, partial=False):
    """(rank, ..., name) of the multiplicative name with these joints, or None."""
    if not joints or not 2 <= len(joints) <= _MOST_UNITS:
        return None
    units = []
    for root, connector in joints:
        if order(mol, root, connector) != 1:
            return None
        units.append(frozenset(range(mol.GetNumAtoms())) - set(collect_subtree(mol, connector, root)))
    if len({_signature(mol, Chem, atoms, root) for atoms, (root, _c) in zip(units, joints, strict=True)}) != 1:
        return None
    if len(units[0]) < 2 or any(a & b for n, a in enumerate(units) for b in units[:n]):
        return None
    linker = frozenset(range(mol.GetNumAtoms())) - frozenset().union(*units)
    if not linker or any(c not in linker for _r, c in joints):
        return None
    if not partial and any(g.center in linker for g in inventory.principal):
        return None
    core = next((_ring_core(mol, Chem, s) for s in systems if joints[0][0] in s), '')
    if core and any(c in s and core == _ring_core(mol, Chem, s) for _r, c in joints for s in systems):
        return None  # a ring assembly, P-28
    front = ''
    if labels:
        unit, front = _configured_unit(mol, Chem, units, joints, bool(inventory.principal), labels)
        if front is None or "'" in front and any(i in linker for i in labels[0]) and len(set(
                re.findall(r"[RSrs]", front))) > 1:
            return None
    else:
        unit = _unit_name(mol, Chem, units[0], joints[0][0], bool(inventory.principal))
    if unit is None:
        return None
    between = {i for (a, _c), (b, _d) in combinations(joints, 2) for i in Chem.GetShortestPath(mol, a, b)}
    hetero = _heterounits(mol, linker & between)
    from .linear_phane_links import held_by_a_phane, phane_bridge
    # The nitrogen atom of an amine suffix is no node of a phane.
    phane = len(systems) >= 4 and _phane_chain(
        mol, Chem, systems, frozenset(g.center for g in inventory.principal if g.kind == 'amine'))
    if not phane and hetero >= 4 and not _unit_on_ring(mol, joints[0][0]):
        return None  # P-51.4: a replacement chain is formed instead
    if phane and not held_by_a_phane(mol, systems, inventory, linker):
        return None
    record = None
    if labels:
        members = [i for atoms in units for i in atoms]
        record = Linker({i: d for i, d in labels[0].items() if i not in members},
                        {pair: d for pair, d in labels[1].items() if not any(pair <= atoms for atoms in units)})
    token, within = _LINKER.set(record), _WITHIN_LINKER.set(True)
    try:
        bridge = phane_bridge(mol, Chem, joints, labels, record) if phane else _linker_name(
            mol, Chem, joints, linker, _paired(mol, Chem, linker, systems) if inventory.principal else systems,
            bool(inventory.principal))
    finally:
        _LINKER.reset(token)
        _WITHIN_LINKER.reset(within)
    if not bridge or ' ' in bridge or record is not None and not record.complete():
        return None
    from .multiplicative_parent_extensions import _assembly_name
    parent, locant, substituted = unit
    name = front + _nitrogen_locants(locant, len(joints)) + _assembly_name(parent, locant, bridge, len(joints), simple_bridge=bridge in {'oxalyl', 'nitrilo'},
                          substituted=bool(substituted) or _FUSED.search(parent) is not None,
                                  mononuclear=not locant or locant in _NITROGEN_STEP)
    # P-45.1/P-45.2: most units, then units with substituents, then low locants.
    return -len(joints), not substituted, _key(locant), name


# Units with two nitrogen locants each: the joint of one unit, and the step to the next.
_NITROGEN_STEP = {'N′': 1, 'N′′': 0}


def _nitrogen_locants(locant, count):
    if locant not in _NITROGEN_STEP:
        return ''
    return ','.join('N' + '′' * (_NITROGEN_STEP[locant] + 2 * i) for i in range(count)) + '-'


def _beside_oxime_ether(mol, Chem):
    """The inventory of a molecule with C=N-O-N=C, in which a CH2 group stands for the oxygen atom."""
    copy, found = Chem.RWMol(mol), False
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 8 and atom.GetDegree() == 2 and not atom.IsInRing() and all(
                n.GetAtomicNum() == 7 and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetAtomicNum() == 6
                                              for b in n.GetBonds()) for n in atom.GetNeighbors()):
            copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(6)
            found = True
    if not found:
        return None
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return None
    from .extended_inventory import selection_inventory
    inventory = selection_inventory(plain)
    return inventory if inventory.principal else None


def _thioamides(mol, Chem):
    """P-66.1.4: the inventory of a molecule whose thioamides are ranked and joined as amides are, or None."""
    if mol.HasSubstructMatch(Chem.MolFromSmarts('[CX3](=[OX1])[#7]')):
        return None
    copy, swapped = Chem.RWMol(mol), set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 16 and atom.GetDegree() == 1 and atom.GetTotalNumHs() == 0:
            swapped.add(atom.GetNeighbors()[0].GetIdx())
            copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(8)
    plain = copy.GetMol()
    if not swapped or Chem.SanitizeMol(plain, catchErrors=True):
        return None
    from .extended_inventory import selection_inventory
    inventory = selection_inventory(plain)
    return inventory if inventory.principal and {g.kind for g in inventory.principal} == {'amide'} and {
        g.center for g in inventory.principal} == swapped else None


def _beside_ring_heterones(mol):
    """An empty inventory when =O on ring heteroatoms makes the only suffixes (P-64.4), or None."""
    from types import SimpleNamespace

    from .ring_parents import _ring_heterones, principal_groups
    ring_atoms = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.IsInRing())
    doubled = {group.center for group in _ring_heterones(mol, ring_atoms)}
    if len(doubled) < 2 or {group.center for group in principal_groups(mol, ring_atoms) or ()} != doubled:
        return None
    return SimpleNamespace(supported=True, principal=())


def _chain_aminium_only(mol):
    """P-73.5.1.2: whether every charge is a nitrogen atom that has the suffix 'aminium'."""
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    return len(charged) > 1 and not any(a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()) and all(
        a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1 and not a.IsInRing() and a.GetTotalDegree() == 4
        and all(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) for a in charged)


def multiplicative_decision(mol, Chem):
    from .shape_stereochemistry import has_shape
    if _WITHIN_LINKER.get():
        return None                 # the parts of a linker are prefixes, which no multiplicative name gives
    if (not 8 <= mol.GetNumHeavyAtoms() <= _MOST_ATOMS or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or _unmodelled(mol) and not _nitro_only(mol) and not _chain_aminium_only(mol)
            or has_shape(mol)):
        return None
    labels = None
    if any(int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        # Fast mode keeps the readable cis/trans form of its own writers.
        labels = Labels.of(mol, Chem) if inside_naming() else None
        if labels is None:
            return None
        mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    from .extended_inventory import selection_inventory
    inventory = selection_inventory(mol)
    if not inventory.supported:
        inventory = _beside_oxime_ether(mol, Chem) or _thioamides(mol, Chem) or _beside_ring_heterones(mol) or inventory
    if inventory.principal and all(g.kind == 'sulfamide' for g in inventory.principal):
        from .extended_inventory import beside_ring_sulfonyl_link
        inventory = beside_ring_sulfonyl_link(mol) or inventory
    if not inventory.supported:
        return None
    if not inventory.principal and len(set(ranks)) == len(ranks) and mol.GetRingInfo().NumRings() < 2:
        return None
    if inventory.principal and not 2 <= len(inventory.principal) <= _MOST_UNITS:
        return None
    if any(g.kind not in _KINDS for g in inventory.principal):
        return None
    systems = _ring_systems(mol)
    joints = _joints(mol, Chem, inventory, systems)
    row = _assembled(mol, Chem, inventory, systems, joints, labels)
    if row is None:
        row = _assembled(mol, Chem, inventory, systems, _nitrogen_joints(mol, inventory.principal), labels) or _assembled(
            mol, Chem, inventory, systems, _nitrogen_joints(mol, _ring_amides(mol, inventory)), labels, partial=True)
    if row is None and inventory.principal:
        row = _assembled(mol, Chem, inventory, systems, _short_chain_joints(mol, inventory, systems), labels)
    if row is None and joints and inventory.principal:
        for chosen in _most_equal_arms(mol, Chem, systems, joints, ranks):
            row = _assembled(mol, Chem, inventory, systems, chosen, labels, partial=True)
            if row is not None:
                break
    if row is None and labels is None:
        name = _nearest_units(mol, Chem, inventory, systems)
        row = (name,) if name else None
    if row is None:
        for choices in _partial_joints(mol, Chem, inventory, systems, ranks):
            rows = [_assembled(mol, Chem, inventory, systems, joints, labels, partial=True) for joints in choices]
            row = min((r for r in rows if r is not None), default=None)
            if row is not None:
                break
    if row is None:
        return None
    from .prefix_presentation import normalize_enclosing_marks
    name = normalize_enclosing_marks(row[-1])       # P-16.5.4
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'multiplicative', frozenset(g.center for g in inventory.principal), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
