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

from .branch_rules import collect_subtree
from .constants import MULT
from .formatting import COMPLEX_MULT, enclose_name_unit, format_prefixes
from .modified_acid_names import _nitro_only, _unmodelled, order, split_prefixes
from .naming_methods import MethodDecision

RULE = 'P-15.3/P-51.3'
_HETERO = {8: 'oxy', 16: 'sulfanediyl', 34: 'selanediyl', 52: 'tellanediyl', 7: 'azanediyl'}
_SENIOR_HYDRIDES = frozenset({5, 13, 14, 15, 31, 32, 33, 49, 50, 51, 81, 82, 83})
_HALOGENS = (9, 17, 35, 53)
_FUSED = re.compile(r"\[(?:[\d,:']+-)?[a-z][a-z,:'\d-]*\]")
_KINDS = frozenset({'acid', 'sulfonic-acid', 'sulfinic-acid', 'phosphonic-acid', 'amide', 'sulfonamide', 'nitrile',
                    'aldehyde', 'ketone', 'alcohol', 'phenol', 'thiol', 'selenol', 'amine'})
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
    """One (root, connector) per unit, or None."""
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
    if len({g.kind for g in groups}) != 1:
        return None
    if groups[0].kind == 'amine':
        return _amine_joints(mol, groups, ring_of)
    cores = {}
    for group in groups:
        center = group.center
        host = ring_of.get(center)
        if host is None:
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
        joints.append(found[0])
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


# ------------------------------------------------------------------- units

def _fragment(mol, Chem, atoms, root, marker):
    """The unit capped at its joint by hydrogen, a halogen or a sulfo group."""
    copy = Chem.RWMol(mol)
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
    return '' if Chem.SanitizeMol(out, catchErrors=True) else Chem.MolToSmiles(out)


def _unit_name(mol, Chem, atoms, root, has_group):
    """(parent text, joint locant, substituted) of one unit."""
    from .modified_acid_prefixes import _named
    if mol.GetAtomWithIdx(root).GetAtomicNum() == 7 and not mol.GetAtomWithIdx(root).IsInRing():
        name = _named(_fragment(mol, Chem, atoms, root, 0))
        return (name, 'N', bool(split_prefixes(name)[0])) if name.endswith('amine') and split_prefixes(name) else None
    if not has_group:
        name = _named(_fragment(mol, Chem, atoms, root, 16))
        match = re.fullmatch(r"(.+?)(?:-(\d+[a-z]?'*))?-?sulfonic acid", name)
        if match is None or 'sulf' in match[1]:
            return None
        rows = split_prefixes(match[1])
        return match[1], match[2] or '1', bool(rows and rows[0]) or re.match(r'[a-z(]+(?:o|yl)\)?benzene', match[1])
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    marker = next((z for z in _HALOGENS if z not in present), 0)
    if not marker:
        return None
    name, word = _named(_fragment(mol, Chem, atoms, root, marker)), _MARKER[marker]
    if name.startswith(word) and re.fullmatch(r'[a-z ]+', name):
        rest = name[len(word):]
        return (rest, '2', False) if rest in {'acetic acid', 'acetonitrile'} else None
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
              and mol.GetAtomWithIdx(rows[-1][1][-1]).GetAtomicNum() == atom.GetAtomicNum()):
            rows[-1][1].append(idx)
        else:
            rows.append([kind, [idx]])
    return rows


def _oxo(mol, atom):
    return any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() == 8
               and b.GetOtherAtom(atom).GetDegree() == 1 for b in atom.GetBonds())


def _hetero_word(mol, Chem, atoms, before, after):
    first = mol.GetAtomWithIdx(atoms[0])
    number = first.GetAtomicNum()
    if len(atoms) == 2:
        return {8: 'peroxy', 16: 'disulfanediyl', 34: 'diselanediyl', 52: 'ditellanediyl'}.get(number, '')
    if len(atoms) > 2 or number not in _HETERO:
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
            return (text if text.isalpha() else enclose_name_unit(text)) + 'azanediyl'
        return 'azanediyl'
    if number == 16 and extra:
        oxygens = [n for n in extra if n.GetAtomicNum() == 8 and n.GetDegree() == 1
                   and order(mol, atoms[0], n.GetIdx()) == 2]
        if len(oxygens) != len(extra) or bonds != [1, 1]:
            return ''
        return {1: 'sulfinyl', 2: 'sulfonyl'}[len(extra)]
    return _HETERO[number] if bonds == [1, 1] and not extra and first.GetTotalValence() == 2 else ''


def _carbon_word(mol, Chem, inner, outer, before, after):
    """A carbon or ring segment, inner locant first (ethane-2,1-diyl)."""
    from .polyester_names import _unit_with_locants
    bonds = order(mol, before, inner), order(mol, outer, after)
    if bonds != (1, 1):
        if inner != outer or mol.GetAtomWithIdx(inner).GetDegree() != 2:
            return ''
        return 'methanylylidene' if sorted(bonds) == [1, 2] else ''
    unit, maps = _unit_with_locants(mol, Chem, [(before, inner), (after, outer)])
    if not unit:
        return ''
    if inner == outer:
        return _methylene(unit)
    if not maps:
        return ''
    best = min(maps, key=lambda row: (_key(row[outer]), _key(row[inner])))
    if _key(best[inner]) < _key(best[outer]):
        flipped = _flip_chain(unit, best[outer])
        if flipped:
            unit, best = flipped, {inner: best[outer], outer: best[inner]}
    pair = f'{best[inner]},{best[outer]}'
    return re.sub(r"[\d,a-z']+(?=-(?:diyl|phenylene)$)", pair, unit)


def _methylene(unit):
    """(chloromethylene): the single carbon atom needs no locant."""
    return re.sub(r'^1-(?=[a-z([{])', '', unit) if unit.endswith('methylene') else unit


def _flip_chain(unit, last):
    """Number a substituted alkane segment from its outer end."""
    match = re.fullmatch(r'(.+?)([a-z]+ane)-1,(\d+)-diyl', unit)
    split = split_prefixes(unit)
    if match is None or split is None or match[3] != str(last):
        return ''
    rows, parent = split
    if not rows or not re.fullmatch(rf'[a-z]+ane-1,{last}-diyl', parent) or not all(
            loc.isdigit() for loc, _t in rows) or parent.startswith('cyclo'):
        return ''
    return format_prefixes([(str(int(last) + 1 - int(loc)), text) for loc, text in rows],
                           hierarchical_enclosures=True) + parent


def _key(locant):
    match = re.match(r'(\d*)(.*)', str(locant))
    return int(match[1] or 0), match[2]


def _word(mol, Chem, segment, before, after):
    kind, atoms = segment
    if kind == 'hetero':
        return _hetero_word(mol, Chem, atoms, before, after)
    if kind == 'acyl' and len(atoms) == 1:
        return 'carbonyl'
    if kind in {'acyl', 'mixed'}:
        return ''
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
    if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in inside):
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
    return _multivalent_prefix(mol, Chem, cuts)


def _plain_word(word):
    return re.fullmatch(r'[a-z]+', word) is not None and (
        not word.endswith('methylene') or word == 'methylene')


def _linker_name(mol, Chem, joints, scope, systems):
    """Return (bridge text, True when it is one simple word)."""
    one = _single_parent(mol, joints, scope, systems)
    if one:
        name = _central(mol, Chem, joints, scope)
        if name:
            return _methylene(name)
    if len(joints) == 2:
        path = [i for i in Chem.GetShortestPath(mol, joints[0][0], joints[1][0])][1:-1]
        segments = _segments(mol, path, systems)
        if len(segments) % 2 == 0 or len(segments) < 3:
            return ''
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
            return ''
        if segments[middle][0] == 'hetero' or order(mol, before, core[0]) != 1:
            center = _word(mol, Chem, segments[middle], before, after)
        else:
            center = _central(mol, Chem, [(before, core[0]), (after, core[-1])], _own(mol, core, before, after))
    else:
        found = _hub(mol, Chem, joints, scope, systems)
        if found is None:
            return ''
        center, words = found
    if not center or not all(words):
        return ''
    center = _methylene(center)
    if split_prefixes(center) and split_prefixes(center)[0] or center.endswith(')methylene') or (
            center.endswith('methylene') and center != 'methylene'):
        center = enclose_name_unit(center)
    if len(words) == 1 and words[0].endswith('methylene') and words[0] != 'methylene':
        return f'{center}{COMPLEX_MULT[len(joints)]}{enclose_name_unit(words[0])}'
    simple = len(words) == 1 and (words[0].endswith('phenylene') or re.fullmatch(
        r'(?:[a-z]+ane)-\d+,1-diyl', words[0]) and words[0] != 'ethane-2,1-diyl')
    multiplier = MULT[len(joints)] if simple else COMPLEX_MULT[len(joints)]
    parts = []
    for word in words:
        bare = _plain_word(word) or re.fullmatch(r"[a-z]+-[\d,']+-[a-z]+", word) or word[0].isdigit()
        parts.append(word if bare else enclose_name_unit(word))
    text = parts[0]
    for part in parts[1:]:
        text += ('-' if part[0].isdigit() else '') + part
    return f'{center}{multiplier}({text})' if not re.search(r'[(\[{]', text) else (
        f'{center}{multiplier}{enclose_name_unit(text)}')


def _phane_chain(mol, Chem, systems):
    """P-52.2.5.1: four rings and seven nodes in one line make a phane."""
    ring_of = {i: s for s in systems for i in s}
    for n, first in enumerate(systems):
        for second in systems[:n]:
            path = Chem.GetShortestPath(mol, min(first), min(second))
            rings = {ring_of[i] for i in path if i in ring_of}
            if len(rings) >= 4 and len(rings) + sum(i not in ring_of for i in path) >= 7:
                return True
    return False


def _own(mol, core, before, after):
    return set(collect_subtree(mol, core[0], before)) - set(collect_subtree(mol, after, core[-1]))


def _arm_words(mol, Chem, segments, before, end):
    words = []
    for n, segment in enumerate(segments):
        after = segments[n + 1][1][0] if n + 1 < len(segments) else end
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
        if not arm or sum(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in arm) > 4:
            return None
        arms.append(_arm_words(mol, Chem, _segments(mol, arm, systems), path[first], root))
    if any(arm != arms[0] or not arm for arm in arms):
        return None
    return _central(mol, Chem, cuts, scope), arms[0]


# ---------------------------------------------------------------- decision

def multiplicative_decision(mol, Chem):
    if (not 8 <= mol.GetNumHeavyAtoms() <= 110 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or _unmodelled(mol) and not _nitro_only(mol)
            or any(int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    from .extended_inventory import selection_inventory
    inventory = selection_inventory(mol)
    if not inventory.supported:
        return None
    if not inventory.principal and len(set(ranks)) == len(ranks) and mol.GetRingInfo().NumRings() < 2:
        return None
    if inventory.principal and not 2 <= len(inventory.principal) <= 8:
        return None
    if any(g.kind not in _KINDS for g in inventory.principal):
        return None
    systems = _ring_systems(mol)
    joints = _joints(mol, Chem, inventory, systems)
    if not joints or not 2 <= len(joints) <= 4:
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
    if any(g.center in linker for g in inventory.principal):
        return None
    core = next((_ring_core(mol, Chem, s) for s in systems if joints[0][0] in s), '')
    if core and any(c in s and core == _ring_core(mol, Chem, s) for _r, c in joints for s in systems):
        return None  # a ring assembly, P-28
    unit = _unit_name(mol, Chem, units[0], joints[0][0], bool(inventory.principal))
    if unit is None:
        return None
    hetero = [i for i in linker if mol.GetAtomWithIdx(i).GetAtomicNum() not in {1, 6, *_HALOGENS}]
    if len(hetero) >= 4 and not any(joints[0][0] in s for s in systems):
        return None  # P-51.4: a replacement chain is formed instead
    if len(systems) >= 4 and _phane_chain(mol, Chem, systems):
        return None
    bridge = _linker_name(mol, Chem, joints, linker, systems)
    if not bridge or ' ' in bridge:
        return None
    from .multiplicative_parent_extensions import _assembly_name
    parent, locant, substituted = unit
    name = _assembly_name(parent, locant, bridge, len(joints), simple_bridge=bridge in {'oxalyl', 'nitrilo'},
                          substituted=bool(substituted) or _FUSED.search(parent) is not None)
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'multiplicative', frozenset(g.center for g in inventory.principal), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
