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
from .modified_acid_names import _nitro_only, _unmodelled, order, split_prefixes
from .multiplicative_configuration import Linker, configured_fragment, joined_front, labels_of, split_front
from .naming_methods import MethodDecision
from .output_typography import inside_naming

RULE = 'P-15.3/P-51.3'
_LINKER = ContextVar('nispo_multiplicative_linker', default=None)
_HETERO = {8: 'oxy', 16: 'sulfanediyl', 34: 'selanediyl', 52: 'tellanediyl', 7: 'azanediyl'}
_SENIOR_HYDRIDES = frozenset({5, 13, 14, 15, 31, 32, 33, 49, 50, 51, 81, 82, 83})
_HALOGENS = (9, 17, 35, 53)
_FUSED = re.compile(r"\[(?:[\d,:']+-)?[a-z][a-z,:'\d-]*\]")
_KINDS = frozenset({'acid', 'sulfonic-acid', 'sulfinic-acid', 'phosphonic-acid', 'amide', 'sulfonamide', 'nitrile',
                    'aldehyde', 'ketone', 'alcohol', 'phenol', 'thiol', 'selenol', 'amine', 'hydrazide', 'urea'})
_NITROGEN_KINDS = frozenset({'amide', 'sulfonamide', 'hydrazide', 'urea'})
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
        (_root, connector), kind = found
        if kind == 'chain' and connector not in ring_of and mol.GetAtomWithIdx(connector).GetAtomicNum() == 6:
            return None  # the chain goes on and holds more groups itself, P-44.1.1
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


def _nitrogen_joints(mol, inventory):
    """Amides, hydrazides and ureas joined through their outermost nitrogen atoms:
    N,N′-(ethane-1,2-diyl)diacetamide."""
    groups = inventory.principal
    if len({g.kind for g in groups}) != 1 or groups[0].kind not in _NITROGEN_KINDS or not 2 <= len(groups) <= 4:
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
        return name, 'N′′' if name.endswith('urea') else 'N', bool(split[0])
    if not has_group:
        name = _named(_fragment(mol, Chem, atoms, root, 16, labels))
        match = re.fullmatch(r"(.+?)(?:-(\d+[a-z]?'*))?-?sulfonic acid", name)
        if match is None or 'sulf' in match[1]:
            return None
        # Double bonds of a cycloalkene are numbered before the joint (P-31.1.4.3.1).
        if labels or not re.search(r'cyclo[a-z]+-[\d,]+-[a-z]*(?:ene|yne)$', match[1]):
            rows = split_prefixes(match[1])
            return match[1], match[2] or '1', bool(rows and rows[0]) or re.match(r'[a-z(]+(?:o|yl)\)?benzene', match[1])
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    marker = next((z for z in _HALOGENS if z not in present), 0)
    if not marker:
        return None
    name, word = _named(_fragment(mol, Chem, atoms, root, marker, labels)), _MARKER[marker]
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
              and mol.GetAtomWithIdx(rows[-1][1][-1]).GetAtomicNum() == atom.GetAtomicNum()) or (
                  rows and kind == 'hetero' and _azine(mol, rows[-1][1][-1], idx)):
            rows[-1][1].append(idx)
        else:
            rows.append([kind, [idx]])
    return rows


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
    if bonds == (2, 2):
        return _diylidene(mol, Chem.GetShortestPath(mol, inner, outer) if inner != outer else (inner,))
    if bonds != (1, 1):
        if inner != outer or mol.GetAtomWithIdx(inner).GetDegree() != 2:
            return ''
        return 'methanylylidene' if sorted(bonds) == [1, 2] else ''
    unit, maps = _unit_with_locants(mol, Chem, [(before, inner), (after, outer)])
    if not unit:
        return ''
    record = _LINKER.get()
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
            unit, best = flipped, {inner: best[outer], outer: best[inner]}
    pair = f'{best[inner]},{best[outer]}'
    unit = re.sub(r"[\d,a-z']+(?=-(?:diyl|phenylene)$)", pair, unit)
    return unit if record is None else record.write(mol, unit, best, members)


def _diylidene(mol, path):
    """=CH-CH= is ethanediylidene, =CH-CH2-CH= propane-1,3-diylidene."""
    if len(path) not in ROOTS or any(mol.GetAtomWithIdx(i).GetDegree() != 2 or mol.GetAtomWithIdx(i).IsInRing()
                                     for i in path) or any(order(mol, a, b) != 1 for a, b in zip(path, path[1:])):
        return ''
    return f'{ROOTS[len(path)]}ane' + ('' if len(path) < 3 else f'-1,{len(path)}-') + 'diylidene'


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
    record = _LINKER.get()
    if record is None:
        return _one_carbon(_multivalent_prefix(mol, Chem, cuts) or _substituted_carbon(mol, Chem, cuts))
    from .polyester_names import _unit_with_locants
    unit, maps = _unit_with_locants(mol, Chem, cuts)
    members = set(collect_subtree(mol, inside[0], cuts[0][0]))
    for outer, inner in cuts:
        members -= set(collect_subtree(mol, outer, inner))
    if unit and maps:
        located = min(maps, key=lambda row: sorted((_key(loc), record.atoms.get(i, '')) for i, loc in row.items()))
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
    texts = []
    for atom in centre.GetNeighbors():
        if atom.GetIdx() in {o for o, _i in cuts}:
            continue
        text, atoms = mapped_general_branch(mol, Chem, atom.GetIdx(), centre.GetIdx())
        if not text or set(atoms) != set(collect_subtree(mol, atom.GetIdx(), centre.GetIdx())):
            return ''
        texts.append(('1', text))
    if len(texts) + len(cuts) + centre.GetTotalNumHs() != 4 or not texts:
        return ''
    if len(cuts) not in {2, 3}:
        return ''
    return format_prefixes(texts, hierarchical_enclosures=True) + {2: 'methylene', 3: 'methanetriyl'}[len(cuts)]


def _plain_word(word):
    return re.fullmatch(r'[a-z]+', word) is not None and (
        not word.endswith('methylene') or word == 'methylene')


def _linker_name(mol, Chem, joints, scope, systems):
    """Return (bridge text, True when it is one simple word)."""
    one = _single_parent(mol, joints, scope, systems)
    if one:
        name = _central(mol, Chem, joints, scope)
        if name:
            return _one_carbon(name)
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
    center = _one_carbon(center)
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
        plain = split_front(word)[1]
        bare = _plain_word(plain) or re.fullmatch(r"[a-z]+-[\d,']+-[a-z]+", plain) or plain[0].isdigit()
        parts.append(word if bare else enclose_name_unit(word))
    text = parts[0]
    for part in parts[1:]:
        text += ('-' if part[0].isdigit() else '') + part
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

def _partial_joints(mol, Chem, inventory, systems, ranks):
    """Joints of identical ring units when further rings of the same rank remain, most units first.

    P-51.3 multiplies the units that are alike and leaves the other rings as
    substituents of the linker: 1,1'-[(4-chlorophenyl)methylene]dibenzene.
    """
    groups = inventory.principal
    if not 3 <= len(systems) <= 8 or any(a.GetAtomicNum() in _SENIOR_HYDRIDES for a in mol.GetAtoms()):
        return
    ring_of = {i: s for s in systems for i in s}
    if groups:
        if len({g.kind for g in groups}) != 1 or groups[0].kind == 'amine':
            return
        cores = {}
        for group in groups:
            hosts = [n.GetIdx() for n in mol.GetAtomWithIdx(group.center).GetNeighbors() if n.GetIdx() in ring_of]
            host = ring_of.get(group.center, ring_of[hosts[0]] if len(hosts) == 1 else None)
            if host is None:
                return
            cores.setdefault(host, []).append(group.center)
        most = max(map(len, cores.values()))
        top = [core for core, centers in cores.items() if len(centers) == most]
    else:
        from .polyester_names import _ring_key
        seniority = {s: _ring_key(mol, min(s)) for s in systems}
        top = [s for s in systems if seniority[s] == min(seniority.values())]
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


def _assembled(mol, Chem, inventory, systems, joints, labels, partial=False):
    """(rank, ..., name) of the multiplicative name with these joints, or None."""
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
    hetero = [i for i in linker if mol.GetAtomWithIdx(i).GetAtomicNum() not in {1, 6, *_HALOGENS}
              and not mol.GetAtomWithIdx(i).IsInRing()]
    if len(hetero) >= 4 and not any(joints[0][0] in s for s in systems):
        return None  # P-51.4: a replacement chain is formed instead
    if len(systems) >= 4 and _phane_chain(mol, Chem, systems):
        return None
    record = None
    if labels:
        members = [i for atoms in units for i in atoms]
        record = Linker({i: d for i, d in labels[0].items() if i not in members},
                        {pair: d for pair, d in labels[1].items() if not any(pair <= atoms for atoms in units)})
    token = _LINKER.set(record)
    try:
        bridge = _linker_name(mol, Chem, joints, linker,
                              _paired(mol, Chem, linker, systems) if inventory.principal else systems)
    finally:
        _LINKER.reset(token)
    if not bridge or ' ' in bridge or record is not None and not record.complete():
        return None
    from .multiplicative_parent_extensions import _assembly_name
    parent, locant, substituted = unit
    name = front + _nitrogen_locants(locant, len(joints)) + _assembly_name(parent, locant, bridge, len(joints), simple_bridge=bridge in {'oxalyl', 'nitrilo'},
                          substituted=bool(substituted) or _FUSED.search(parent) is not None,
                                  mononuclear=locant in _NITROGEN_STEP)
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


def multiplicative_decision(mol, Chem):
    from .shape_stereochemistry import has_shape
    if (not 8 <= mol.GetNumHeavyAtoms() <= 110 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or _unmodelled(mol) and not _nitro_only(mol)
            or has_shape(mol)):
        return None
    labels = None
    if any(int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        # Fast mode keeps the readable cis/trans form of its own writers.
        labels = labels_of(mol, Chem) if inside_naming() else None
        if labels is None:
            return None
        mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    from .extended_inventory import selection_inventory
    inventory = selection_inventory(mol)
    if not inventory.supported:
        inventory = _beside_oxime_ether(mol, Chem) or inventory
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
    row = _assembled(mol, Chem, inventory, systems, joints, labels)
    if row is None:
        row = _assembled(mol, Chem, inventory, systems, _nitrogen_joints(mol, inventory), labels)
    if row is None:
        for choices in _partial_joints(mol, Chem, inventory, systems, ranks):
            rows = [_assembled(mol, Chem, inventory, systems, joints, labels, partial=True) for joints in choices]
            row = min((r for r in rows if r is not None), default=None)
            if row is not None:
                break
    if row is None:
        return None
    name = row[-1]
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'multiplicative', frozenset(g.center for g in inventory.principal), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
