"""Hydride names and all tied numberings of one ring or ring system.

A *unit* is a monocycle, a fused system or a von Baeyer system without spiro
atoms. Spiro names, ring assemblies, phanes and plain polycyclic parents are
all written from units, so the same component keeps the same name and the same
numbering choices in each of them.

Two kinds are distinguished because they state hydrogenation differently
(P-31.1.4): a mancude unit takes indicated hydrogen and 'hydro' prefixes, a
saturated unit takes 'ene' and 'yne' endings.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from itertools import combinations
import re

from .constants import MULT, ROOTS

# P-15.1/Table 2.4 citation order, 'a' prefix and standard bonding number.
HETERO = {17: ('chlora', 1), 35: ('broma', 1), 53: ('ioda', 1),
          8: ('oxa', 2), 16: ('thia', 2), 34: ('selena', 2), 52: ('tellura', 2),
          7: ('aza', 3), 15: ('phospha', 3), 33: ('arsa', 3), 51: ('stiba', 3), 83: ('bisma', 3),
          14: ('sila', 4), 32: ('germa', 4), 50: ('stanna', 4), 82: ('plumba', 4),
          5: ('bora', 3), 13: ('alumina', 3), 31: ('galla', 3), 49: ('inda', 3), 81: ('thalla', 3)}
ORDER = {number: i for i, number in enumerate(HETERO)}
_HYDRIDE = {14: 'silane', 32: 'germane', 50: 'stannane', 82: 'plumbane', 15: 'phosphane',
            33: 'arsane', 51: 'stibane', 83: 'bismuthane', 7: 'azane', 16: 'sulfane',
            34: 'selane', 52: 'tellane', 5: 'borane'}
_SIX_INE = {8, 16, 34, 52, 83, 7, 14, 32, 50, 82}
_SIX_ANE = {8, 16, 34, 52, 83}
# P-22.2.1: (size, ((element, positions), ...)) -> mancude and saturated names.
_RETAINED = {
    (5, ((8, (1,)),)): ('furan', ''), (5, ((16, (1,)),)): ('thiophene', ''),
    (5, ((34, (1,)),)): ('selenophene', ''), (5, ((52, (1,)),)): ('tellurophene', ''),
    (5, ((7, (1,)),)): ('pyrrole', 'pyrrolidine'),
    (5, ((7, (1, 2)),)): ('pyrazole', 'pyrazolidine'),
    (5, ((7, (1, 3)),)): ('imidazole', 'imidazolidine'),
    (6, ((7, (1,)),)): ('pyridine', 'piperidine'),
    (6, ((7, (1, 2)),)): ('pyridazine', ''), (6, ((7, (1, 3)),)): ('pyrimidine', ''),
    (6, ((7, (1, 4)),)): ('pyrazine', 'piperazine'),
    (6, ((8, (1,)),)): ('pyran', ''), (6, ((16, (1,)),)): ('thiopyran', ''),
    (6, ((34, (1,)),)): ('selenopyran', ''), (6, ((52, (1,)),)): ('telluropyran', ''),
    (6, ((8, (1,)), (7, (4,)))): ('', 'morpholine'),
    (6, ((16, (1,)), (7, (4,)))): ('', 'thiomorpholine'),
    (6, ((34, (1,)), (7, (4,)))): ('', 'selenomorpholine'),
    (6, ((52, (1,)), (7, (4,)))): ('', 'telluromorpholine'),
}


@dataclass(frozen=True, slots=True)
class Unit:
    name: str                  # hydride without 'a' prefixes and lambda marks
    mancude: bool
    numberings: tuple          # rows of ((atom, locant), ...)
    replacements: bool         # whether heteroatoms still need 'a' prefixes
    kind: str                  # 'monocycle', 'fused' or 'von-baeyer'
    rings: int
    seniority: tuple = ()      # P-44.2.2.2.5 for von Baeyer units
    marks: tuple = ()          # atoms with a nonstandard bonding number
    skeletal: tuple = ()       # numberings before heteroatoms decide (P-24.3.4)
    bridge: tuple = ()         # atoms of the bridges of a bridged fused system
    spent: tuple = ()          # bridgeheads that hold a double bond to a bridge
    vague: frozenset = frozenset()   # bridge atoms whose locants are not settled
    open: tuple = ()           # atoms of bridge rings that take hydro prefixes
    filled: tuple = ()         # those that the word of the bridge leaves without a double bond
    alternatives: tuple = ()   # units whose bridges are other atoms of the same skeleton


@dataclass(frozen=True, slots=True)
class CoreGraph:
    """Elements, bonding numbers and ring bonds of one unit."""

    atoms: tuple
    numbers: dict
    bonding: dict
    edges: tuple


RING_ION = '_ring_ion'   # marks ring atoms whose charge the parent name states
RING_ONIUM = '_ring_onium'   # marks ring atoms with one bond more than the hydride, which takes 'ium' (P-73.4)
RING_IDE = '_ring_ide'   # marks ring atoms that lost a hydron, which take 'ide' (P-72.2.2.1)
AMINE_OXIDE = '_amine_oxide'   # marks both atoms of the oxide R3N+-O- that the class name states


def core_graph(mol, atoms):
    atoms = tuple(sorted(atoms))
    inside = set(atoms)
    numbers, bonding = {}, {}
    for i in atoms:
        atom = mol.GetAtomWithIdx(i)
        numbers[i] = atom.GetAtomicNum()
        bonding[i] = atom.GetTotalValence()
        if atom.HasProp(RING_ION):
            # An 'ylium' centre is the hydride of the next bonding number without H-;
            # a 'uide' centre is the standard hydride with an added H-.
            bonding[i] += atom.GetFormalCharge()
        if atom.HasProp(AMINE_OXIDE) or atom.HasProp(RING_ONIUM):
            bonding[i] -= 1
        if atom.HasProp(RING_IDE):
            bonding[i] += 1
        if (numbers[i] != 6 and numbers[i] not in HETERO
                or atom.GetFormalCharge() and not any(
                    map(atom.HasProp, (RING_ION, RING_ONIUM, RING_IDE, AMINE_OXIDE)))
                or atom.GetNumRadicalElectrons()):
            return None
    edges = tuple((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds()
                  if bond.GetBeginAtomIdx() in inside and bond.GetEndAtomIdx() in inside and bond.IsInRing())
    return CoreGraph(atoms, numbers, bonding, edges)


def nonstandard(core):
    """Atoms cited with the lambda convention (P-14.1)."""
    return {i: core.bonding[i] for i in core.atoms
            if core.numbers[i] != 6 and core.bonding[i] != HETERO[core.numbers[i]][1]}


def lowest(rows, key):
    rows = list(rows)
    if not rows:
        return ()
    best = min(map(key, rows))
    return tuple(row for row in rows if key(row) == best)


def hetero_key(numbers, locants):
    """P-14.4(b)/P-23.3.1: heteroatoms as one set, then in citation order."""
    places = [(ORDER[numbers[i]], loc) for i, loc in locants if numbers[i] != 6]
    return (tuple(sorted(loc for _, loc in places)), tuple(sorted(places)))


def lambda_key(core, locants):
    """P-14.4(c)-style: low locants for the higher bonding numbers."""
    marks = nonstandard(core)
    return (tuple(sorted(loc for i, loc in locants if i in marks)),
            tuple(loc for _, loc in sorted((-marks[i], loc) for i, loc in locants if i in marks)))


def replacement_text(core, located):
    """'2λ5,3-diarsa' style prefixes in citation order for (atom, text, sort key) rows."""
    marks = nonstandard(core)
    groups = {}
    for i, text, key in located:
        if core.numbers[i] != 6:
            groups.setdefault(core.numbers[i], []).append((key, text, marks.get(i)))
    return join_replacements(groups)


def join_replacements(groups):
    parts = []
    for number in sorted(groups, key=ORDER.get):
        rows = sorted(groups[number])
        multiplier = '' if len(rows) == 1 else MULT.get(len(rows))
        if multiplier is None:
            return None
        parts.append(','.join(text + (f'lambda{mark}' if mark else '') for _, text, mark in rows)
                     + '-' + multiplier + HETERO[number][0])
    return '-'.join(parts)


def _orientations(cycle):
    for start in range(len(cycle)):
        for step in (1, -1):
            yield tuple(cycle[(start + step * k) % len(cycle)] for k in range(len(cycle)))


def _cycle(core):
    neighbors = {i: [] for i in core.atoms}
    for a, b in core.edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    if any(len(row) != 2 for row in neighbors.values()):
        return None
    path = [core.atoms[0], neighbors[core.atoms[0]][0]]
    while True:
        following = [i for i in neighbors[path[-1]] if i != path[-2]]
        if following[0] == path[0]:
            return tuple(path)
        path.append(following[0])


def _hantzsch_widman(core, cycle, mancude):
    """P-22.2.2 names; lambda marks of a system with cited locants stay inside."""
    size, numbers, marks = len(cycle), core.numbers, nonstandard(core)
    def key(order):
        places = [(ORDER[numbers[i]], k + 1) for k, i in enumerate(order) if numbers[i] != 6]
        return (min(place for place, _ in places) if numbers[order[0]] == 6 else ORDER[numbers[order[0]]],
                tuple(sorted(k for _, k in places)), tuple(sorted(places)),
                lambda_key(core, [(i, k + 1) for k, i in enumerate(order)]))
    senior = min(ORDER[numbers[i]] for i in cycle if numbers[i] != 6)
    rows = lowest((order for order in _orientations(cycle)
                   if numbers[order[0]] != 6 and ORDER[numbers[order[0]]] == senior), key)
    order = rows[0]
    places = {}
    for k, i in enumerate(order):
        if numbers[i] != 6:
            places.setdefault(numbers[i], []).append(k + 1)
    signature = tuple((number, tuple(places[number])) for number in sorted(places, key=ORDER.get))
    retained = _RETAINED.get((size, signature), ('', ''))[0 if mancude else 1]
    numberings = tuple(tuple((i, str(k + 1)) for k, i in enumerate(row)) for row in rows)
    lambdas = tuple(i for i in order if i in marks)
    if retained:
        return retained, numberings, lambdas
    elements = sorted(places, key=ORDER.get)
    last, nitrogen = elements[-1], 7 in places
    if size == 3:
        stem = (('irine' if elements == [7] else 'irene') if mancude else
                'iridine' if nitrogen else 'irane')
    elif size == 4:
        stem = 'ete' if mancude else 'etidine' if nitrogen else 'etane'
    elif size == 5:
        stem = 'ole' if mancude else 'olidine' if nitrogen else 'olane'
    elif size == 6:
        stem = (('ine' if last in _SIX_INE else 'inine') if mancude else
                'ane' if last in _SIX_ANE else 'inane')
    else:
        stem = {7: 'ep', 8: 'oc', 9: 'on', 10: 'ec'}[size] + ('ine' if mancude else 'ane')
    words, locants = [], []
    for number in elements:
        count = len(places[number])
        multiplier = '' if count == 1 else MULT[count]
        prefix = {13: 'aluma', 49: 'indiga'}.get(number, HETERO[number][0])
        if multiplier.endswith('a') and prefix[0] in 'aeiou':
            multiplier = multiplier[:-1]
        words.append(multiplier + prefix)
        locants.extend(map(str, places[number]))
    text = ''
    for word, following in zip(words, words[1:] + [stem]):
        text += word[:-1] if following[0] in 'aeiou' else word
    text += stem
    if len(locants) == 1 or (len(places) == 1 and _positions_implied(size, places[elements[0]]) and not marks):
        return text, numberings, lambdas
    return ','.join(locants) + '-' + text, numberings, lambdas


def _positions_implied(size, places):
    """P-22.2.2.1.4: locants go when no other arrangement of the ring exists."""
    return len(places) >= size - 1


def _monocycle(core, mancude_hint):
    cycle = _cycle(core)
    if cycle is None:
        return None
    size, elements = len(cycle), {core.numbers[i] for i in cycle}
    all_rows = tuple(tuple((i, str(k + 1)) for k, i in enumerate(order)) for order in _orientations(cycle))
    if elements == {6}:
        if size == 6 and mancude_hint:
            return Unit('benzene', True, all_rows, False, 'monocycle', 1)
        return Unit(f'cyclo{ROOTS[size]}ane', False, all_rows, False, 'monocycle', 1)
    if 3 <= size <= 10:
        name, rows, marks = _hantzsch_widman(core, cycle, mancude_hint)
        return Unit(name, mancude_hint, rows, False, 'monocycle', 1, marks=marks)
    if size not in ROOTS:
        return None
    # P-22.2.3: the senior heteroatom takes 1, before all of them are low together.
    senior = min(ORDER[core.numbers[i]] for i in cycle if core.numbers[i] != 6)
    rows = lowest(all_rows, lambda row: (
        ORDER.get(core.numbers[next(i for i, loc in row if loc == '1')], 99) != senior,
        _replacement_order(core, row)))
    return Unit(f'cyclo{ROOTS[size]}ane', False, rows, True, 'monocycle', 1, skeletal=all_rows)


def _replacement_order(core, row):
    located = [(i, int(loc)) for i, loc in row]
    return (hetero_key(core.numbers, located), lambda_key(core, located))


def fused_unit(core):
    """P-25 units; None when the fusion rules here give no single name."""
    if sum(len(ring) >= 5 for ring in _small_rings(core)) < 2:
        return None
    position = {i: k for k, i in enumerate(core.atoms)}
    numbers = tuple(core.numbers[i] for i in core.atoms)
    edges = tuple((position[a], position[b]) for a, b in core.edges)
    faces = tuple(frozenset(position[i] for i in ring) for ring in _small_rings(core))
    if len(faces) != len(edges) - len(numbers) + 1:
        return None
    from .fusion_names import fused_parent, fused_seniority
    rows = fused_parent(numbers, edges, faces)
    if rows is None:
        return None
    name, numberings = rows
    from .ring_frames import locant_key
    complete = tuple(tuple((core.atoms[k], loc) for k, loc in row) for row in numberings)
    marks = nonstandard(core)
    if marks:
        complete = lowest(complete, lambda row: lambda_key(core, [(i, locant_key(loc)) for i, loc in row]))
    rings = len(core.edges) - len(core.atoms) + 1
    return Unit(name, True, complete, False, 'fused', rings, fused_seniority(numbers, edges, faces), marks=tuple(marks))


def _small_rings(core):
    from rdkit import Chem

    graph = Chem.RWMol()
    position = {}
    for i in core.atoms:
        position[i] = graph.AddAtom(Chem.Atom(6))
    for a, b in core.edges:
        graph.AddBond(position[a], position[b], Chem.BondType.SINGLE)
    mol = graph.GetMol()
    Chem.FastFindRings(mol)
    return tuple(tuple(core.atoms[i] for i in ring) for ring in Chem.GetSymmSSSR(mol))


def _alternating(core):
    """P-23.5: a(ba)n systems, as (element a, element b), or None."""
    elements = Counter(core.numbers.values())
    if len(elements) != 2 or 6 in elements:
        return None
    low, high = sorted(elements, key=ORDER.get)
    if low not in {7, 8, 16, 34, 52} or high == 7:
        return None
    if any(core.numbers[a] == core.numbers[b] for a, b in core.edges):
        return None
    return high, low, elements[high]


def _alternating_name(pair):
    high, low, count = pair
    from .constants import MULT
    stem = {14: 'sil', 32: 'germ', 50: 'stann', 82: 'plumb', 5: 'bor', 15: 'phosph',
            33: 'ars', 51: 'stib', 16: 'thi', 13: 'alum'}.get(high)
    ending = {8: 'oxane', 16: 'athiane', 34: 'aselenane', 52: 'atellurane', 7: 'azane'}[low]
    return MULT[count] + stem + ending if stem and count in MULT else ''


# P-23.7: these two keep the von Baeyer numbering.
_CAGES = {'tricyclo[3.3.1.1^3,7]': 'adamantane', 'pentacyclo[4.2.0.0^2,5.0^3,8.0^4,7]': 'cubane'}


def von_baeyer_unit(core):
    from .von_baeyer_descriptors import ring_word, von_baeyer

    position = {i: k for k, i in enumerate(core.atoms)}
    result = von_baeyer(len(core.atoms), tuple((position[a], position[b]) for a, b in core.edges))
    if result is None or len(core.atoms) not in ROOTS:
        return None
    rows = tuple(tuple((core.atoms[k], str(n + 1)) for n, k in enumerate(order))
                 for order in result.numberings)
    head = ring_word(result.rings) + result.descriptor
    elements = set(core.numbers.values())
    retained = _CAGES.get(head)
    # Without carbon, P-23.5 names of alternating cages have no lambda form.
    if retained and (6 in elements or len(elements) > 1 and nonstandard(core)):
        return Unit(retained, False, lowest(rows, lambda row: _replacement_order(core, row)),
                    elements != {6}, 'von-baeyer', result.rings, result.seniority, skeletal=rows)
    if elements == {6}:
        return Unit(head + ROOTS[len(core.atoms)] + 'ane', False, rows, False, 'von-baeyer',
                    result.rings, result.seniority)
    marks = tuple(nonstandard(core))
    homogeneous = ''
    if len(elements) == 1:
        number, = elements
        if number in _HYDRIDE and len(core.atoms) in MULT:
            homogeneous = MULT[len(core.atoms)] + _HYDRIDE[number]
    elif not marks:
        pair = _alternating(core)
        if pair is not None:
            homogeneous = _alternating_name(pair)
            if homogeneous and pair[1] == 7:
                # P-23.5.2: say which element holds the first main bridgehead.
                first = {core.numbers[dict((loc, i) for i, loc in row)['1']] for row in rows}
                if len(first) != 1:
                    rows = tuple(row for row in rows if core.numbers[dict(
                        (loc, i) for i, loc in row)['1']] == 7)
                    first = {7}
                from rdkit import Chem
                head = '1' + Chem.GetPeriodicTable().GetElementSymbol(first.pop()) + '-' + head
    if homogeneous:
        if marks:
            rows = lowest(rows, lambda row: lambda_key(core, [(i, int(loc)) for i, loc in row]))
        return Unit(head + homogeneous, False, rows, False, 'von-baeyer', result.rings,
                    result.seniority, marks)
    return Unit(head + ROOTS[len(core.atoms)] + 'ane', False,
                lowest(rows, lambda row: _replacement_order(core, row)), True, 'von-baeyer',
                result.rings, result.seniority, skeletal=rows)


_OUTER_LOCANTS = re.compile(r'(?:^|-)(\d+[a-z]?\d*(?:[,:]\d+[a-z]?\d*)*)-(?=[a-z(\[])')


def bracketed_locants(name):
    """P-24.5.1: locants of a bridged component in brackets, as in [5a,9a](azanomethano)cyclopenta[f]indolizine."""
    text, start, depth = '', 0, 0
    for match in re.finditer(r'[(\[{]|[)\]}]|$', name):
        if not depth:
            text += _OUTER_LOCANTS.sub(r'[\1]', name[start:match.end()])
        else:
            text += name[start:match.end()]
        depth += {'': 0, ')': -1, ']': -1, '}': -1}.get(match[0], 1)
        start = match.end()
    return text


def as_component(core, unit):
    """P-24.3: a cage with a retained name takes its heteroatoms into a spiro component."""
    if unit.kind == 'bridged':
        return replace(unit, name=bracketed_locants(unit.name),
                       alternatives=tuple(as_component(core, other) for other in unit.alternatives))
    if not unit.replacements or unit.name not in _CAGES.values():
        return unit
    located, groups = dict(unit.numberings[0]), {}
    for i in core.atoms:
        if core.numbers[i] != 6:
            groups.setdefault(core.numbers[i], []).append(int(located[i]))
    text = ''
    for number in sorted(groups, key=ORDER.get):
        places = groups[number]
        text += f"[{','.join(map(str, sorted(places)))}]{MULT[len(places)] if len(places) > 1 else ''}{HETERO[number][0]}"
    return replace(unit, name=text + unit.name, replacements=False, skeletal=())


def keeps_ring_pi(atom, bonding):
    """Whether an aromatic atom has a ring double bond in every Kekule form."""
    used = sum(1 if bond.GetIsAromatic() else bond.GetBondTypeAsDouble() for bond in atom.GetBonds())
    return bonding - used - atom.GetTotalNumHs() + (atom.HasProp(AMINE_OXIDE) or atom.HasProp(RING_ONIUM)) - atom.HasProp(RING_IDE) >= 1


def ring_pi_atoms(mol, core):
    """Atoms with a multiple bond inside the unit (some Kekule form)."""
    inside, found = set(core.atoms), set()
    for a, b in core.edges:
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond.GetIsAromatic():
            found |= {i for i in (a, b) if keeps_ring_pi(mol.GetAtomWithIdx(i), core.bonding[i])}
        elif bond.GetBondTypeAsDouble() > 1:
            found |= {a, b}
    return found & inside


def ring_unit(mol, core):
    """Unit of one ring system in its actual state of hydrogenation.

    Partly hydrogenated heteromonocycles keep their mancude names (P-31.2);
    a partly hydrogenated benzene ring is a cycloalkene.
    """
    rings = len(core.edges) - len(core.atoms) + 1
    if rings < 1:
        return None
    if rings == 1:
        pi = ring_pi_atoms(mol, core)
        return _monocycle(core, len(pi) == len(core.atoms) if set(core.numbers.values()) == {6} else bool(pi))
    if len(core.atoms) >= 60:
        from .fullerene_units import fullerene_unit

        cage = fullerene_unit(core)
        if cage is not None:
            return cage
    fused = fused_unit(core)
    if fused is not None:
        return fused
    if ortho_fused(core):
        from .bridged_units import bridged_unit, replaced_bridged_unit

        return (bridged_unit(mol, core) or replaced_fused_unit(core) or replaced_bridged_unit(mol, core))
    return replaced_fused_unit(core) or von_baeyer_unit(core)


def unnumbered_fused_unit(mol, core):
    """The fusion name of a mancude system whose orientation is not settled.

    Without hydrogenation, substituents or suffixes the name cites no peripheral
    locant, so it holds for every numbering.
    """
    if nonstandard(core) or not ortho_fused(core):
        return None
    degree = Counter(i for edge in core.edges for i in edge)
    pi = ring_pi_atoms(mol, core)
    if pi < {i for i in core.atoms if core.bonding[i] > degree[i]}:
        return None
    # A ring of alternating bonds without aromaticity has two forms, and the name
    # does not say which one is meant.
    if any(pi.issuperset(ring) and len(ring) % 2 == 0
           and not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring) for ring in _small_rings(core)):
        return None
    if set(core.numbers.values()) == {6}:
        from rdkit import Chem
        from .polynaphthylenes import polynaphthylene_decision
        if polynaphthylene_decision(mol, Chem, mol.GetRingInfo().AtomRings()):
            return None
    name = _fusion_name(core)
    if not name:
        return None
    row = tuple((i, str(k + 1)) for k, i in enumerate(core.atoms))
    return Unit(name, True, (row,), False, 'fused', len(core.edges) - len(core.atoms) + 1, vague=frozenset(core.atoms))


def replaced_fused_unit(core):
    """P-25.5.1: a fused carbocycle with 'a' prefixes when no fusion name of the heterocycle exists."""
    if all(number == 6 for number in core.numbers.values()) or _fusion_name(core):
        return None
    unit = fused_unit(CoreGraph(core.atoms, dict.fromkeys(core.atoms, 6), dict.fromkeys(core.atoms, 4), core.edges))
    if unit is None:
        return None
    from .ring_frames import locant_key

    def order(row):
        located = [(i, locant_key(loc)) for i, loc in row]
        return hetero_key(core.numbers, located), lambda_key(core, located)

    return replace(unit, numberings=lowest(unit.numberings, order), replacements=True,
                   marks=tuple(nonstandard(core)))


def _fusion_name(core):
    """The fusion name of a system, numbered here or not, or ''."""
    from .fusion_names import fusion_name

    position = {i: k for k, i in enumerate(core.atoms)}
    faces = tuple(frozenset(position[i] for i in ring) for ring in _small_rings(core))
    edges = tuple((position[a], position[b]) for a, b in core.edges)
    if len(faces) != len(edges) - len(position) + 1:
        return ''
    return fusion_name(tuple(core.numbers[i] for i in core.atoms), edges, faces)


def ortho_fused(core):
    """Two rings of five or more members that share exactly one bond."""
    rings = [frozenset(ring) for ring in _small_rings(core) if len(ring) >= 5]
    bonds = {frozenset(edge) for edge in core.edges}
    for a, b in combinations(rings, 2):
        if len(a & b) == 2 and a & b in bonds:
            inside = sum(edge <= a | b for edge in bonds)
            if inside == len(a) + len(b) - 1:  # A bond is no bridge (P-25.4.1.1).
                return True
    for small in map(frozenset, _small_rings(core)):
        if len(small) > 4:
            continue
        near = [ring for ring in rings if len(ring & small) == 2 and ring & small in bonds]
        for a, b in combinations(near, 2):
            joined = a | b | small
            if not a & b and sum(edge <= joined for edge in bonds) == len(a) + len(b) + len(small) - 2:
                return True
    return False
