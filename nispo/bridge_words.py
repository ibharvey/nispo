"""Names of the bridges of bridged fused systems (P-25.4.2).

A bridge is read from its atoms, the bonds between them and the bonds to its
bridgeheads, all in one Kekule form. Chains, rings and composite bridges are
read here; the fused system and the numbering belong to `bridged_units`.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product

from .constants import MULT, ROOTS
from .ring_units import CoreGraph, HETERO

_MAX_FORMS = 128
# P-25.2.2.3 prefixes of these rings are contracted; as bridges they are not.
_RING_BRIDGES = {'furan': 'furano', 'thiophene': 'thiopheno', 'pyridine': 'pyridino'}
# P-25.4.2.1.5: a three-membered heterocycle has one place for its two free valences.
_SMALL_RING_BRIDGES = {8: 'epoxireno', 16: 'epithiireno'}


@dataclass(frozen=True, slots=True)
class Bridge:
    word: str
    fixed: bool          # whether the word fixes the order of its bridgeheads
    path: tuple          # atoms as numbered from the first bridgehead
    heads: tuple
    back: tuple          # atoms as numbered from the last bridgehead
    spent: tuple = ()    # bridgeheads that hold a double bond to the bridge
    vague: tuple = ()    # atoms whose locants are not settled here
    slots: tuple = ()    # sizes of the groups of bridgeheads cited in numerical order
    tips: tuple = ()     # bridgeheads at the first and at the last atom
    rounds: tuple = ()   # (atoms, (atom, bridgehead) pairs) for each way round a ring
    open: tuple = ()     # ring atoms whose hydrogen is cited in front of the whole name
    filled: tuple = ()   # ring atoms that the word itself leaves without a double bond

    @property
    def composite(self):
        return self.fixed and self.word[0] == '(' and not self.word.startswith(('(epi', '(metheno)', '(azeno)'))

    @property
    def valence(self):
        """P-25.4.3.4.2(h): place in diyl, ylylidene, triyl, diylidene, diylylidene, tetrayl."""
        return len(self.heads) + len(self.spent), len(self.heads)

    @property
    def size(self):
        return len(self.path)


def neighbors(atoms, edges):
    near = {i: set() for i in atoms}
    for a, b in edges:
        if a in near and b in near:
            near[a].add(b)
            near[b].add(a)
    return near


def simple_paths(near, start, goal, inside):
    stack = [(start, (start,))]
    while stack:
        atom, path = stack.pop()
        if atom == goal:
            yield path
            continue
        stack.extend((n, path + (n,)) for n in near[atom] if n in inside and n not in path)


# --- Kekule forms ---------------------------------------------------------------

def single_bonded_form(mol, core, gone):
    """A Kekule form with single bonds from the bridges to the fused system, or None."""
    from rdkit import Chem

    if any(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() == 2 for a, b in core.edges
           if (a in gone) != (b in gone)):
        return None
    if not any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in gone):
        return mol
    form = Chem.RWMol(mol)
    for a, b in core.edges:
        bond = form.GetBondBetweenAtoms(a, b)
        if (a in gone) != (b in gone) and bond.GetIsAromatic():
            bond.SetBondType(Chem.BondType.SINGLE)
            bond.SetIsAromatic(False)
    for atom in form.GetAtoms():
        if atom.GetIsAromatic() and not any(bond.GetIsAromatic() for bond in atom.GetBonds()):
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(mol.GetAtomWithIdx(atom.GetIdx()).GetTotalNumHs())
            atom.SetIsAromatic(False)
    try:
        Chem.Kekulize(form, clearAromaticFlags=True)
        form.UpdatePropertyCache(strict=True)
    except (Chem.KekulizeException, Chem.AtomValenceException):
        return None
    # An atom left without its double bond is no form of this molecule.
    return form if all(form.GetAtomWithIdx(i).GetTotalValence() == core.bonding[i] for i in core.atoms) else None


def double_bonded_forms(mol, core, gone):
    """One Kekule form for each arrangement of double bonds on the bridge atoms."""
    from rdkit import Chem
    from .ring_frames import _matchings
    from .ring_units import ring_pi_atoms

    able = ring_pi_atoms(mol, core)
    partner = {i: set() for i in able}
    for a, b in core.edges:
        bond = mol.GetBondBetweenAtoms(a, b)
        if a in able and b in able and (bond.GetIsAromatic() or bond.GetBondTypeAsDouble() == 2):
            partner[a].add(b)
            partner[b].add(a)
        elif bond.GetBondTypeAsDouble() > 2:
            return []
    for a, b in core.edges:
        if not mol.GetBondBetweenAtoms(a, b).GetIsAromatic() and b in partner.get(a, ()):
            partner[a], partner[b] = {b}, {a}
    partner = {i: frozenset(j for j in row if i in partner[j]) for i, row in partner.items()}
    states = [frozenset()]
    for atom in sorted(able & gone):
        grown = []
        for state in states:
            used = {i for pair in state for i in pair}
            grown.extend([state] if atom in used else
                         [state | {frozenset((atom, other))} for other in partner[atom] - used])
        states = list(dict.fromkeys(grown))
        if len(states) > _MAX_FORMS:
            return []
    forms = []
    for state in states:
        rest = able - {i for pair in state for i in pair}
        matching = _matchings(rest, {i: partner[i] & rest for i in rest}, 1)
        if not matching:
            continue
        doubled = state | {frozenset(pair) for pair in matching[0]}
        form = Chem.RWMol(mol)
        touched = set()
        for a, b in core.edges:
            if mol.GetBondBetweenAtoms(a, b).GetIsAromatic():
                form.GetBondBetweenAtoms(a, b).SetBondType(
                    Chem.BondType.DOUBLE if frozenset((a, b)) in doubled else Chem.BondType.SINGLE)
                form.GetBondBetweenAtoms(a, b).SetIsAromatic(False)
                touched |= {a, b}
        for i in touched:
            atom = form.GetAtomWithIdx(i)
            if not any(bond.GetIsAromatic() for bond in atom.GetBonds()):
                atom.SetIsAromatic(False)
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(mol.GetAtomWithIdx(i).GetTotalNumHs())
        try:
            form.UpdatePropertyCache(strict=True)
        except Chem.AtomValenceException:
            continue
        forms.append(form)
    return forms


def _order(mol, a, b):
    return int(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble())


# --- One bridge between two bridgeheads -------------------------------------------

def bridges(mol, core, group, ends):
    """The names of a group of atoms as one bridge between the two outer atoms in `ends`.

    `ends` holds (bridge atom, bridgehead) pairs.
    """
    (first, one), (last, two) = ends
    if any(mol.GetAtomWithIdx(i).GetTotalValence() != HETERO.get(core.numbers[i], ('', 4))[1] for i in group):
        return []
    near = neighbors(group, core.edges)
    spare = sum(map(len, near.values())) // 2 - len(group)
    if spare == -1:
        path = next(simple_paths(near, first, last, group), ())
        return _chains(mol, core, path, one, two) if len(path) == len(group) else []
    if spare == 0 and first != last:
        return _ring_bridges(mol, core, group, near, ends)
    return []


def _chains(mol, core, path, one, two):
    outer = _order(mol, path[0], one), _order(mol, path[-1], two)
    if outer == (1, 1):
        return _divalent_chain(mol, path, one, two)
    if max(outer) > 2 or one == two:
        return []
    if len({core.numbers[i] for i in path}) > 1 and sorted(outer) == [1, 2]:
        from .polyvalent_bridges import linked_chain

        rows = linked_chain(mol, core, path, one, two)  # P-25.4.2.3.2
        if rows:
            return rows
    if any(core.numbers[i] not in {6, 7} for i in path):
        return []
    spent = tuple(head for head, order in ((one, outer[0]), (two, outer[1])) if order == 2)
    rows = []
    if len({core.numbers[i] for i in path}) == 1:
        word = _polyvalent(mol, core, path, outer)
        if word:
            word, turned = word
            if turned is None:
                return [Bridge(f'({word})', False, path, (one, two), path[::-1], spent)]
            if turned:
                path, one, two = path[::-1], two, one
            rows.append(Bridge(f'({word})', True, path, (one, two), path[::-1], spent))
        return rows
    # P-25.4.2.3.1: -N= with an unsaturated chain.
    for order, heads, bonds in ((path, (one, two), outer), (path[::-1], (two, one), outer[::-1])):
        if (bonds == (2, 1) and core.numbers[order[0]] == 7 and len(order) == 3
                and [core.numbers[i] for i in order[1:]] == [6, 6]
                and _order(mol, order[0], order[1]) == 1 and _order(mol, order[1], order[2]) == 2):
            rows.append(Bridge('(azenoepietheno)', True, order, heads, order[::-1], spent))
    return rows


def _polyvalent(mol, core, path, outer):
    """(word, whether to turn it round or None) of a chain with one or two double bonds outwards."""
    inside = [_order(mol, a, b) for a, b in zip(path, path[1:])]
    if len(path) == 1:
        if sorted(outer) != [1, 2]:
            return None
        # P-25.4.3.2.2: the single bond is cited first.
        return {6: 'metheno', 7: 'azeno'}[core.numbers[path[0]]], outer == (2, 1)
    if core.numbers[path[0]] != 6 or len(path) > 12:
        return None
    both = outer == (2, 2)
    doubles = [[k + 1 for k, order in enumerate(row) if order == 2] for row in (inside, inside[::-1])]
    if max(inside) > 2 or len(doubles[0]) > 1:
        return None
    count = len(path)
    if both:
        turned = None if doubles[0] == doubles[1] else doubles[1] < doubles[0]
    else:
        turned = outer == (2, 1)
    places = doubles[bool(turned)]
    root = 'epi' + ROOTS[count] + (f'[{places[0]}]en' if places else 'an')
    if count == 2:
        return ('epiethanediylidene', None) if both else ('epiethanylylidene', turned)
    return root + (f'[1,{count}]diylidene' if both else f'[1]yl[{count}]ylidene'), turned


def _divalent_chain(mol, path, one, two):
    """Rows for a chain with single bonds to both bridgeheads, in each orientation its name allows."""
    from .bridged_units import _ONE_ATOM
    from .extended_fused_bridges import _bridge_specs
    from .simple_fused_bridges import _bridge_prefix

    atoms = [mol.GetAtomWithIdx(i) for i in path]
    plain = all(_order(mol, a, b) == 1 for a, b in zip(path, path[1:]))
    word = _bridge_prefix(atoms) if plain else ''
    if len(atoms) == 1 and atoms[0].GetAtomicNum() in _ONE_ATOM:
        word = _ONE_ATOM[atoms[0].GetAtomicNum()]
    if word:
        return [Bridge(word, False, path, (one, two), path[::-1])]
    rows = []
    for word, ordered in _bridge_specs(mol, path) if len(path) > 1 else ():
        ordered = tuple(ordered)
        heads = (one, two) if ordered == path else (two, one)
        rows.append(Bridge(word, word[0] == '(' or '[' in word, ordered, heads, ordered[::-1]))
    return rows


# --- Rings ------------------------------------------------------------------------

def _ring_bridges(mol, core, group, near, ends):
    ring = set(group)
    while True:
        loose = {i for i in ring if len(near[i] & ring) < 2}
        if not loose:
            break
        ring -= loose
    (first, one), (last, two) = ends
    arms, joints = [], []
    for atom in (first, last):
        path, here, seen = [], atom, set()
        while here not in ring:
            path.append(here)
            seen.add(here)
            following = near[here] - seen
            if len(following) != 1:
                return []
            here, = following
        arms.append(tuple(path))
        joints.append(here)
    if len(ring) + len(arms[0]) + len(arms[1]) != len(group) or joints[0] == joints[1]:
        return []
    if any(_order(mol, a, b) != 1 for a, b in core.edges
           if (a in ring) != (b in ring) and {a, b} <= group | {one, two}):
        return []
    if ring == group and all(core.numbers[i] == 6 for i in ring):
        return _carbocycle(mol, core, ring, near, joints, (one, two))
    if ring == group and len(ring) == 3 and all(core.numbers[i] == 6 for i in joints):
        # Its hydrogen beyond the mancude state is cited in front of the whole name.
        apex, = ring - set(joints)
        word = _SMALL_RING_BRIDGES.get(core.numbers[apex])
        return [Bridge(word, False, (joints[0], apex, joints[1]), (one, two), (joints[1], apex, joints[0]),
                       open=tuple(sorted(ring)))] if word else []
    if any(not any(_order(mol, i, j) == 2 for j in near[i] & ring) for i in ring if core.numbers[i] == 6):
        return []
    if any(core.numbers[i] == 7 and mol.GetAtomWithIdx(i).GetTotalNumHs() for i in ring):
        return []  # The bridge would need its own indicated hydrogen.
    found = []
    for word, turned in _ring_words(core, ring, near, joints):
        heads, sides, meets = ((two, one), arms[::-1], joints[::-1]) if turned else ((one, two), arms, joints)
        if not arms[0] and not arms[1]:
            found.append(Bridge(word, word[-7:] != 'benzeno', _round(core, ring, near, *meets), heads,
                                _round(core, ring, near, *meets[::-1]), open=tuple(sorted(ring))))
            continue
        if word[-7:] != 'benzeno':
            continue
        for (left, right), (x, y), (a, b) in ((sides, heads, meets), (sides[::-1], heads[::-1], meets[::-1])):
            name = _composite(mol, left, right[::-1], x, y, a, b, word)
            if name is None:
                continue
            # The arms are written from their own ends; the ring is numbered between them.
            path = left + _round(core, ring, near, a, b) + right[::-1]
            back = right + _round(core, ring, near, b, a) + left[::-1]
            found.append((name[0], Bridge(name[1], True, path, (x, y), back, (), tuple(sorted(group)),
                                         open=tuple(sorted(ring)))))
    if arms[0] or arms[1]:
        best = min((key for key, _ in found), default=None)
        return list(dict.fromkeys(row for key, row in found if key == best))
    return list(dict.fromkeys(found))


def _carbocycle(mol, core, ring, near, joints, heads):
    """P-25.4.2.1.2, P-25.4.2.1.3: a bridge that is one carbon ring.

    The ring is mancude apart from its two free valences; hydrogen beyond that is
    cited in front of the whole name. Cyclopropa has its double bond from C-1, so
    that [1,3] and [1,2] settle the place of the hydrogen as well.
    """
    held = {i for i in ring if any(_order(mol, i, j) == 2 for j in near[i] & ring)}
    count = len(ring)
    if count == 3:
        turned = ((joints, heads), (joints[::-1], heads[::-1]))
        apex, = ring - set(joints)
        if held == set(joints):
            path = (*joints, apex)
            return [Bridge('[1,2]epicyclopropa', False, path, heads, (*joints[::-1], apex))]
        # C-1 holds the double bond, C-3 the hydrogen atom.
        return [Bridge('[1,3]epicyclopropa', True, (first, last, apex), ends, (last, first, apex), (), (), (), (), (),
                       () if held else tuple(sorted(ring)), () if held else (last,))
                for (first, last), ends in turned if not held or held == {first, apex}]
    distance = _round(core, ring, near, *joints).index(joints[1])
    distance = min(distance, count - distance)
    word = f'[1,{distance + 1}]' + ('benzeno' if count == 6 else f'epicyclo{ROOTS[count]}a')
    return [Bridge(word, False, path, heads, back, open=tuple(sorted(ring)))
            for path in _rounds(core, ring, near, *joints) for back in _rounds(core, ring, near, *joints[::-1])]


def _rounds(core, ring, near, start, other):
    """Both ways round a ring when nothing in it decides between them."""
    path = _round(core, ring, near, start, other)
    again = path[:1] + path[:0:-1]
    even = again.index(other) == path.index(other) and [core.numbers[i] for i in again] == [
        core.numbers[i] for i in path]
    return [path, again] if even else [path]


def _round(core, ring, near, start, other):
    """Ring atoms from `start`: heteroatoms low, then the short way to the other joint first."""
    rows = []
    for following in near[start] & ring:
        path = [start, following]
        while len(path) < len(ring):
            path.append(next(i for i in near[path[-1]] & ring if i not in path))
        rows.append((tuple(k for k, i in enumerate(path) if core.numbers[i] != 6), path.index(other), tuple(path)))
    return min(rows)[2]


def _ring_words(core, ring, near, joints):
    """(word, whether the second joint is cited first) for a mancude ring."""
    from .fusion_names import heteromonocycle

    cycle = _round(core, ring, near, *joints)
    if all(core.numbers[i] == 6 for i in ring):
        distance = cycle.index(joints[1])
        return [(f'[1,{min(distance, 6 - distance) + 1}]benzeno', False)] if len(ring) == 6 else []
    named = heteromonocycle(tuple((i, core.numbers[i]) for i in cycle))
    if named is None or named[0] not in _RING_BRIDGES:
        return []
    rows = set()
    for numbering in named[1]:
        located = dict(numbering)
        places = tuple(int(located[i]) for i in joints)
        rows.add((tuple(sorted(places)), places[0] > places[1]))
    lowest = min(places for places, _ in rows)
    return [(f"[{lowest[0]},{lowest[1]}]{_RING_BRIDGES[named[0]]}", turned)
            for places, turned in sorted(rows) if places == lowest]


def _composite(mol, left, right, one, two, a, b, ring_word):
    """P-25.4.2.3.1: (sorting key, word) of chain, ring, chain in this direction."""
    parts, first = [], None
    for path, x, y in ((left, one, a), (right, b, two)):
        if not path:
            parts.append('')
            continue
        rows = [row for row in _divalent_chain(mol, path, x, y) if row.path == path or not row.fixed]
        if not rows or rows[0].composite or '[' in rows[0].word:
            return None
        parts.append(rows[0].word)
    if left:
        number = mol.GetAtomWithIdx(left[0]).GetAtomicNum()
        first = ({8: 0, 16: 1, 34: 2, 52: 3, 7: 4}.get(number, 5), 1, -len(left), parts[0])
    else:
        first = (5, 0, 0, '')
    tail = parts[1]
    if tail.startswith('epi'):
        tail = tail[3:]
    elif tail.startswith('epo'):
        tail = tail[2:]
    return first, f'({parts[0]}{ring_word}{tail})'


# --- Groups of bridge atoms ----------------------------------------------------------

def readings(mol, core, group, ends, depth=2, absent=frozenset()):
    """((independent bridges, dependent bridges), ...) of one connected group of bridge atoms."""
    if len(ends) == 2:
        rows = bridges(mol, core, group, ends)
        if rows:
            return [((row,), ()) for row in rows]
    if not depth or len(ends) < 2:
        return []
    if not absent:
        from .polyvalent_bridges import divided, polyvalent_bridges

        whole = [((row,), ()) for row in polyvalent_bridges(mol, core, group, ends)]
        if any(one[0].composite for one, _ in whole):
            return whole  # P-25.4.1.9: no dependent bridge where one composite bridge holds the group.
        return list(dict.fromkeys([*_chained(mol, core, group, ends, depth, absent), *whole,
                                   *divided(mol, core, group)]))
    return _chained(mol, core, group, ends, depth, absent)


def _chained(mol, core, group, ends, depth, absent):
    """Readings with dependent chains taken off one after the other."""
    near = neighbors(set(core.atoms) - absent, core.edges)
    found = []
    for chain, (x, y) in _loose_chains(group, near):
        rest = group - chain
        if not rest or not {x[1], y[1]} & rest or not _connected(rest, near):
            continue
        own = bridges(mol, core, chain, (x, y))
        if not own or any(row.spent for row in own):
            continue
        outer = tuple((i, j) for i, j in ends if i in rest)
        for one, two in readings(mol, core, rest, outer, depth - 1, absent | chain):
            found.extend((one, two + (row,)) for row in own)
    if not found:
        return []
    fewest = min(sum(row.size for row in two) for _, two in found)
    return list(dict.fromkeys((one, tuple(sorted(two, key=lambda row: row.path))) for one, two in found
                              if sum(row.size for row in two) == fewest))


def _loose_chains(group, near):
    """Chains inside a group with their two outer neighbours."""
    seen = set()
    for start in sorted(group):
        if start in seen or len(near[start]) != 2:
            continue
        run, stack = {start}, [start]
        while stack:
            for other in near[stack.pop()] & group:
                if len(near[other]) == 2 and other not in run:
                    run.add(other)
                    stack.append(other)
        seen |= run
        ends = tuple((i, j) for i in sorted(run) for j in sorted(near[i] - run))
        if len(ends) == 2:
            yield frozenset(run), ends


def _connected(atoms, near):
    seen, stack = set(), [min(atoms)]
    while stack:
        i = stack.pop()
        if i not in seen:
            seen.add(i)
            stack.extend(near[i] & atoms - seen)
    return seen == set(atoms)


def carbon_copy(mol, core):
    """(molecule, core) with carbon in place of every ring heteroatom, or None."""
    from rdkit import Chem

    form = Chem.RWMol(mol)
    try:
        Chem.Kekulize(form, clearAromaticFlags=True)
    except Chem.KekulizeException:
        return None
    for i in core.atoms:
        if core.numbers[i] != 6:
            atom = form.GetAtomWithIdx(i)
            hydrogens = 4 - core.bonding[i] + atom.GetTotalNumHs()
            if hydrogens < 0:
                return None
            atom.SetAtomicNum(6)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(hydrogens)
    try:
        form.UpdatePropertyCache(strict=True)
    except Chem.AtomValenceException:
        return None
    return form.GetMol(), CoreGraph(core.atoms, dict.fromkeys(core.atoms, 6), dict.fromkeys(core.atoms, 4), core.edges)
