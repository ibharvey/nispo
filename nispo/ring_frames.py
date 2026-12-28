"""Complete names on a numbered ring frame (P-31.1.4).

A *frame* is a hydride name together with one permitted numbering of its
atoms. Spiro systems, ring assemblies, phanes and single ring systems differ
in how they build frames; the operations on them do not. This module compares
the frames of one parent by the P-31.1.4 criteria, in order, and writes
indicated and added hydrogen, 'hydro' prefixes, 'ene' and 'yne' endings, one
principal suffix and the substituent prefixes.
"""
from __future__ import annotations

import re
from collections import Counter
from contextvars import ContextVar
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations

from .constants import MULT
from .formatting import elides_terminal_e
from .shape_stereochemistry import SHAPE, cumulene_path, has_shape

_LOCANT = re.compile(r"(\d+)('*)([a-z]?)('*)(?:\^(.*))?$")
_MAX_STATES = 4000
# When set, the locants of the atoms of each parent, by name.
LOCATED = ContextVar('LOCATED', default=None)


@lru_cache(maxsize=8192)
def locant_key(text):
    """P-14.3.5 order: number, letter, primes, then superscript."""
    match = _LOCANT.match(str(text))
    if not match:
        return (10 ** 6, str(text))
    number, primes, letter, more, upper = match.groups()
    return (int(number), letter, len(primes) + len(more), locant_key(upper) if upper else ())


@dataclass(frozen=True, slots=True)
class Frame:
    name: str                    # hydride ending in 'e', possibly inside closing marks
    locants: tuple               # ((atom, locant), ...)
    fixed: tuple = ()            # criteria decided by the kind of parent
    replacements: tuple = ()     # atoms that need 'a' prefixes
    marks: tuple = ()            # atoms whose lambda marks stand before the name
    lead: str = ''               # locants opening the name; lambda marks may merge with them
    bracket: str = ''            # name to use when an ending follows


@dataclass(frozen=True, slots=True)
class Skeleton:
    """Facts shared by every frame of one parent."""

    atoms: frozenset
    mancude: frozenset           # atoms taking hydro prefixes instead of ene
    degree: dict                 # bonds that the hydride itself already uses
    bonding: dict
    numbers: dict
    edges: tuple                 # bonds of the hydride
    links: frozenset = frozenset()   # those that only join its rings
    bridge: frozenset = frozenset()  # atoms whose own bonds the name of a bridge states
    spent: frozenset = frozenset()   # bridgeheads with a double bond to a bridge
    vague: frozenset = frozenset()   # atoms without a settled locant
    alkyne: bool = False             # a small heteromonocycle with a triple bond
    apart: frozenset = frozenset()   # single bonds between a bridge ring and other atoms


@dataclass(slots=True)
class _Chemistry:
    order: dict = field(default_factory=dict)
    suffix: tuple = ()
    demand: dict = field(default_factory=dict)
    prefixes: tuple = ()
    branches: tuple = ()
    embedded: frozenset = frozenset()
    charges: tuple = ()      # (site, 'ium', 'ylium', 'ide' or 'uide')
    nitrogen: tuple = ()     # prefixes on the nitrogen atom of the one amide suffix


# kind -> (suffix word, hydrogens needed at the ring atom)
_ENDINGS = {
    'acid': ('carboxylic acid', 1), 'amide': ('carboxamide', 1), 'nitrile': ('carbonitrile', 1),
    'aldehyde': ('carbaldehyde', 1), 'ketone': ('one', 2), 'alcohol': ('ol', 1), 'thiol': ('thiol', 1),
    'sulfonic-acid': ('sulfonic acid', 1), 'sulfinic-acid': ('sulfinic acid', 1),
    'sulfonamide': ('sulfonamide', 1), 'thione': ('thione', 2),
    'amine': ('amine', 1), 'imine': ('imine', 2), 'yl': ('yl', 1), 'ylidene': ('ylidene', 2),
}
_GROUPS = _ENDINGS.keys() - {'yl', 'ylidene'}
_ON_CARBON = {'acid', 'amide', 'nitrile', 'aldehyde', 'sulfonic-acid', 'sulfinic-acid', 'sulfonamide'}
_WITH_NITROGEN = {'amide', 'sulfonamide', 'amine', 'imine'}


def suffix_site(mol, group, atoms):
    """(kind, ring atom, atoms of the suffix), or None when it is not a plain suffix."""
    if group.kind == 'urea':
        return _on_ring_nitrogen(mol, group, atoms, 'amide')
    if group.kind == 'carbonic-acid':
        return _on_ring_nitrogen(mol, group, atoms, 'acid')
    if group.kind == 'hydrazide':
        return _ring_amino_carboxamide(mol, group, atoms)
    if group.kind == 'pseudoketone' and group.center in atoms:
        # P-64.3.2: C=O between carbon and a ring nitrogen atom, both nodes of a linear phane, is 'one'.
        owned = frozenset(group.atoms) - atoms
        return ('ketone', group.center, owned) if len(owned) == 1 and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 8 and mol.GetAtomWithIdx(i).GetDegree() == 1
            for i in owned) else None
    if group.kind not in _ENDINGS or group.kind in {'yl', 'ylidene'}:
        return None
    if group.kind in _ON_CARBON:
        site, center = group.owner, group.center
        if site not in atoms or center in atoms:
            return None
        owned = frozenset(group.atoms) | {center}
        bond = mol.GetBondBetweenAtoms(site, center)
        if bond is None or bond.GetBondTypeAsDouble() != 1:
            return None
    else:
        owned = frozenset(group.atoms) - atoms
        if len(owned) != 1:
            return None
        outer, = owned
        near = [n.GetIdx() for n in mol.GetAtomWithIdx(outer).GetNeighbors() if n.GetIdx() in atoms]
        if len(near) != 1:
            return None
        site = near[0]
    if not _plain_suffix_atoms(mol, group.kind, site, owned):
        return None
    return group.kind, site, owned


CATIONIC_SUFFIX = '_cationic_suffix'     # marks the nitrogen atom of an aminium suffix


def _plain_suffix_atoms(mol, kind, site, owned):
    """Whether only the nitrogen atom of an amide suffix carries further groups."""
    for i in owned:
        atom = mol.GetAtomWithIdx(i)
        if (atom.GetFormalCharge() and not atom.HasProp(CATIONIC_SUFFIX) or atom.GetIsotope()
                or atom.IsInRing() and atom.GetAtomicNum() == 7):
            return False
        if any(n.GetIdx() not in owned and n.GetIdx() != site and n.GetAtomicNum() > 1
               and not (kind in _WITH_NITROGEN and atom.GetAtomicNum() == 7 and (
                   n.GetAtomicNum() == 6 or n.GetAtomicNum() == 7 and n.IsInRing()))
               for n in atom.GetNeighbors()):
            return False  # Ester words and N-hetero groups have writers of their own.
    return True


def _ring_amino_carboxamide(mol, group, atoms):
    """P-66.1.1.3.1.1: C(=O)-NH-N(ring) is an amide whose nitrogen atom carries a ring, not a hydrazide."""
    outside = [i for i in group.atoms if mol.GetAtomWithIdx(i).GetAtomicNum() == 7
               and mol.GetAtomWithIdx(i).IsInRing()]
    site = group.owner
    if len(outside) != 1 or site not in atoms or group.center in atoms:
        return None
    owned = (frozenset(group.atoms) | {group.center}) - set(outside)
    bond = mol.GetBondBetweenAtoms(site, group.center)
    if bond is None or bond.GetBondTypeAsDouble() != 1 or not _plain_suffix_atoms(mol, 'amide', site, owned):
        return None
    return 'amide', site, owned


def _on_ring_nitrogen(mol, group, atoms, kind):
    """P-66.1.1.1.1.3 and P-65.1.2.2.2: C(=O)N or C(=O)OH on a ring nitrogen atom is a suffix of the ring."""
    inside = [i for i in group.atoms if mol.GetAtomWithIdx(i).GetAtomicNum() == 7
              and mol.GetAtomWithIdx(i).IsInRing()]
    if len(inside) != 1 or inside[0] not in atoms or group.center in atoms:
        return None
    site, = inside
    owned = (frozenset(group.atoms) | {group.center}) - {site}
    bond = mol.GetBondBetweenAtoms(site, group.center)
    if bond is None or bond.GetBondTypeAsDouble() != 1 or not _plain_suffix_atoms(mol, kind, site, owned):
        return None
    return kind, site, owned


def _nitrogen_prefixes(mol, Chem, suffix, owned, atoms):
    """((suffix atom or None, text) rows, atoms) on the nitrogen atoms of the suffixes, or None."""
    rows = [(i, bond.GetOtherAtomIdx(i), bond) for i in sorted(owned)
            if mol.GetAtomWithIdx(i).GetAtomicNum() == 7
            for bond in mol.GetAtomWithIdx(i).GetBonds()
            if bond.GetOtherAtomIdx(i) not in owned | atoms and bond.GetOtherAtom(
                mol.GetAtomWithIdx(i)).GetAtomicNum() > 1]
    if not rows or suffix[0][0] not in _WITH_NITROGEN:
        return (), frozenset()
    single = len(suffix) == 1
    if not single and len({site for _, site in suffix}) != len(suffix):
        return None  # Two suffixes on one atom need primes as well.

    def site_of(nitrogen):
        """P-62.2.4.1.2: the ring atom whose locant follows N."""
        if single:
            return None
        near = [n for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors()]
        found = [n.GetIdx() for n in near if n.GetIdx() in atoms and any(n.GetIdx() == site for _, site in suffix)]
        found = found or [m.GetIdx() for n in near if n.GetIdx() in owned for m in n.GetNeighbors()
                          if m.GetIdx() in atoms]
        return found[0]

    texts, used = [], set()
    for host, root, bond in rows:
        if bond.GetStereo():
            return None
        text, members = branch_prefix(mol, Chem, root, host)
        if not text or root not in members or members & (atoms | owned | used) or any(c.isspace() for c in text):
            return None
        used |= members
        texts.append((site_of(host), text))
    return tuple(texts), frozenset(used)


def _matchings(vertices, adjacency, limit=400):
    """Perfect matchings of an induced graph as frozensets of sorted pairs."""
    rows, stack = [], [(frozenset(vertices), frozenset())]
    while stack:
        rest, pairs = stack.pop()
        if not rest:
            rows.append(pairs)
            if len(rows) >= limit:
                break
            continue
        a = min(rest, key=lambda i: (len(adjacency[i] & rest), i))
        for b in adjacency[a] & rest:
            stack.append((rest - {a, b}, pairs | {(min(a, b), max(a, b))}))
    return rows


def _matching_size(vertices, adjacency):
    """Maximum matching (Edmonds through networkx-free augmentation for small graphs)."""
    vertices = frozenset(vertices)
    if len(vertices) > 40:
        return _blossom_size(vertices, adjacency)

    @lru_cache(maxsize=None)
    def best(rest):
        total = 0
        rest = set(rest)
        while rest:
            low = min(rest, key=lambda i: (len(adjacency[i] & rest), i))
            near = adjacency[low] & rest
            if not near:
                rest.discard(low)
                continue
            if len(near) == 1:
                rest -= {low, *near}
                total += 1
                continue
            options = [best(frozenset(rest - {low, b})) + 1 for b in near]
            if len(rest) % 2:
                options.append(best(frozenset(rest - {low})))
            elif max(options) * 2 < len(rest):
                options.append(best(frozenset(rest - {low})))
            return total + max(options)
        return total

    return best(vertices)


def _blossom_size(vertices, adjacency):
    """Maximum matching of a large graph by Edmonds' algorithm."""
    mate = dict.fromkeys(vertices)

    def augment(root):
        parent, base = {}, {i: i for i in vertices}
        queue, used = [root], {root}

        def common(a, b):
            seen = set()
            while True:
                a = base[a]
                seen.add(a)
                if mate[a] is None:
                    break
                a = parent[mate[a]]
            while base[b] not in seen:
                b = parent[mate[base[b]]]
            return base[b]

        def mark(i, stem, child, blossom):
            while base[i] != stem:
                blossom |= {base[i], base[mate[i]]}
                parent[i] = child
                child = mate[i]
                i = parent[mate[i]]

        for i in queue:
            for j in adjacency[i] & vertices:
                if base[i] == base[j] or mate[i] == j:
                    continue
                if j == root or mate[j] is not None and mate[j] in parent:
                    stem, blossom = common(i, j), set()
                    mark(i, stem, j, blossom)
                    mark(j, stem, i, blossom)
                    for k in vertices:
                        if base[k] in blossom:
                            base[k] = stem
                            if k not in used:
                                used.add(k)
                                queue.append(k)
                elif j not in parent:
                    parent[j] = i
                    if mate[j] is None:
                        while j is not None:
                            before = parent[j]
                            following = mate[before]
                            mate[before], mate[j] = j, before
                            j = following
                        return True
                    used.add(mate[j])
                    queue.append(mate[j])
        return False

    return sum(augment(i) for i in sorted(vertices) if mate[i] is None)


@dataclass(frozen=True, slots=True)
class _State:
    indicated: tuple = ()
    added: tuple = ()
    hydro: tuple = ()


def hydrogen_states(skeleton, unsaturated, demand):
    """All (indicated, added, hydro) allocations for the mancude atoms (P-14.7.1, P-14.7.2).

    `unsaturated` holds the atoms that keep a double bond inside the parent.
    Suffixes needing hydrogen that the hydride lacks take it with as little
    added hydrogen as possible; everything else is a pair of hydro prefixes.
    """
    capacity = {i: skeleton.bonding[i] - skeleton.degree[i] for i in skeleton.mancude}
    able = frozenset(i for i, c in capacity.items() if c > 0)
    adjacency = {i: set() for i in able}
    for a, b in skeleton.edges:
        if a in able and b in able and (a, b) not in skeleton.links and (a, b) not in skeleton.apart:
            adjacency[a].add(b)
            adjacency[b].add(a)
    adjacency = {i: frozenset(row) for i, row in adjacency.items()}
    if unsaturated & skeleton.mancude - able:
        return ()
    parts = _connected(able, adjacency)
    if len(parts) > 1:
        rows = [_State()]
        for part in parts:
            states = _part_states(part, adjacency, capacity, unsaturated, demand)
            if len(rows) * len(states) > _MAX_STATES:
                return ()
            rows = [_State(*(tuple(sorted(a + b)) for a, b in zip(
                (row.indicated, row.added, row.hydro), (state.indicated, state.added, state.hydro))))
                    for row in rows for state in states]
        return tuple(rows)
    return _part_states(able, adjacency, capacity, unsaturated, demand)


def _connected(vertices, adjacency):
    parts, rest = [], set(vertices)
    while rest:
        part, stack = set(), [min(rest)]
        while stack:
            i = stack.pop()
            if i not in part:
                part.add(i)
                stack.extend(adjacency[i] - part)
        parts.append(frozenset(part))
        rest -= part
    return parts


def _part_states(able, adjacency, capacity, unsaturated, demand):
    """Allocations of one conjugated part."""
    saturated = able - unsaturated
    size = _matching_size(able, adjacency)
    missing = len(able) - 2 * size
    if missing > len(saturated) or missing > 6:
        return ()
    perfect = lru_cache(maxsize=None)(
        lambda rest: 2 * _matching_size(rest, adjacency) == len(rest))
    if not perfect(frozenset(unsaturated & able)):
        return ()
    rows = []
    for indicated in combinations(sorted(saturated), missing):
        chosen = frozenset(indicated)
        if not perfect(able - chosen):
            continue
        free = {i: capacity[i] - (i not in chosen) for i in able}
        needy = frozenset(i for i in saturated - chosen if demand.get(i, 0) > free[i])
        pool = sorted(saturated - chosen - needy)
        for count in range(len(pool) + 1):
            found = [donors for donors in combinations(pool, count)
                     if (len(needy) + count) % 2 == 0 and perfect(able - chosen - needy - set(donors))]
            if found:
                rows.extend(_State(indicated, donors, tuple(sorted(saturated - chosen - needy - set(donors))))
                            for donors in found)
                break
            if len(rows) > _MAX_STATES or count > 6:
                break
    return tuple(rows)


def _pi_choices(mol, skeleton, additive):
    """Multiple bonds of the additive part; aromatic rings give each Kekule form."""
    fixed, aromatic = [], []
    for a, b in skeleton.edges:
        if a not in additive or b not in additive:
            continue
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond.GetIsAromatic():
            aromatic.append((a, b))
        elif bond.GetBondTypeAsDouble() > 1:
            fixed.append((min(a, b), max(a, b), int(bond.GetBondTypeAsDouble())))
    if not aromatic:
        return (tuple(fixed),)
    adjacency = {}
    for a, b in aromatic:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    able = [i for i in adjacency if skeleton.numbers[i] == 6
            or skeleton.bonding[i] - mol.GetAtomWithIdx(i).GetDegree() - mol.GetAtomWithIdx(i).GetTotalNumHs() == 1]
    able = [i for i in able if not any(
        bond.GetBondTypeAsDouble() == 2 and not bond.GetIsAromatic() for bond in mol.GetAtomWithIdx(i).GetBonds())]
    adjacency = {i: frozenset(adjacency[i]) & frozenset(able) for i in able}
    rows = _matchings(able, adjacency)
    return tuple(tuple(fixed) + tuple((a, b, 2) for a, b in sorted(row)) for row in rows)


def _low(keys):
    """One set of locants; superatom numbers precede complete locants (P-26.4.3.3)."""
    keys = sorted(keys)
    return (tuple(key[0] for key in keys), tuple(keys))


def bond_locant(a, b, following):
    """P-31.1.4.1: a compound locant unless the higher atom follows directly."""
    low, high = sorted((a, b), key=locant_key)
    if following(low, high):
        return low, ''
    return low, high


def _sequence(locants):
    """The locant that follows each locant in the numbering of the same ring part."""
    ordered = sorted((loc for _, loc in locants), key=locant_key)
    series = {}
    for loc in ordered:
        base = re.match(r"(\d+)('*)([a-z]?)('*)(\^.*)?$", loc)
        if base.group(5):
            group = ('^', base.group(1))
        else:
            group = ("'", len(base.group(2)) + len(base.group(4)))
        series.setdefault(group, []).append(loc)
    after = {}
    for row in series.values():
        after.update(zip(row, row[1:]))
    return after


def _bond_text(loc):
    low, high = loc
    if not high:
        return low
    return f'{low}({high})'


def _bond_key(loc):
    return locant_key(loc[0])


def replacement_groups(numbers, bonding, rows, marked):
    from .ring_units import HETERO

    groups = {}
    for i, loc in rows:
        mark = bonding[i] if marked and bonding[i] != HETERO[numbers[i]][1] else None
        groups.setdefault(numbers[i], []).append((locant_key(loc), loc, mark))
    return groups


def _multiplied_component(name):
    """P-16.5: marks round a fused parent that multiplies a component with its own locants or marks."""
    if re.search(r"\](?:bis|tris|tetrakis)\([^()]*\)$", name):
        return f'[{name}]'
    if re.search(r"\](?:di|tri|tetra)\[\d+\]annulene$", name):
        return f'({name})'
    return name


def _ending(name, ending):
    """Drop the final 'e' of the hydride, also inside closing marks, before a vowel."""
    if elides_terminal_e(ending):
        return re.sub(r"e([\])}]*)$", r"\1", name)
    return name


def _multiple(count, word):
    from .formatting import multiplied_suffix

    if word.startswith(('carb', 'carbox')) or word == 'thiol':
        return ('' if count == 1 else MULT[count]) + word
    return multiplied_suffix(count, word)


def _unsaturation_text(name, bonds):
    """Endings for (locant, order) rows; returns the changed name."""
    doubles = [loc for loc, order in bonds if order == 2]
    triples = [loc for loc, order in bonds if order == 3]
    parts = []
    for rows, word in ((doubles, 'ene'), (triples, 'yne')):
        if rows:
            rows = sorted(rows, key=lambda loc: (locant_key(loc[0]), locant_key(loc[1]) if loc[1] else ()))
            multiplier = '' if len(rows) == 1 else MULT[len(rows)]
            parts.append((','.join(map(_bond_text, rows)), multiplier + word))
    if not parts:
        return name
    # 'ane' becomes 'an(a)'; the e is kept only before a multiplier.
    text = name
    for index, (locants, word) in enumerate(parts):
        closed = re.search(r"[\])}]$", text)
        if word in ('ene', 'yne'):
            text = (text.removesuffix('ane') if not index and not closed and text.endswith('ane')
                    and not text.endswith('phane') else _ending(text, word))
            if index:
                text = text.removesuffix('e')
        elif not index and not closed and text.endswith('ane') and not text.endswith('phane'):
            text = text.removesuffix('ne')  # cyclododeca-1,3-diene (P-31.1.1.1)
        elif index:
            text = text.removesuffix('e')
        text += '-' + locants + '-' + word
    return text


def _chemistry(mol, Chem, skeleton, groups, free, blocked):
    """Suffix and prefix operations of the original molecule on one parent."""
    atoms = skeleton.atoms
    result = _Chemistry()
    suffix, owned = [], set()
    if free is not None:
        order = mol.GetBondBetweenAtoms(free, blocked).GetBondTypeAsDouble()
        if order not in (1, 2):
            return None
        kind = 'yl' if order == 1 else 'ylidene'
        suffix.append((kind, free))
    else:
        for group in groups:
            row = suffix_site(mol, group, atoms)
            if row is None:
                continue
            kind, site, members = row
            suffix.append((kind, site))
            owned |= members
        if groups and not suffix or len({kind for kind, _ in suffix}) > 1:
            return None
    for kind, site in suffix:
        result.demand[site] = result.demand.get(site, 0) + _ENDINGS[kind][1]
    nitrogen = _nitrogen_prefixes(mol, Chem, suffix, owned, atoms) if suffix and free is None else ((), frozenset())
    if nitrogen is None:
        return None
    result.nitrogen = nitrogen[0]
    from .ring_units import AMINE_OXIDE, RING_IDE, RING_ION, RING_ONIUM

    oxide = tuple(i for i in sorted(atoms) if mol.GetAtomWithIdx(i).HasProp(AMINE_OXIDE)) if free is None else ()
    owned |= {n.GetIdx() for i in oxide for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.HasProp(AMINE_OXIDE)}
    prefixes, branches, embedded = [], [], owned | nitrogen[1]
    for host in sorted(atoms):
        for bond in mol.GetAtomWithIdx(host).GetBonds():
            root = bond.GetOtherAtomIdx(host)
            if (root in atoms or root in owned or mol.GetAtomWithIdx(root).GetAtomicNum() == 1
                    or free is not None and root == blocked):
                continue
            text, members = branch_prefix(mol, Chem, root, host)
            if not text or root not in members or members & atoms or members & embedded or any(
                    c.isspace() for c in text):
                return None
            embedded |= members
            prefixes.append((host, text, root))
            branches.append((root, host, frozenset(members), text))
    outside = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1} - atoms
    if free is None and embedded != outside:
        return None
    result.charges = tuple((i, 'ylium' if mol.GetAtomWithIdx(i).GetFormalCharge() > 0 else 'uide')
                           for i in sorted(atoms) if mol.GetAtomWithIdx(i).HasProp(RING_ION)) + tuple(
                               (i, 'ium') for i in sorted(atoms) if mol.GetAtomWithIdx(i).HasProp(RING_ONIUM)) + tuple(
                               (i, 'ide') for i in sorted(atoms) if mol.GetAtomWithIdx(i).HasProp(RING_IDE)) + tuple(
                               (i, 'oxide') for i in oxide)
    for i, word in result.charges:
        if word in ('ylium', 'ide'):
            result.demand[i] = result.demand.get(i, 0) + 1
    result.suffix = tuple(suffix)
    result.prefixes = tuple(prefixes)
    result.branches = tuple(branches)
    result.embedded = frozenset(embedded)
    return result


def _without_junction(mol, Chem, root, host):
    """The molecule without the configuration of the double bond to a branch.

    The parent cites that configuration (P-93.5.1.4), so the branch must not
    look for a place for it. None when a centre would change its descriptor.
    """
    bond = mol.GetBondBetweenAtoms(root, host)
    if bond.GetBondType() != Chem.BondType.DOUBLE or not (bond.GetStereo() or bond.HasProp(SHAPE)):
        return mol
    from .stereochemistry import assigned_atom_stereochemistry

    copy = Chem.Mol(mol)
    path = cumulene_path(copy, Chem, copy.GetBondWithIdx(bond.GetIdx()))
    for a, b in zip(path, path[1:]):
        part = copy.GetBondBetweenAtoms(a, b)
        part.ClearProp(SHAPE)
        part.SetStereo(Chem.BondStereo.STEREONONE)
    before, after = (assigned_atom_stereochemistry(graph, Chem, atom_order='idx', include_pseudo=True)
                     for graph in (mol, copy))
    parent = {a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()}
    if [row for row in before if row[0] not in parent] != [row for row in after if row[0] not in parent]:
        return None
    return copy


def branch_prefix(mol, Chem, root, host):
    from .component_mapping import mapped_general_branch
    from .ring_parents import ring_branch_prefix

    mol = _without_junction(mol, Chem, root, host)
    if mol is None:
        return '', frozenset()
    if mol.GetAtomWithIdx(root).IsInRing():
        text, atoms = ring_branch_prefix(mol, Chem, root, host)
        if text:
            return text, atoms
    text, atoms = mapped_general_branch(mol, Chem, root, host)
    if not text and mol.GetAtomWithIdx(root).GetFormalCharge() > 0 and not mol.GetAtomWithIdx(root).IsInRing():
        from .branch_rules import collect_subtree
        from .cationic_prefixes import aminiumylidene_prefix

        atom = mol.GetAtomWithIdx(root)
        text = aminiumylidene_prefix(mol, root, host) or (       # P-73.6
            'azaniumylidene' if atom.GetAtomicNum() == 7 and atom.GetDegree() == 1 and atom.GetTotalNumHs() == 2
            and not atom.GetIsotope() else '')
        return (text, frozenset(collect_subtree(mol, root, host))) if text else ('', frozenset())
    if not text and mol.GetAtomWithIdx(root).IsInRing():
        return ring_branch_prefix(mol, Chem, root, host, None, last_resort=True)
    if (not text and mol.GetAtomWithIdx(root).GetAtomicNum() == 6
            and mol.GetBondBetweenAtoms(root, host).GetBondTypeAsDouble() == 2):
        # P-93.5.1.4: an alkylidene arm cites the configuration of its own chain and rings.
        from .branch.functional_groups import collect_subtree
        from .ylidene_configuration import configured_ylidene_chain

        text = configured_ylidene_chain(mol, Chem, root, host)
        return (text, frozenset(collect_subtree(mol, root, host))) if text else ('', frozenset())
    if not text:
        text, atoms = _ammonium_prefix(mol, root, host)
    if not text:
        text, atoms = _ring_link_prefix(mol, Chem, root, host)
    if not text:
        text, atoms = _hydride_ylidene_prefix(mol, Chem, root, host)
    if not text:
        return _alkylimino_prefix(mol, Chem, root, host)
    return text, atoms


def _hydride_ylidene_prefix(mol, Chem, root, host):
    """P-68.2.2 and P-68.3.2.3.2: phosphanylidene, silylidene ... on a ring atom, with its own substituents."""
    from .branch_rules import collect_subtree
    from .heteroatom_prefixes import branch_prefix as hydride_prefix

    if (mol.GetAtomWithIdx(root).GetAtomicNum() not in (5, 14, 15, 32, 33, 50, 51)
            or mol.GetBondBetweenAtoms(root, host).GetBondTypeAsDouble() != 2):
        return '', frozenset()
    row = hydride_prefix(mol, Chem, root, host)
    return (row[0], frozenset(collect_subtree(mol, root, host))) if row and row[0] else ('', frozenset())


def ylidene_ammonium(atom):
    """Whether the atom is =NH2(+), =NHR(+) or =NR2(+) on a ring, a prefix like imino (P-73.6)."""
    return (atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == 1 and not atom.IsInRing()
            and atom.GetTotalValence() == 4 and any(
                bond.GetBondTypeAsDouble() == 2 and bond.GetOtherAtom(atom).IsInRing()
                and bond.GetOtherAtom(atom).GetAtomicNum() == 6 for bond in atom.GetBonds())
            and all(n.GetAtomicNum() in (1, 6) for n in atom.GetNeighbors()))


def _ammonium_prefix(mol, root, host):
    """P-73.6: azaniumylidene or methanaminiumylidene on a ring atom, without a descriptor of its own."""
    from .branch.functional_groups import collect_subtree
    from .cationic_prefixes import aminiumylidene_prefix

    atom = mol.GetAtomWithIdx(root)
    if not ylidene_ammonium(atom) or atom.GetIsotope() or mol.GetBondBetweenAtoms(root, host).GetStereo():
        return '', frozenset()
    text = aminiumylidene_prefix(mol, root, host) if atom.GetDegree() > 1 else 'azaniumylidene'
    return (text, frozenset(collect_subtree(mol, root, host))) if text else ('', frozenset())


def _ring_link_prefix(mol, Chem, root, host):
    """P-63.2.2.1.1: (ring)oxy or (ring)methyl where the ring has only its von Baeyer name (P-23)."""
    from .formatting import alkyl_to_alkoxy, enclose_name_unit

    atom = mol.GetAtomWithIdx(root)
    far = [n for n in atom.GetNeighbors() if n.GetIdx() != host]
    if ((atom.GetAtomicNum(), atom.GetTotalNumHs()) not in {(8, 0), (6, 2)} or atom.IsInRing()
            or atom.GetFormalCharge() or atom.GetIsotope() or atom.GetNumRadicalElectrons()
            or len(far) != 1 or not far[0].IsInRing()):
        return '', frozenset()
    text, atoms = branch_prefix(mol, Chem, far[0].GetIdx(), root)
    if not text or host in atoms:
        return '', frozenset()
    return alkyl_to_alkoxy(text) if atom.GetAtomicNum() == 8 else enclose_name_unit(text) + 'methyl', atoms | {root}


def _alkylimino_prefix(mol, Chem, root, host):
    """P-62.3.1.2: (methylimino) on a ring atom, without an E/Z descriptor of its own."""
    from .branch.functional_groups import collect_subtree
    from .branch.hetero_atoms import _imino_prefix

    bond, atom = mol.GetBondBetweenAtoms(root, host), mol.GetAtomWithIdx(root)
    if atom.GetAtomicNum() != 7 or atom.IsInRing() or bond.GetBondTypeAsDouble() != 2 or bond.GetStereo():
        return '', frozenset()
    far = [n for n in atom.GetNeighbors() if n.GetIdx() != host]
    if len(far) == 1 and far[0].GetAtomicNum() in {15, 16} and not far[0].IsInRing():
        # P-62.3.1.2 and P-67.1.4.1.1: (diethoxyphosphoryl)imino, (methanesulfonyl)imino.
        from .formatting import enclose_name_unit
        from .modified_acid_names import arm_text

        unit = arm_text(mol, Chem, far[0].GetIdx(), root)
        if not unit.rstrip(')]}').endswith('yl'):
            return '', frozenset()
        unit = unit if unit[0] == '(' and unit[-1] == ')' else enclose_name_unit(unit)
        return unit + 'imino', frozenset(collect_subtree(mol, root, host))
    if len(far) != 1 or far[0].GetAtomicNum() not in {6, 7}:
        return '', frozenset()
    text, atoms = _imino_prefix(mol, root, host), frozenset(collect_subtree(mol, root, host))
    return (text, atoms) if text.endswith(('imino', 'hydrazinylidene')) else ('', frozenset())


def ranked_name(mol, Chem, skeleton, frames, groups=(), *, free=None, blocked=None):
    """(criteria met, name); the criteria also rank equal parents (P-44.4.1)."""
    criteria, configuration, name = ranked_row(mol, Chem, skeleton, frames, groups, free=free, blocked=blocked)
    return criteria + configuration, name


def ranked_row(mol, Chem, skeleton, frames, groups=(), *, free=None, blocked=None):
    """(criteria up to P-45.2, criterion of the configuration as a tuple of one or none, name)."""
    from .component_mapping import MappedComponent, decorate_component
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import isotope_numbering_key, stereo_numbering

    frames = tuple(frames)
    if not frames:
        return (), (), ''
    chemistry = _chemistry(mol, Chem, skeleton, groups, free, blocked)
    if chemistry is None:
        return (), (), ''
    from .ring_units import HETERO, ORDER, keeps_ring_pi

    additive = skeleton.atoms - skeleton.mancude - skeleton.bridge
    choices = _pi_choices(mol, skeleton, additive)
    if not choices:
        return (), (), ''
    unsaturated, cumulated, dehydro = set(), set(), set()
    for a, b in skeleton.edges:
        bond = mol.GetBondBetweenAtoms(a, b)
        if a in skeleton.mancude and b in skeleton.mancude:
            if bond.GetBondType() == Chem.BondType.TRIPLE:
                if skeleton.mancude | skeleton.bridge != skeleton.atoms or any(
                        skeleton.degree[i] != 2 for i in (a, b)):
                    return (), (), ''
                dehydro |= {a, b}  # P-31.2: a mancude double bond less two hydrogen atoms.
                unsaturated |= {a, b}
                continue
            if bond.GetIsAromatic():
                continue
            if bond.GetBondTypeAsDouble() == 2 and (a, b) in skeleton.apart:
                return (), (), ''
            if bond.GetBondTypeAsDouble() == 2:
                cumulated |= unsaturated & {a, b}
                unsaturated |= {a, b}
            elif bond.GetBondTypeAsDouble() != 1:
                return (), (), ''
        elif bond.GetBondTypeAsDouble() > 1 and (a in skeleton.mancude or b in skeleton.mancude) and not (
                (bond.GetIsAromatic() or {a, b} & skeleton.spent) and (a in skeleton.bridge or b in skeleton.bridge)):
            return (), (), ''
    for i in skeleton.mancude:
        atom = mol.GetAtomWithIdx(i)
        if atom.GetIsAromatic() and keeps_ring_pi(atom, skeleton.bonding[i]):
            unsaturated.add(i)
    unsaturated -= skeleton.spent
    if cumulated and not _fully_cumulated(skeleton, unsaturated, cumulated, chemistry):
        return (), (), ''  # Other cumulated bonds need didehydro names.
    if skeleton.vague and (skeleton.vague & {*chemistry.demand, *(host for host, _, _ in chemistry.prefixes)} or any(
            mol.GetAtomWithIdx(i).GetChiralTag() or mol.GetAtomWithIdx(i).GetIsotope() for i in skeleton.vague)):
        return (), (), ''
    states = (_State(),) if cumulated or not skeleton.mancude else hydrogen_states(
        skeleton, frozenset(unsaturated), chemistry.demand)
    if not states:
        return (), (), ''
    if chemistry.charges and any(skeleton.bonding[i] != HETERO[skeleton.numbers[i]][1] for i, word in chemistry.charges
                                 if word == 'ylium' and skeleton.numbers[i] != 6):
        # P-73.2.2.1.2: hydrogen made necessary by the lost hydride of a lambda centre is indicated.
        states = tuple(dict.fromkeys(_State(tuple(sorted(state.indicated + state.added)), (), state.hydro)
                                     for state in states))
    best_fixed = min(frame.fixed for frame in frames)
    frames = [frame for frame in frames if frame.fixed == best_fixed]

    def key_replacement(frame, located):
        rows = [(ORDER[skeleton.numbers[i]], locant_key(located[i])) for i in frame.replacements]
        marks = [(-skeleton.bonding[i], locant_key(located[i])) for i in skeleton.atoms
                 if skeleton.numbers[i] != 6 and skeleton.bonding[i] != HETERO[skeleton.numbers[i]][1]]
        delta = tuple(sorted(locant_key(located[i]) for i in cumulated))
        return (tuple(sorted(loc for _, loc in rows)), tuple(sorted(rows)),
                tuple(sorted(loc for _, loc in marks)), tuple(sorted(marks)), delta)

    def keep(rows, key):
        best, kept = None, []
        for row in rows:
            value = key(row)
            if best is None or value < best:
                best, kept = value, [row]
            elif value == best:
                kept.append(row)
        criteria.append(best)
        return kept

    # P-44.4.1.1 between equal parents: fewer atoms without a double bond.
    criteria = [best_fixed, len(skeleton.mancude - unsaturated)]
    rows = [(frame, dict(frame.locants)) for frame in frames]
    rows = keep(rows, lambda row: key_replacement(*row))
    keys = [{i: locant_key(loc) for i, loc in frame.locants} for frame, _ in rows]
    rows = [(frame, located, key) for (frame, located), key in zip(rows, keys)]
    full = [(frame, located, key, state) for frame, located, key in rows for state in states]
    if len(skeleton.links) == 0:
        # P-14.7.2: indicated hydrogen serves the suffixes when it can serve all of
        # them; otherwise it is as low as possible
        # where neither kind is forced onto fusion atoms.
        sites = {site for _, site in chemistry.suffix
                 if site in skeleton.mancude and chemistry.demand[site] >= skeleton.bonding[site] - skeleton.degree[site]}
        # A bridgehead that is no fusion atom takes it like any other: 1H-1,4-ethanothioxanthene (P-14.7.1).
        bridged = Counter(i for a, b in skeleton.edges for i, other in ((a, b), (b, a)) if other in skeleton.bridge)
        fused = {i for i in skeleton.mancude if skeleton.degree[i] - bridged[i] > 2 and i not in skeleton.bridge}
        crowded = {}
        for state in states:
            count = sum(i in fused and i not in sites for i in (*state.indicated, *state.added))
            crowded[state.indicated] = min(count, crowded.get(state.indicated, count))
        full = keep(full, lambda r: not sites <= set(r[3].indicated))
        lowest = min(((r[2][i], i in fused) for r in full if len(r[3].indicated) == 1 for i in r[3].indicated),
                    default=((), True))
        if lowest[1]:
            full = keep(full, lambda r: crowded[r[3].indicated])
        # P-58.2.3.1.3 (1): else a single one takes that nonfusion atom, whatever hydrogen has to be added.
        if sites and any(len(state.indicated) > 1 for state in states):
            # Of several, the first is as low as possible and the others serve suffixes (P-58.2.3.1.3 (2)):
            # 4,4a-dihydro-2H,5H-benzo[1,2-b:4,3-c']dipyran-5,6(6aH)-dione. The lowest ones stand where
            # nothing has to be added to them: 1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione (P-58.2.3.1.4).
            indicated = [_low(r[2][i] for i in r[3].indicated) for r in full]
            low = min(indicated)
            if all(r[3].added for r, value in zip(full, indicated) if value == low):
                full = keep(full, lambda r: min(r[2][i] for i in r[3].indicated))
                full = keep(full, lambda r: -len(sites.intersection(r[3].indicated)))
    full = keep(full, lambda r: _low(r[2][i] for i in r[3].indicated))
    # P-74.1.1: low locants for the centres of 'uide', then 'ide', 'ylium' and 'ium'.
    mixed = len({word for _, word in chemistry.charges} - {'oxide'}) > 1
    ions = lambda r: tuple(_low(r[2][site] for site, kind in chemistry.charges if kind == word) for word in (
        'uide', 'ide', 'ylium', 'ium')) if mixed else _low(r[2][site] for site, _ in chemistry.charges)
    ends = lambda r: _low(r[2][site] for _, site in chemistry.suffix)
    # P-73.6: free valences are low before the cationic centres of a prefix, P-74.1.2: those before other suffixes.
    for low in (ions, ends) if free is None else (ends, ions):
        full = keep(full, low)
    if any(state.added for state in states):
        # P-58.2.2.2: added hydrogen belongs to peripheral atoms when there is a choice.
        whole = [ring for ring in mol.GetRingInfo().AtomRings()
                 if skeleton.mancude.issuperset(ring) and skeleton.bridge.isdisjoint(ring)]
        inner = {i for i in skeleton.mancude if sum(i in ring for ring in whole) > 2}
        full = keep(full, lambda r: len(inner.intersection(r[3].added)))
    expanded = []
    for frame, located, key, state in full:
        after = _sequence(frame.locants)
        for choice in choices:
            bonds = tuple((bond_locant(located[a], located[b], lambda x, y: after.get(x) == y), order)
                          for a, b, order in choice)
            expanded.append((frame, located, key, state, bonds))
            if len(expanded) > 200000:
                return (), (), ''
    expanded = keep(expanded, lambda r: (
        sum(bool(loc[1]) for loc, _ in r[4]),
        _low([r[2][i] for i in (*r[3].hydro, *r[3].added, *dehydro)] + [_bond_key(loc) for loc, _ in r[4]]),
        _low(r[2][i] for i in dehydro),
        tuple(sorted(_bond_key(loc) for loc, order in r[4] if order == 2)),
        tuple(sorted(locant_key(loc[1]) for loc, _ in r[4] if loc[1])),
        tuple(sorted(r[2][i] for i in r[3].added))))
    # P-45.2.1 between equal parents: more substituents cited as prefixes.
    counted = len(criteria)
    criteria.append(-len(chemistry.prefixes))
    expanded = keep(expanded, lambda r: _low(r[2][host] for host, _, _ in chemistry.prefixes))
    order = {text: prefix_alphabetization_key(text) for _, text, _ in chemistry.prefixes}
    expanded = keep(expanded, lambda r: tuple(loc for _, _, loc in sorted(
        (order[text], text, r[2][host]) for host, text, _ in chemistry.prefixes)))
    if any(site is not None for site, _ in chemistry.nitrogen):
        expanded = keep(expanded, lambda r: tuple(loc for _, _, loc in sorted(
            (prefix_alphabetization_key(text), text, r[2][site]) for site, text in chemistry.nitrogen)))
    if chemistry.nitrogen:
        # Between parents the prefixes on the suffix count as well, and N is lower than any numeral (P-45.2.1 to P-45.2.3).
        located = expanded[0][2]
        cited = sorted([(order[text], text, located[host]) for host, text, _ in chemistry.prefixes] + [
            (prefix_alphabetization_key(text), text, (0, '', 0, located[site] if site is not None else ()))
            for site, text in chemistry.nitrogen])
        criteria[counted:] = [-len(cited), _low(loc for _, _, loc in cited), tuple(loc for _, _, loc in cited)]
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        expanded = keep(expanded, lambda r: isotope_numbering_key(mol, dict(r[0].locants)))
    configuration = ()
    if len(expanded) > 1 and Chem.FindMolChiralCenters(mol, useLegacyImplementation=False) or any(
            bond.GetStereo() for bond in mol.GetBonds()) or has_shape(mol):
        expanded = keep(expanded, lambda r: stereo_numbering(mol, dict(r[0].locants)))
        configuration = (criteria.pop(),)
    names = set()
    for frame, located, _, state, bonds in expanded[:64]:
        parent = write_parent(skeleton, frame, located, state, bonds, chemistry, cumulated, dehydro)
        if not parent:
            return (), (), ''
        atoms = skeleton.atoms
        component = MappedComponent(
            parent, frame.locants, atoms, (*(('N' if site is None else f'N^{located[site]}', text)
                                             for site, text in chemistry.nitrogen),
                                           *((located[host], text) for host, text, _ in chemistry.prefixes)),
            chemistry.embedded, systematic_parent=True, ring_frame=True,
            nitrogen_site_locants=bool(chemistry.nitrogen),
            prefix_branch_ownership=() if chemistry.suffix else chemistry.branches)
        name = decorate_component(mol, Chem, component)
        if not name:
            return (), (), ''
        # P-62.5: the class name follows the name of the whole amine.
        oxides = sorted((located[i] for i, word in chemistry.charges if word == 'oxide'), key=locant_key)
        word = (MULT[len(oxides)] if oxides[1:] else '') + 'oxide'
        name += f' {",".join(map(str, oxides))}-{word}' if oxides else ''
        names.add(name)
        if (table := LOCATED.get()) is not None:
            table[name] = dict(located)
    return (tuple(criteria), configuration, min(names, key=lambda text: (len(text), text))) if names else ((), (), '')


# P-62.2.1.1.1, P-63.1.1.1, P-65.1.1.1, P-66.1.1.1.2, P-66.5.1.1.1 and P-66.6.1.1.1.
_RETAINED_BENZENES = {'ol': 'phenol', 'amine': 'aniline', 'carboxylic acid': 'benzoic acid',
                      'carboxamide': 'benzamide', 'carbonitrile': 'benzonitrile', 'carbaldehyde': 'benzaldehyde'}


def _fully_cumulated(skeleton, unsaturated, cumulated, chemistry):
    """P-25.7.1: whether double bonds everywhere and the two at the cited atoms settle a fused parent."""
    if (chemistry.demand or skeleton.links or skeleton.bridge or skeleton.mancude != skeleton.atoms
            or any(skeleton.degree[i] != 2 for i in cumulated)):
        return False
    return all(i in unsaturated for i in skeleton.mancude if skeleton.bonding[i] > skeleton.degree[i])


def write_parent(skeleton, frame, located, state, bonds, chemistry, cumulated=frozenset(), dehydro=()):
    from .ring_units import join_replacements

    def cite(atoms, tail=''):
        return ','.join(loc + tail for loc in sorted((located[i] for i in atoms), key=locant_key))

    pieces = []
    # A partly mancude parent (spiro, phane) needs its hydro locants.
    # So does one with a double bond from a bridge to one of two bridgeheads.
    complete = not skeleton.links and not skeleton.spent and skeleton.mancude | skeleton.bridge == skeleton.atoms and len(
        {*state.hydro, *state.indicated, *state.added, *(site for _, site in chemistry.suffix), *(site for site, word in chemistry.charges if word not in ('ium', 'oxide'))}) == sum(
            skeleton.bonding[i] > skeleton.degree[i] for i in skeleton.mancude)
    # P-58.2.3.1.2: hydro prefixes keep their locants beside indicated hydrogen that
    # is left over once other indicated hydrogen accommodates the suffixes.
    held = {site for _, site in chemistry.suffix if site in state.indicated and chemistry.demand.get(site, 0) == 2}
    complete = complete and not (held and set(state.indicated) - held)
    if dehydro:
        pieces.append(cite(dehydro) + '-' + MULT[len(dehydro)] + 'dehydro')
    if state.hydro:
        word = _hydro_word(len(state.hydro))
        if not word:
            return ''
        # P-14.3.4.5: no locants when every position is hydrogenated.
        pieces.append(word if complete else cite(state.hydro) + '-' + word)
    if state.indicated:
        pieces.append(cite(state.indicated, 'H'))
    name = frame.bracket if frame.bracket and (bonds or chemistry.suffix or chemistry.charges) else frame.name
    if chemistry.suffix and chemistry.suffix[0][0] in _GROUPS and skeleton.mancude == skeleton.atoms:
        name = _multiplied_component(name)
    front = ''
    if frame.replacements:
        front = join_replacements(replacement_groups(
            skeleton.numbers, skeleton.bonding, [(i, located[i]) for i in frame.replacements], True))
        if front is None:
            return ''
    marks = {located[i]: f'lambda{skeleton.bonding[i]}' for i in frame.marks}
    for i in cumulated:
        marks[located[i]] = marks.get(located[i], '') + 'delta2'
    if marks:
        opened = re.match(r"\[?((?:\d+'*[a-z]?(?:\^\w+)?,)*\d+'*[a-z]?(?:\^\w+)?)(?=[-:])", name)
        cited = opened.group(1).split(',') if opened and not name.startswith('[') else []
        if cited and set(marks) <= set(cited) and ':' not in name[:opened.end() + 1]:
            done = set()
            for k, loc in enumerate(cited):
                if loc in marks and loc not in done:
                    cited[k] = loc + marks[loc]
                    done.add(loc)
            name = ','.join(cited) + name[opened.end():]
        else:
            text = ','.join(loc + marks[loc] for loc in sorted(marks, key=locant_key))
            pieces.append(text)
    # An 'a' prefix joins a hydride that begins with a letter or bracket directly.
    if front:
        name = front + ('-' if name[0].isdigit() else '') + name
    if len(bonds) == len(skeleton.edges) == len(skeleton.atoms) and name.endswith('ane') and all(
            order == 2 for _, order in bonds):
        name = name.removesuffix('ne') + MULT[len(bonds)] + 'ene'  # P-31.1.3.3
    else:
        name = _unsaturation_text(name, bonds)
    # P-74.1.2 and P-73.6: the cationic centres of the hydride precede its other endings.
    words = [word for word in ('ium', 'ylium', 'ide', 'uide') if any(kind == word for _, kind in chemistry.charges)]
    for word in words:
        sites = [site for site, kind in chemistry.charges if kind == word]
        if sites:
            ending = (word if len(sites) == 1 else MULT[len(sites)] + word if word in ('ium', 'ide') else
                      {2: 'bis', 3: 'tris', 4: 'tetrakis'}.get(len(sites), '?') + f'({word})')
            locants = cite(sites)
            if state.added and not chemistry.suffix and word == words[-1]:
                locants += '(' + cite(state.added, 'H') + ')'
            name = _ending(name, ending) + '-' + locants + '-' + ending
    if chemistry.suffix:
        kind = chemistry.suffix[0][0]
        word = _multiple(len(chemistry.suffix), _ENDINGS[kind][0])
        if not word:
            return ''
        locants = cite([site for _, site in chemistry.suffix])
        if state.added:
            locants += '(' + cite(state.added, 'H') + ')'
        # P-16.7.1: a numerical prefix before the suffix keeps the 'e'.
        retained = _RETAINED_BENZENES.get(word) if name == 'benzene' and locants == '1' else None
        name = retained or (
            name if len(chemistry.suffix) > 1 else _ending(name, word)) + '-' + locants + '-' + word
    elif state.added and not chemistry.charges:
        return ''
    text = ''
    for piece in pieces:
        if text and not text.endswith('-') and piece[0].isdigit():
            text += '-'
        text += piece
    if text:
        joined = '' if pieces[-1].endswith('hydro') and not re.match(r'\d|a?s-', name) else '-'
        text += joined
    return text + name


def _hydro_word(count):
    from .number_terms import basic_number_term

    if count % 2:
        return ''
    word = basic_number_term(count)
    return word + 'hydro'
