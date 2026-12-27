"""P-51.4.1.1 and P-51.4.1.3: 'a' chains whose suffix group is no carboxylic acid, ester or carboxamide.

The chain with four or more heterounits is the parent of every other suffix
class, too, whatever rings and configuration its substituents have. The classes
are tried in the order of P-41 and P-43; a senior class that has other writers
ends the search.
"""
from __future__ import annotations

from .heterochain_parents import _units
from .replacement_chain_writer import ChainGroup, written_chains

_HALIDES = (('fluoride', 'F'), ('chloride', 'Cl'), ('bromide', 'Br'), ('iodide', 'I'))
# (suffix or '' where other writers name the class, SMARTS with the chain atom first, {place in the match: N marks})
_CLASSES = (
    ('sulfonate', '[#6][SX4](=[OX1])(=[OX1])[OX1-]', {}),
    ('sulfinate', '[#6][SX3](=[OX1])[OX1-]', {}),
    ('', '[-;!$([N-]=[N+]=[N,C]);!$([O-][N+])]', {}),
    ('', '[CX3](=O)[OX2H1]', {}),
    ('thioic S-acid', '[CX3;!R]([#6])(=[OX1])[SX2H1]', {}),
    ('thioic O-acid', '[CX3;!R]([#6])(=[SX1])[OX2H1]', {}),
    ('dithioic acid', '[CX3;!R]([#6])(=[SX1])[SX2H1]', {}),
    ('', '[CX3](=[O,S,N])[O,S;H1]', {}),
    ('sulfonic acid', '[#6][SX4](=[OX1])(=[OX1])[OX2H1]', {}),
    ('sulfinic acid', '[#6][SX3](=[OX1])[OX2H1]', {}),
    ('', '[#5,#14,#15,#16,#33,#34,#51,#52;!$([#14;!$([#14][OH])])]~[O,S,Se;H1]', {}),
    ('', '[CX3;!R](=[O,S,N])[OX2;!R]', {}),
    ('thioate', '[CX3;!R]([#6])(=[OX1])[SX2;!R][#6]', {}),
    ('', '[CX3;!R](=[O,S,N])[SX2;!R]', {}),
    ('', '[S,P,As,B,Si,Se](=O)[O,S]', {}),
    ('', '[P,B,As][O,S,N,F,Cl,Br,I]', {}),
    *((f'oyl {word}', f'[CX3;!R]([#6])(=[OX1])[{symbol}]', {}) for word, symbol in _HALIDES),
    ('', '[CX3](=[O,S,N])[F,Cl,Br,I]', {}),
    *((f'{acyl}yl {word}', f'[#6]{acid}[{symbol}]', {})
      for acyl, acid in (('sulfon', '[SX4](=[OX1])(=[OX1])'), ('sulfin', '[SX3](=[OX1])'))
      for word, symbol in _HALIDES),
    ('', '[CX3;!R]([#6,#1])(=[OX1])[NX3;!$(N[#7])]', {}),
    ('thioamide', '[CX3;!R]([#6])(=[SX1])[NX3;!$(N[#7])]', {3: ''}),
    ('imidamide', '[CX3;!R]([#6])(=[NX2H1])[NX3H2]', {}),
    ('', '[CX3]([#6,#1])(=[NX2])[NX3]', {}),
    ('sulfonamide', '[#6][SX4](=[OX1])(=[OX1])[NX3;!$(N[#7])]', {4: ''}),
    ('sulfinamide', '[#6][SX3](=[OX1])[NX3;!$(N[#7])]', {3: ''}),
    ('amide', '[CX3;!R](=[OX1])([NX3H2])[NX3;!R;!$(N[#7]);!$(N[CX3]=[O,S,N])]', {2: ''}),
    ('', '[CX3;!R](=[O,S,N])([#7])[#7]', {}),
    ('hydrazide', '[CX3;!R]([#6])(=[OX1])[NX3;!R][NX3;!R]', {3: '', 4: '\N{PRIME}'}),
    ('', '[#6X3,#6X2,#16]=,-[OX1,SX1,NX2,NX3;!$(N=[N+]);!$([N+](=O)[O-])]~[#7,#8;!$(N(=O)O);!$([N]=[N+]);!$([OX2][#6])]', {}),
    ('nitrile', '[CX2;!R]([#6])#[NX1]', {}),
    ('', 'C#N', {}),
    ('al', '[CX3H1;!R](=[OX1])[#6]', {}),
    ('', '[CX3;!$([CX3]([#6,#1])(=O)[#6,#1])]=[O,S,Se]', {}),
    ('', '[CX3](=[S,Se])', {}),
    ('one', '[#6X3]([#6])(=[OX1])[#6]', {}),
    ('ol', '[#6][OX2H1]', {}),
    ('thiol', '[#6][SX2H1]', {}),
    ('', '[O,S;H1;!$([OX2][OX2][#6])]', {}),
    ('selenol', '[#6][Se;H1]', {}),
    ('peroxol', '[#6][OX2][OX2H1]', {}),
)
_AMINE = '[NX3;!R;$(N[#6]);!$(N~[!#6;!#1]);!$(N[#6]=[O,S,N]);!$(NC#N)]'
_IMINE = '[CX3;!R]([#6])=[NX2H1]'
_AMINIUM = '[NX4+;!R;!$(N~[!#6;!#1])]'


def functional_chain_name(mol, Chem, name):
    """The 'a' chain with the principal groups of its senior class as suffixes, or ''."""
    from .acyclic_parent_scope import may_hold_replacement_chain
    from .prefix_presentation import normalize_enclosing_marks

    if not may_hold_replacement_chain(mol) or not 9 <= mol.GetNumHeavyAtoms() <= 150 or (
            'oate' in name and 'sulfon' not in name and 'thio' not in name):
        return ''
    if mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        return ''
    if 'borono' in name and ' ' not in name:
        return _boronic_acid(mol, Chem)
    word, options, ring_count = _principal(mol)
    options = [groups for groups in options if _plain(mol, groups)]
    if word == 'amine':
        plans = _amine_chains(mol, Chem, ring_count) if _plain(mol, ()) else []
    else:
        plans = _senior_chains(mol, Chem, options, ring_count)
    if not plans or word != 'amine' and len(plans[0][1]) == 1 < len(options[0]) and name.endswith(')'):
        return ''                   # a multiplicative name expresses two of the groups (P-44.1.1)
    if any(a is not b and a.anchor == b.anchor and any(
            mol.GetAtomWithIdx(n).GetDegree() > 1 for n, _marks in a.nitrogens) for _path, own in plans for a in own for b in own):
        return ''                   # two substituted nitrogen atoms on one locant (P-62.2.4.1.2)
    words = ''
    if word == 'thioate':
        words, groups = _organyl_word(mol, Chem, options[0])
        if not words:
            return ''
        plans = [(path, groups) for path, _own in plans]
    rows = [row for path, own in plans for row in written_chains(mol, Chem, path, own, word)]
    return normalize_enclosing_marks(words + min(rows)[1]) if rows else ''


def _organyl_word(mol, Chem, groups):
    """P-65.6.3.3.7.1: the S-organyl word of the only thioester, and its group with the organyl atoms."""
    from .component_mapping import mapped_general_branch
    from .formatting import enclose_name_unit

    if len(groups) != 1:
        return '', groups
    group, = groups
    link = next(i for i in group.atoms if mol.GetAtomWithIdx(i).GetDegree() == 2)
    root = next(n.GetIdx() for n in mol.GetAtomWithIdx(link).GetNeighbors() if n.GetIdx() != group.anchor)
    text, atoms = mapped_general_branch(mol, Chem, root, link)
    if not text or atoms & (group.atoms | {group.anchor}):
        return '', groups
    return f'S-{text if text.isalpha() else enclose_name_unit(text)} ', (
        ChainGroup(group.anchor, group.atoms | atoms),)


def _boronic_acid(mol, Chem):
    """P-68.1.4.1 and P-41, class 7: the acid on the 'a' substituent chain, never a borono prefix on the chain."""
    from .formatting import enclose_name_unit
    from .replacement_substituent_chains import replacement_chain_branch

    boron = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 5]
    if len(boron) != 1 or sorted((n.GetAtomicNum(), n.GetTotalNumHs()) for n in boron[0].GetNeighbors())[1:] != [
            (8, 1), (8, 1)] or any(a.GetFormalCharge() for a in mol.GetAtoms()) or any(
                query_word == '' and _has(mol, query) for query_word, query, _marks in _CLASSES[2:4]):
        return ''
    host = next((n for n in boron[0].GetNeighbors() if n.GetAtomicNum() == 6), None)
    if host is None:
        return ''
    text, atoms = replacement_chain_branch(mol, Chem, host.GetIdx(), boron[0].GetIdx())
    return enclose_name_unit(text) + 'boronic acid' if len(atoms) == mol.GetNumAtoms() - 3 else ''


def _has(mol, query):
    from .class_followups import _matches

    return bool(_matches(mol, query))


def _principal(mol):
    """(suffix, [the groups off the rings, in each way to choose their hosts], most groups on one ring system)."""
    from .class_followups import _matches

    none = '', [], 0
    if any(a.GetFormalCharge() > 0 and a.GetAtomicNum() == 7 for a in mol.GetAtoms()):
        cations = _matches(mol, _AMINIUM)
        if len(cations) == 1 and not any(a.GetFormalCharge() < 0 and not _has(mol, '[O-][N+](=O)')
                                         for a in mol.GetAtoms()):
            return _amines(mol, cations, 'aminium')
    for word, query, marks in _CLASSES:
        rows = _matches(mol, query)
        if not rows:
            continue
        if not word:
            return none
        groups = []
        for row in rows:
            # The other carbon atoms of a pattern, and the inner nitrogen atom of a urea, are only hosts.
            own = {i for i in row[1:] if mol.GetAtomWithIdx(i).GetAtomicNum() != 6}
            if word == 'amide':
                own.discard(row[3])
            groups.append(ChainGroup(row[0], frozenset(own), tuple((row[k], mark) for k, mark in marks.items())))
        free = [group for group in groups if not _on_ring(mol, group)]
        if not free or len(free) > 6:
            return none
        return word, [free], _most_on_ring(mol, [group for group in groups if group not in free])
    imines = _matches(mol, _IMINE)
    amines = {n for n, in _matches(mol, _AMINE)}
    others = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.IsInRing()} - amines
    if imines and not amines and others == {imines[0][-1]}:
        return 'imine', [[ChainGroup(imines[0][0], frozenset(imines[0][-1:]), ())]], 0
    from .prefix_only_groups import prefix_only_atoms

    if not amines or len(amines) > 12 or others - set(prefix_only_atoms(mol)):
        return none
    return 'amine', [], _most_on_ring(mol, [ChainGroup(n, frozenset((n,)), ()) for n in amines])


def _amines(mol, rows, word):
    """P-62.2.4.1.2: any carbon ligand of the nitrogen atom can be the host in the parent."""
    from itertools import product

    choices = []
    for nitrogen, in rows:
        hosts = [n for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors()]
        if any(n.IsInRing() for n in hosts):
            return '', [], 0
        choices.append([ChainGroup(n.GetIdx(), frozenset((nitrogen,)), ((nitrogen, ''),)) for n in hosts])
    return word, [groups for groups in product(*choices) if len({g.anchor for g in groups}) == len(groups)], 0


def _amine_chains(mol, Chem, ring_count):
    """[(chain, its amine groups)] of an amine or a complex polyamine (P-62.2.4.1.3).

    A nitrogen atom inside the chain is a heterounit, one beside it is a suffix.
    """
    from .class_followups import _matches
    from .replacement_chain_amides import chain_rank
    from .replacement_substituent_chains import chains_through

    amines = {n for n, in _matches(mol, _AMINE)}
    hosts = {n.GetIdx(): {m.GetIdx() for m in n.GetNeighbors()} & amines for n in mol.GetAtoms()
             if n.GetAtomicNum() == 6 and not n.IsInRing()}
    hosts = {i: own for i, own in hosts.items() if own}
    rows = {}
    for host, own in hosts.items():
        for nitrogen in own:
            for path in chains_through(mol, host, frozenset((nitrogen,))):
                if _units(mol, path) > 3:
                    beside = [(i, n) for i in path for n in hosts.get(i, ()) if n not in path]
                    if len({n for _i, n in beside}) == len(beside):
                        rows[min(path, path[::-1])] = (-len(beside), *chain_rank(mol, path)), beside
    best = min((rank for rank, _beside in rows.values()), default=None)
    if best is None or -best[0] <= ring_count or -best[0] < _on_carbon_chain(mol, Chem, hosts):
        return []
    found = [(path, tuple(ChainGroup(i, frozenset((n,)), ((n, ''),)) for i, n in beside))
             for path, (rank, beside) in rows.items() if rank == best]
    return found if len(found) <= 24 else []


def _on_carbon_chain(mol, Chem, hosts):
    """Most amine groups on one carbon chain, the suffixes of the substitutive name (P-51.4.1.3)."""
    most = max(map(len, hosts.values()))
    for one in hosts:
        for two in hosts:
            if one < two:
                path = Chem.GetShortestPath(mol, one, two)
                if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing() for i in path):
                    most = max(most, len(set().union(*(hosts.get(i, set()) for i in path))))
    return most


def _on_ring(mol, group):
    """Whether the group is on a ring, itself or, as a carbaldehyde, through its own carbon atom."""
    anchor = mol.GetAtomWithIdx(group.anchor)
    beyond = [n for n in anchor.GetNeighbors() if n.GetIdx() not in group.atoms]
    return anchor.IsInRing() or any(mol.GetAtomWithIdx(i).IsInRing() for i in group.atoms) or (
        len(beyond) == 1 and beyond[0].IsInRing() and anchor.GetTotalNumHs() < 2 and anchor.GetDegree() + anchor.GetTotalNumHs() < 4)


def _most_on_ring(mol, groups):
    from .mapped_ring_parents import ring_systems

    if not groups:
        return 0
    return max(sum(bool({group.anchor, *(n.GetIdx() for n in mol.GetAtomWithIdx(group.anchor).GetNeighbors())} & set(
        system)) for group in groups) for system in ring_systems(mol)) if mol.GetRingInfo().NumRings() else 0


def _plain(mol, groups):
    from .prefix_only_groups import prefix_only_atoms
    from .replacement_substituent_chains import _other_element

    own = frozenset().union(*(group.atoms for group in groups))
    own |= set(prefix_only_atoms(mol))
    return not any(a.GetIdx() not in own and (a.GetFormalCharge() or _other_element(a)) for a in mol.GetAtoms())


def _senior_chains(mol, Chem, options, ring_count):
    """[(chain, its groups)]: most groups (P-44.1.1), then P-44.3 and P-44.4.1.1; four or more heterounits."""
    from .replacement_chain_amides import chain_rank
    from .replacement_substituent_chains import chains_through

    rows = {}
    for groups in options:
        for group in groups:
            for path in chains_through(mol, group.anchor, group.atoms):
                own = tuple(g for g in groups if g.anchor in path and not g.atoms & set(path))
                if _units(mol, path) > 3 and (len(options) == 1 or len(own) == len(groups)):
                    rows[min(path, path[::-1]), own] = -len(own), *chain_rank(mol, path)
    best = min(rows.values(), default=None)
    if best is None or -best[0] <= ring_count or -best[0] < len(options[0]) and _joined(
            mol, Chem, options[0]) > -best[0]:
        return []
    found = [row for row, rank in rows.items() if rank == best]
    return found if len(found) <= 12 else []


def _joined(mol, Chem, groups):
    """At most how many of the groups one carbon chain could carry (P-51.4.1.3)."""
    return 1 + max(sum(a is not b and (a.anchor == b.anchor or all(
        mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing()
        for i in Chem.GetShortestPath(mol, a.anchor, b.anchor))) for b in groups) for a in groups)
