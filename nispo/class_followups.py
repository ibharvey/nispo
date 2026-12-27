"""Functional classes named from a related compound (P-61 to P-77).

Each rule exchanges one group for a group whose name the ordinary engine
writes, names that compound and exchanges the one word of the name back. A
halogen that the molecule lacks marks the place of a detachable prefix; a
carboxylic acid, an oxygen link or an oxo group marks a suffix or a link of
the same standing. A rule that does not find its word exactly once declines.
"""
from __future__ import annotations

import re
from collections import Counter
from functools import lru_cache

from .amine_oxide_names import _nested, _run, fused_marker, marker_left
from .formatting import format_prefixes
from .hetero_prefix_names import prefix_text
from . import nitrogen_acid_followups as nitrogen_acids
from . import oxy_class_followups as more
from .ion_followups import CHARGED, LABELLED
from .modified_acid_names import arm_text, merge_prefixes, order, split_prefixes
from .molecule_iteration import iter_atoms
from .naming_methods import MethodDecision
from .configuration_census import configured
from .replacement_chain_suffixes import terminal_chain_name
from .small_carbon_classes import cumulated_chalcogen_name

_MARKERS = ((35, 'bromo'), (53, 'iodo'), (17, 'chloro'), (9, 'fluoro'))
_HALIDE = {9: 'fluoride', 17: 'chloride', 35: 'bromide', 53: 'iodide'}


@lru_cache(maxsize=128)
def _query(smarts):
    from rdkit import Chem
    return Chem.MolFromSmarts(smarts)


def _matches(mol, smarts):
    return mol.GetSubstructMatches(_query(smarts))


def _name(copy, Chem, removed=()):
    """Engine name of an edited copy after ``removed`` atoms are deleted."""
    from .modified_acid_prefixes import _named
    for idx in sorted(set(removed), reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    for atom in related.GetAtoms():
        if atom.HasProp('_open'):
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    return re.sub(r'\^\((\d+)\)', r'^\1', _named(Chem.MolToSmiles(related)))


def _turn(copy, idx, number, charge=0):
    """Make the atom another element with ordinary hydrogen filling."""
    atom = copy.GetAtomWithIdx(idx)
    atom.SetAtomicNum(number)
    atom.SetFormalCharge(charge)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(False)


def _bond(copy, a, number, kind):
    b = copy.AddAtom(type(copy.GetAtomWithIdx(a))(number))
    copy.AddBond(a, b, kind)
    return b


def _side(mol, root, blocked):
    from .branch_rules import collect_subtree
    return set(collect_subtree(mol, root, blocked))


def _free_markers(mol):
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    return [row for row in _MARKERS if row[0] not in present]


def exchange(name, back):
    """``name`` with every marker word exchanged for its prefix, or ''."""
    from .prefix_presentation import normalize_enclosing_marks
    lead = ''
    if fused_marker(name, back):
        return ''
    if ' ' in name and not re.search(r' (?:[A-Z][A-Za-z]*-)?(?:acid|oxide)$', name):
        lead, name = name.rsplit(' ', 1)
        lead += ' '
    if marker_left(lead, back):
        return ''
    split = split_prefixes(name)
    if split is None:
        return ''
    if not split[0]:
        body = split[1]
        word = next((w for w in back if re.match(rf'[(\[{{]*{w}', body)), None)
        if word is None or len(back) != 1 or body.count(word) != 1:
            return ''
        # Compound words keep the marker's place: (bromoamino), bromomethyl.
        text = back[word]
        new = body.replace(word, _run([text]) if text.isalpha() else f'({text})')
        new = re.sub(r'^([a-z]+ylimino)(?=acet)', r'(\1)', new)       # P-16.5.1.1
        return normalize_enclosing_marks(lead + new)
    rows = []
    for locant, text in split[0]:
        text = back.get(text) or _nested(text, back)
        if marker_left(text, back):
            return ''
        rows.append((locant, text))
    if marker_left(split[1], back):
        return ''
    return normalize_enclosing_marks(lead + format_prefixes(rows, hierarchical_enclosures=True)
                                     + ('-' if split[1][:1].isdigit() else '') + split[1])


def _with_prefixes(mol, Chem, cuts):
    """Name with the branches ``[(host, root, text)]`` cited as given."""
    free, words, removed, copy = _free_markers(mol), {}, set(), Chem.RWMol(mol)
    for host, root, text in cuts:
        if text not in words:
            if not free or not text:
                return ''
            words[text] = free.pop(0)
        branch = _side(mol, root, host)
        if host in branch:
            return ''
        _bond(copy, host, words[text][0], Chem.BondType.SINGLE)
        removed |= branch
    name = _name(copy, Chem, removed)
    return exchange(name, {word: text for text, (_n, word) in words.items()}) if name else ''


# ---------------------------------------------------------------- prefixes

def _hydrazine_acid(mol, Chem, numbers):
    """P-68.3.1.2: hydrazinesulfonic and -sulfinic acids."""
    from .stand_in_names import _nitrogen_acid
    return _nitrogen_acid(mol, Chem, numbers) if mol.GetNumHeavyAtoms() < 7 else ''


def _halogen_oxo(mol, Chem, _n):
    """P-67.1.4: chlorosyl, chloryl and perchloryl groups are only prefixes."""
    rows = []
    for host, root in _matches(mol, '[#6][Cl,Br,I;+1,+2,+3]'):
        atom = mol.GetAtomWithIdx(root)
        ends = [n for n in atom.GetNeighbors() if n.GetIdx() != host]
        if any(n.GetAtomicNum() != 8 or n.GetFormalCharge() != -1 for n in ends) or (
                len(ends) != atom.GetFormalCharge()):
            return ''
        stem = {17: 'chlor', 35: 'brom', 53: 'iod'}[atom.GetAtomicNum()]
        rows.append((host, root, {1: stem + 'osyl', 2: stem + 'yl', 3: 'per' + stem + 'yl'}[len(ends)]))
    return _with_prefixes(mol, Chem, rows) if rows else ''


_PSEUDOHALIDES = (('[NX2]=[CX2]=[OX1]', 'isocyanato'), ('[NX2]=[CX2]=[SX1]', 'isothiocyanato'),
                  ('[NX2]=[CX2]=[$([Se]);X1]', 'isoselenocyanato'), ('[OX2][CX2]#[NX1]', 'cyanato'),
                  ('[SX2][CX2]#[NX1]', 'thiocyanato'), ('[$([Se]);X2][CX2]#[NX1]', 'selenocyanato'))


def _pseudohalide_beside_sulfonic(mol, Chem, _n):
    """P-41, P-61.8/P-61.9: beside a sulfur acid, sulfone or sulfoxide a cyanato, thiocyanato or
    isocyanato group is a prefix; so is an isocyanato group beside a hydroxy, amino, ether or sulfide group."""
    rows = _PSEUDOHALIDES
    if not _matches(mol, '[#6][SX4](=O)(=O)[OX2H1,NX3,#6]') and not _matches(mol, '[#6][SX3](=O)[OX2H1,NX3,#6]'):
        if not _matches(mol, '[CX4,c;!$(C~[!#6;!#1]~[!#6;!#1])][OX2H1,NX3H2,$([OX2,SX2][CX4,c])]') or _matches(
                mol, '[#6]=[O,S;!$([O,S]=C=N)]'):
            return ''
        rows = _PSEUDOHALIDES[:2]
    cuts = [(host, root, text) for smarts, text in rows
            for host, root, _c, _end in _matches(mol, '[#6]' + smarts)]
    return _with_prefixes(mol, Chem, cuts) if cuts else ''


def _cyanodiazenyl(mol, Chem, _n):
    """P-41, P-68.3.1.3.2: N=N-CN on carbon is a cyanodiazenyl prefix beside an imidic acid group."""
    if not _matches(mol, '[CX3](=[NX2])[OX2]'):
        return ''
    cuts = [(host, root, 'cyanodiazenyl') for host, root, *_ in _matches(mol, '[#6][NX2]=[NX2][CX2]#[NX1]')]
    return _with_prefixes(mol, Chem, cuts) if cuts else ''


def _trithiosulfo(mol, Chem, _n):
    """P-65.3.2.3: beside a senior acid, S(=S)(=S)-SH is trithiosulfo."""
    rows = [(m[0], m[1], 'trithiosulfo') for m in _matches(mol, '[#6][SX4](=[SX1])(=[SX1])[SX2H1]')]
    if len(rows) not in {1, 3} or not _matches(mol, '[#6]C(=O)[OX2H1]') + _matches(mol, '[#6]S(=O)(=O)[O,S;H1]'):
        return ''
    name = _with_prefixes(mol, Chem, list(dict.fromkeys(rows)))
    return name if name.endswith('acid') else ''


def _with_ylidenes(mol, Chem, rows):
    """Name with the groups ``[(host, root, text)]`` on double bonds cited as given.

    A sulfanylidene group keeps their places; the senior class of the
    molecule must therefore rank before thioketones."""
    if any(a.GetAtomicNum() == 16 and a.GetDegree() == 1 for a in mol.GetAtoms()) or len({t for *_x, t in rows}) != 1:
        return ''
    copy, removed = Chem.RWMol(mol), set()
    for host, root, text in rows:
        branch = _side(mol, root, host)
        if host in branch or not text:
            return ''
        _bond(copy, host, 16, Chem.BondType.DOUBLE)
        removed |= branch
    name = _name(copy, Chem, removed)
    if len(re.findall('sulfanylidene', name)) != 1 or not name.endswith((' acid', 'ate')):
        return ''
    return exchange(name, {'sulfanylidene': rows[0][2]})


def _sulfonylimino(mol, Chem, _n):
    """P-66.1.1.4.3: beside a carboxylic acid or ester C=N-SO2-R is a (sulfonyl)imino prefix."""
    rows = {m[1]: m for m in _matches(mol, '[#6]=[NX2][SX4](=[OX1])(=[OX1])[#6]')}
    if not rows or not _matches(mol, '[#6]C(=O)[OX2]'):
        return ''
    texts = [(m[0], n, prefix_text(mol, Chem, m[2], n)) for n, m in rows.items()]
    return _with_ylidenes(mol, Chem, [(host, n, f'({t})imino' if t else '') for host, n, t in texts])


def _sulfonamide_ylidene(mol, Chem, _n):
    """P-66.1.1.3.1, P-68.4.3: =N-SO2-R is a sulfonamide with a ylidene prefix on nitrogen."""
    rows = _matches(mol, '[#6,#16]=[NX2][SX4](=[OX1])(=[OX1])[#6]')
    if len({m[1] for m in rows}) != 1 or _matches(mol, 'C(=O)[O,N,S]') or _matches(mol, '[SX4](=O)(=O)[OX2H1]'):
        return ''
    host, nitrogen = rows[0][:2]
    atom = mol.GetAtomWithIdx(host)
    if atom.GetAtomicNum() == 6 and sum(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()) > 2:
        return ''  # guanidines have their own route
    if atom.GetAtomicNum() == 6 and any(
            n.GetAtomicNum() == 7 and n.GetIdx() != nitrogen for n in atom.GetNeighbors()):
        return ''  # P-41: an imidamide is senior to the sulfonamide.
    if atom.GetAtomicNum() == 16:
        texts = []
        for n in atom.GetNeighbors():
            if n.GetIdx() == nitrogen:
                continue
            double = order(mol, host, n.GetIdx()) == 2
            if double and (n.GetAtomicNum() != 8 or n.GetDegree() != 1) or not double and n.GetAtomicNum() != 6:
                return ''
            texts.append('oxo' if double else arm_text(mol, Chem, n.GetIdx(), host))
        if not all(texts) or len(texts) - texts.count('oxo') != 2:
            return ''
        text = f'{_run(texts)}-λ{atom.GetTotalValence()}-sulfanylidene'
    else:
        text = arm_text(mol, Chem, host, nitrogen)
    copy = Chem.RWMol(mol)
    _bond(copy, nitrogen, 6, Chem.BondType.SINGLE)
    name = _name(copy, Chem, _side(mol, host, nitrogen))
    split = split_prefixes(name)
    if not text or not name.endswith('sulfonamide') or split is None or [
            loc for loc, _t in split[0]].count('N') != 1 or ('N', 'methyl') not in split[0]:
        return ''
    rows = [('N', text), *(row for row in split[0] if row[0] != 'N')]
    return format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]


# ---------------------------------------------------------------- suffixes

def _assembly_sulfonic(mol, Chem, _n):
    """P-52.2.8, P-65.3.0: a sulfonic acid on a ring assembly is placed as its carboxylic acid is."""
    rows = _matches(mol, '[#6;R]!@[SX4](=[OX1])(=[OX1])[OX2H1]')
    if len(rows) not in {1, 2} or not _matches(mol, '[R]!@[R]'):
        return ''
    if _matches(mol, '[CX3](=O)[O,S,N,F,Cl,Br,I]') or len({m[1] for m in rows}) != len(_matches(mol, '[S,P,Se]')):
        return ''
    copy, gone = Chem.RWMol(mol), set()
    for m in {m[1]: m for m in rows}.values():
        copy.GetAtomWithIdx(m[1]).SetAtomicNum(6)
        gone.add(m[3])
    name = _name(copy, Chem, gone)
    return name.replace('carboxylic acid', 'sulfonic acid') if name.count('carboxylic acid') == 1 and (
        name.endswith('carboxylic acid')) and 'carboxy' not in name.replace('carboxylic', '') else ''


def _carbaldehydes(mol, Chem, _n):
    """P-66.6.1.1.3: three or more aldehyde groups are placed as carboxylic acids are."""
    rows = _matches(mol, '[#6][CX3H1]=[OX1]')
    if len(rows) < 3 or _matches(mol, '[CX3](=O)[!#6;!#1]') or _matches(mol, '[S,P,B,Si;!$([#16X2])]'):
        return ''
    copy = Chem.RWMol(mol)
    for _host, carbon, _oxygen in rows:
        _turn(copy, carbon, 6)
        _bond(copy, carbon, 8, Chem.BondType.SINGLE)
    name = _name(copy, Chem)
    return name.removesuffix('boxylic acid') + 'baldehyde' if name.endswith(
        ('tricarboxylic acid', 'tetracarboxylic acid')) and name.count('carbox') == 1 else ''


def _halogen_urea(mol, Chem, n):
    """P-66.1.6.1.1/P-61.3.2.1: halogen atoms on the nitrogen atoms of urea."""
    halogen = next((row for row in _MARKERS if n[row[0]]), None)
    if sum(bool(n[z]) for z, _w in _MARKERS) != 1 or n[halogen[0]] > 3 or len(
            _matches(mol, 'NC(=O)N')) != 1:
        return ''
    copy = Chem.RWMol(mol)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == halogen[0]:
            _turn(copy, atom.GetIdx(), 6)
    return _name(copy, Chem).replace('methyl', halogen[1])


def _acyclic_thioimide(mol, Chem, n):
    """P-66.1.4.1/P-66.2: an N-thioacyl thioamide is named as the matching N-acylamide is."""
    rows = _matches(mol, '[NX3;!R]([CX3](=[SX1])[#6,#1])[CX3](=[SX1])[#6,#1]')
    if len(rows) != 1 or n[16] != 2 or n[8]:
        return ''
    copy = Chem.RWMol(mol)
    for i in (rows[0][2], rows[0][5]):
        copy.GetAtomWithIdx(i).SetAtomicNum(8)
    name = _name(copy, Chem)
    from .constants import ROOTS
    stems = 'acet|' + '|'.join(root + 'an' for root in sorted(ROOTS.values(), key=len, reverse=True))
    match = re.fullmatch(rf'(.*?)({stems})amide', name)
    if not match:
        return ''
    head, stem = match[1], 'ethan' if match[2] == 'acet' else match[2]
    head, count = re.subn(rf'\(?({stems})o?yl\)?', lambda m: '(' + (
        'ethan' if m[1] == 'acet' else m[1]) + 'ethioyl)', head)
    split = split_prefixes(head + 'x')
    if count != 1 or split is None:
        return ''
    rows = [(loc, text) for loc, text in split[0]]
    return format_prefixes(rows, hierarchical_enclosures=True) + stem + 'ethioamide'


def _n_hetero_thioamide(mol, Chem, _n):
    """P-66.1.4.1: a thioamide with a heteroatom group on nitrogen is named as its amide is."""
    rows = _matches(mol, '[#6,#1][CX3;!R](=[SX1])[NX3;!R;+0][!#6;!#1]')
    if len(rows) != 1 or _matches(mol, '[CX3](=[OX1,NX2])[N,OX2H1,OX1-]') or _matches(
            mol, '[S,P,B;!$([SX2])](=O)[OX2H1,OX1-]') or len(_matches(mol, '[CX3](=[SX1])[N,O,S]')) != 1:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(rows[0][2]).SetAtomicNum(8)
    name = _name(copy, Chem)
    for old, new in (('carboxamide', 'carbothioamide'), ('benzamide', 'benzenecarbothioamide'),
                     ('acetamide', 'ethanethioamide'), ('formamide', 'methanethioamide')):
        if name.endswith(old):
            return name[:-len(old)] + new
    return name[:-5] + 'ethioamide' if re.search('(?:an|en|yn)amide$', name) else ''


def _fused_hydrazides(mol, Chem, n):
    """P-66.3.1.2: carbohydrazide suffixes on ring systems, numbered as carboxamides are.

    Each group is replaced by an amide whose N-substituent is a different
    cycloalkyl group, which shows the locant that the group receives."""
    from itertools import permutations

    from .modified_acid_names import _arm_locants, _competes, read_site
    if not _matches(mol, '[#6](=[O,N])[NX3][#7]'):
        return ''
    sites = [x for x in (read_site(mol, a) for a in mol.GetAtoms()) if x is not None]
    kinds = {(x.double, x.single) for x in sites}
    if not 1 <= len(sites) <= 3 or kinds not in ({('O', 'NN')}, {('NN', 'NN')}) or any(
            x.parent is None or not mol.GetAtomWithIdx(x.parent).IsInRing() for x in sites):
        return ''
    rings = mol.GetRingInfo()
    gem = len({x.parent for x in sites}) < len(sites)
    substituted = any(x.arms for x in sites)
    if gem and len(sites) != 2 or not (
            gem and substituted or ('NN', 'NN') in kinds and len(sites) > 1 and substituted
            or any(rings.NumAtomRings(i) > 1 for x in sites for ring in rings.AtomRings() if x.parent in ring
                   for i in ring)) or _competes(mol, sites, set().union(*(x.atoms for x in sites)), 3):
        return ''
    if any(_side(mol, root, blocked) & {y.center for y in sites} for x in sites for _s, root, blocked in x.arms):
        return ''
    present = {len(ring) for ring in rings.AtomRings()}
    marks = {size: word for size, word in ((4, 'cyclobutyl'), (5, 'cyclopentyl'), (7, 'cycloheptyl'),
                                           (8, 'cyclooctyl'), (3, 'cyclopropyl')) if size not in present}
    if len(marks) < len(sites):
        return ''
    found = []
    sizes_in_order = list(marks)[:len(sites)]
    for sizes in permutations(sizes_in_order):
        copy, gone = Chem.RWMol(mol), set()
        for x, size in zip(sites, sizes):
            gone |= x.atoms - {x.center}
            for _slot, root, blocked in x.arms:
                gone |= _side(mol, root, blocked)
            _bond(copy, x.center, 8, Chem.BondType.DOUBLE)
            here = _bond(copy, x.center, 7, Chem.BondType.SINGLE)
            first = here = _bond(copy, here, 6, Chem.BondType.SINGLE)
            for _k in range(size - 1):
                here = _bond(copy, here, 6, Chem.BondType.SINGLE)
            copy.AddBond(first, here, Chem.BondType.SINGLE)
        name = _name(copy, Chem, gone)
        split = split_prefixes(name)
        if split is None or not split[1].endswith('carboxamide'):
            return ''
        rows, ok = [row for row in split[0] if row[1] not in marks.values()], True
        for x, size in zip(sites, sizes):
            where = [loc for loc, text in split[0] if text == marks[size]]
            if len(where) != 1 or not re.fullmatch(r"N[′']?(\^\d+)?" if gem else r'N(\^\d+)?', where[0]):
                return ''
            # Two groups on one atom: the nitrogen atoms of the second follow those of the first.
            place = "'" * ((3 if x.double == 'NN' else 2) * (gem and size != sizes_in_order[0])) + (
                where[0].removeprefix('N').lstrip("′'"))
            for slot, root, blocked in x.arms:
                text = arm_text(mol, Chem, root, blocked)
                if not text:
                    return ''
                rows.append((_arm_locants(x)[slot] + place, text))
        key = sorted((int(loc.partition('^')[2] or 0), loc.count('′') + loc.count("'"), text) for loc, text in rows if loc[0] == 'N')
        suffix = 'carbohydrazide' if ('O', 'NN') in kinds else 'carbohydrazonohydrazide'
        name = format_prefixes(rows, hierarchical_enclosures=True)
        parent = split[1].removesuffix('carboxamide') + suffix
        found.append((key, name + ('-' if name and parent[:1].isdigit() else '') + parent))
    return min(found)[1]


def _hydrazide_beside_analogue(mol, Chem, n):
    """P-41, P-66.3.3: a hydrazide beside thio-, imido- or hydrazonohydrazides.

    The hydrazide is replaced by an N-cyclobutyl amide, which ranks above the
    same groups and is numbered in the same way."""
    rows = _matches(mol, '[OX1]=[CX3;!R]([#6])[NX3H1][NX3H2]')
    if (len(rows) != 1 or not _matches(mol, '[#7][NX3][CX3;!R](=[SX1,N])[#6]') or _matches(mol, 'C1CCC1')
            or len(_matches(mol, '[CX3](=[OX1])[NX3,OX2,OX1-]')) != 1):
        return ''
    _oxygen, _carbon, _host, first, second = rows[0]
    copy = Chem.RWMol(mol)
    ring = [_bond(copy, first, 6, Chem.BondType.SINGLE)]
    for _k in range(3):
        ring.append(_bond(copy, ring[-1], 6, Chem.BondType.SINGLE))
    copy.AddBond(ring[0], ring[-1], Chem.BondType.SINGLE)
    split = split_prefixes(_name(copy, Chem, {second}))
    if split is None or split[0].count(('N', 'cyclobutyl')) != 1:
        return ''
    kept = [row for row in split[0] if row[1] != 'cyclobutyl']
    parent = split[1]
    for amide, hydrazide in (('benzamide', 'benzohydrazide'), ('acetamide', 'acetohydrazide'),
                             ('formamide', 'formohydrazide'), ('carboxamide', 'carbohydrazide'),
                             ('anamide', 'anehydrazide'), ('enamide', 'enehydrazide')):
        if parent.endswith(amide):
            return format_prefixes(kept, hierarchical_enclosures=True) + (
                '-' if kept and parent[:1].isdigit() else '') + parent.removesuffix(amide) + hydrazide
    return ''


def _thioacyl_hydrazide(mol, Chem, n):
    """P-66.3.3: a hydrazide is senior to the thiohydrazide beside it, as to an imidohydrazide."""
    rows = _matches(mol, '[NX3H2][NX3H1][CX3](=[SX1])')
    if len(rows) != 1 or n[16] != 1 or not _matches(mol, '[#6]C(=[OX1])[NX3H1][NX3H2]'):
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(rows[0][3]).SetAtomicNum(7)
    name = _name(copy, Chem)
    split = split_prefixes(name)
    if split is None or not name.endswith('hydrazide') or [t for _l, t in split[0]].count('imino') != 1:
        return ''
    rows = [(loc, 'sulfanylidene' if t == 'imino' else t) for loc, t in split[0]]
    return format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]


def _equal_arm_amine(mol, Chem, n):
    """P-62.2.1.1/P-51.3.1: a diarylamine has the amine suffix, so it is not multiplicative."""
    rows = _matches(mol, '[NX3H1;!R]([#6;!$(C=*)])[#6;!$(C=*)]')
    if len(rows) != 1 or n[7] != 1 or set(n) - {1, 6, 7, 8, 9, 17, 35, 53} or n[8] and (
            _matches(mol, '[OX1,OX2H1,o]') or _matches(mol, 'OO')):
        return ''
    nitrogen, first, second = rows[0]
    if mol.GetAtomWithIdx(first).GetTotalNumHs() == 3:
        return ''
    from rdkit.Chem import CanonicalRankAtoms
    ranks = CanonicalRankAtoms(mol, breakTies=False)
    if ranks[first] != ranks[second]:
        return ''
    if not any(a.IsInRing() for a in mol.GetAtoms()):
        return ''
    text = arm_text(mol, Chem, first, nitrogen)
    copy = Chem.RWMol(mol)
    _bond(copy, nitrogen, 6, Chem.BondType.SINGLE)
    name = _name(copy, Chem, _side(mol, first, nitrogen))
    split = split_prefixes(name)
    if not text or split is None or split[0].count(('N', 'methyl')) != 1 or not re.search(r'(?:amine|aniline)$', name):
        return ''
    rows = [('N', text) if row == ('N', 'methyl') else row for row in split[0]]
    return format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]


def _nitro_guanidine(mol, Chem, n):
    """P-61.5.3/P-66.4.1.2.1: nitro and nitroso groups are N-prefixes of guanidine."""
    core = _matches(mol, '[NX3;!R][CX3;!R](=[NX2])[NX3;!R]')
    groups = _matches(mol, '[NX3][$([NX3+](=O)[O-]),$([NX2]=[OX1])]')
    if len({m[1] for m in core}) != 1 or not groups or len(groups) > 2 or n[7] != 3 + len(groups):
        return ''
    if any(m[0] not in core[0] for m in groups) or n[8] != sum(
            mol.GetAtomWithIdx(m[1]).GetDegree() - 1 for m in groups):
        return ''
    copy, back, gone = Chem.RWMol(mol), {}, set()
    for (host, root), size in zip(groups, (4, 5)):
        gone |= _side(mol, root, host)
        first = here = _bond(copy, host, 6, Chem.BondType.SINGLE)
        for _k in range(size - 1):
            here = _bond(copy, here, 6, Chem.BondType.SINGLE)
        copy.AddBond(first, here, Chem.BondType.SINGLE)
        back[{4: 'cyclobutyl', 5: 'cyclopentyl'}[size]] = 'nitro' if mol.GetAtomWithIdx(
            root).GetDegree() == 3 else 'nitroso'
    name = _name(copy, Chem, gone)
    split = split_prefixes(name)
    if split is None or not name.endswith('guanidine') or any(
            [t for _l, t in split[0]].count(word) != 1 for word in back):
        return ''
    rows = [(loc.replace("'", '′'), back.get(t, t)) for loc, t in split[0]]
    if [loc for loc, _t in rows].count('N') < [loc for loc, _t in rows].count('N′') and {
            loc for loc, _t in rows} == {'N', 'N′'}:
        rows = [({'N': 'N′', 'N′': 'N'}[loc], t) for loc, t in rows]        # lowest locants, P-14.4
    return format_prefixes(rows, hierarchical_enclosures=True) + split[1]


def _selenium_acyl(mol, Chem, n):
    """P-63.6/P-65.3.2.2: selenonyl and seleninyl prefixes are built as sulfonyl and sulfinyl are."""
    rows = _matches(mol, '[#6][Se,Te;X3,X4;!R](=[OX1])[#6]')
    if len({m[1] for m in rows}) != 1:
        return ''
    atom = mol.GetAtomWithIdx(rows[0][1])
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(16)
    name = _name(copy, Chem)
    old = {3: 'sulfinyl', 4: 'sulfonyl'}[atom.GetDegree()]
    new = ('selen' if atom.GetAtomicNum() == 34 else 'tellur') + old[4:]
    return name.replace(old, new) if name.count(old) == 1 and re.search('(?:ane|ene)' + old, name) else ''


def _sulfinyl_on_ring_nitrogen(mol, Chem, _n):
    """P-65.3.2.2.2: beside a carboxylic acid a sulfinyl group on nitrogen is a prefix."""
    if not _matches(mol, '[#6][SX3](=O)[NX3;R]') or not _matches(mol, '[#6]C(=O)[OX2]'):
        return ''
    from .hetero_prefix_names import hetero_prefix_decision
    decision = hetero_prefix_decision(mol, Chem)
    return decision.name if decision else ''


# ---------------------------------------------------------------- acyl halides

def _carbonic_halide(mol, Chem, n):
    """P-65.5.2.1/P-65.2.1.5: halides of oxamic, cyanoformic and carbonic acids."""
    if mol.GetNumHeavyAtoms() == 6 and _matches(mol, '[NX3H2]C(=O)C(=O)[F,Cl,Br,I]'):
        return 'oxamoyl ' + _HALIDE[next(z for z in _HALIDE if n[z])]
    if mol.GetNumHeavyAtoms() == 5 and _matches(mol, 'N#CC(=[O,S,Se])[F,Cl,Br,I]'):
        word = 'carbonocyanidoyl ' if n[8] else 'carbonocyanidothioyl ' if n[16] else 'carbonocyanidoselenoyl '
        return word + _HALIDE[next(z for z in _HALIDE if n[z])]
    if mol.GetNumHeavyAtoms() == 4 and _matches(mol, '[O,S;H1]C(=[O,S])[F,Cl,Br,I]') and n[16]:
        word = 'carbono' + _HALIDE[next(z for z in _HALIDE if n[z])][:-1]
        if n[16] == 2:
            return word + 'odithioic acid'
        return word + 'othioic ' + ('O' if _matches(mol, '[OX2H1]') else 'S') + '-acid'
    return ''


# ---------------------------------------------------------------- ketones

def _ring_ketone_with_acyl(mol, Chem, n):
    """P-44.1.2.2: with as many ketone groups in the ring as on a chain, the ring is senior."""
    acyl = _matches(mol, '[R][CX3;!R](=[OX1])[CX4,cX3]')
    if len(acyl) != 1 or _matches(mol, '[CX3;!R]=[!#6]') != _matches(mol, '[CX3;!R](=O)') and len(
            _matches(mol, '[CX3;!R]=[!#6]')) != 1:
        return ''
    ones = _matches(mol, '[#6;R](=[OX1])([#6,#15,#14,#5,#33])[#6,#15,#14,#5,#33]')
    if not ones or n[8] != len({m[0] for m in ones}) + 1 or n[7] + n[16]:
        return ''
    root = acyl[0][0]
    if not set(Chem.GetShortestPath(mol, root, ones[0][0])) <= {
            i for ring in mol.GetRingInfo().AtomRings() if root in ring for i in ring}:
        return ''
    from .modified_acid_prefixes import _named  # noqa: F401  (engine is loaded lazily)
    text = arm_text(mol, Chem, acyl[0][1], root)
    if not text.endswith('oyl') and text != 'acetyl' or ' ' in text:
        return ''
    name = _with_prefixes(mol, Chem, [(root, acyl[0][1], text)])
    return name if re.search(r'-(?:di|tri)?one$', name) else ''


def _acyl_beside_thiones(mol, Chem, n):
    """P-64.3: a selone group beside two thiones is a selenoyl prefix."""
    if n[16] < 2 or n[34] != 1 or n[8]:
        return ''
    rows = mol.GetSubstructMatches(_query('[CX4][CX3;!R](=[Se;X1])[CX4]'), uniquify=False)
    thiones = _matches(mol, '[#6][CX3;!R](=[SX1])[#6]')
    if not rows or len({m[1] for m in thiones}) != n[16]:
        return ''
    for host, root, _se, _next in rows:
        side = _side(mol, root, host)
        if side & {m[1] for m in thiones} or any(mol.GetAtomWithIdx(i).GetAtomicNum() not in {6, 34} for i in side):
            continue
        copy = Chem.RWMol(mol)
        copy.GetAtomWithIdx(rows[0][2]).SetAtomicNum(8)
        plain = Chem.Mol(copy)
        text = arm_text(plain, Chem, root, host)
        match = re.fullmatch(r'(\w*an)oyl', 'ethanoyl' if text == 'acetyl' else text)
        if match:
            name = _with_prefixes(mol, Chem, [(host, root, match[1] + 'eselenoyl')])
            return name if name.endswith('thione') else ''
    return ''


def _thione_beside_nitrile(mol, Chem, n):
    """P-41, P-65.6.3.5: a ring thione group beside a nitrile is a prefix, as an oxo group is."""
    rows = _matches(mol, '[#6;R]=[SX1]')
    if len(rows) != 1 or n[8] and _matches(mol, '[OX1]') or not _matches(mol, '[#6]C#[NX1]'):
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(rows[0][1]).SetAtomicNum(8)
    name = _name(copy, Chem)
    if not name.endswith('carbonitrile') or len(re.findall(r'(?<=-)oxo(?!l|la|ca|na)', name)) != 1:
        return ''
    split = split_prefixes(name)
    if split is None or [t for _l, t in split[0]].count('oxo') != 1:
        return ''
    rows = [(loc, 'sulfanylidene' if t == 'oxo' else t) for loc, t in split[0]]
    return format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]


# ---------------------------------------------------------------- links

def _linked(mol, Chem, atoms, ends, text):
    """Multiplicative name in which the link ``atoms`` replaces an oxygen atom.

    ``ends`` are the bonds [(outer atom, link atom)] at the two sides."""
    copy = Chem.RWMol(mol)
    link = copy.AddAtom(Chem.Atom(8))
    for outer, _inner in ends:
        copy.AddBond(outer, link, Chem.BondType.SINGLE)
    name = _name(copy, Chem, atoms)
    if name.count('oxydi') + name.count('oxybis') != 1:
        return ''
    head, _oxy, tail = name.partition('oxy')
    if not re.fullmatch(r"\d+[a-z]?,\d+[a-z]?[′']-", head):
        return ''
    return head + text + tail


def _diamido_link(mol, Chem, n):
    """P-66.1.1.4.3, P-65.2.1.7: butanediamido and butanebis(thioyl) links of equal acids."""
    if not n[8] >= 4 or not _matches(mol, '[#6]C(=O)[OX2H1]'):
        return ''
    for pattern, double in (('[c][NX3H1;!R][CX3](=[OX1])[CX4,CX3]', 'O'), ('[c][CX3;!R](=[SX1])[CX4]', 'S')):
        rows = _matches(mol, pattern)
        if len(rows) != 2:
            continue
        first, second = rows
        inner = 2 if double == 'O' else 1
        path = Chem.GetShortestPath(mol, first[inner], second[inner])
        if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 or mol.GetAtomWithIdx(i).IsInRing() for i in path) or any(
                mol.GetAtomWithIdx(i).GetTotalNumHs() != 2 for i in path[1:-1]) or len(path) < 3:
            continue
        from .constants import ROOTS
        stem = ROOTS[len(path)] + 'ane'
        atoms = {*path, *first[1:inner + 2], *second[1:inner + 2]} - {first[0], second[0]}
        text = f'{stem}diamido' if double == 'O' else f'[{stem}bis(thioyl)]'
        return _linked(mol, Chem, atoms, [(first[0], 0), (second[0], 0)], text)
    return ''


def _carbonyl_link(mol, Chem, n):
    """P-65.2.1.4/P-51.3: carbonyl or carbonothioyl between two equal lactams at nitrogen."""
    rows = _matches(mol, '[#7X3;R]!@[CX3](=[OX1,SX1])!@[#7X3;R]')
    if len(rows) != 1 or not _matches(mol, '[#7X3;R][#6;R](=O)'):
        return ''
    first, carbon, end, second = rows[0]
    text = 'carbonyl' if mol.GetAtomWithIdx(end).GetAtomicNum() == 8 else 'carbonothioyl'
    names = set()
    for here in (first, second):
        half = Chem.RWMol(mol)
        free = _free_markers(mol)[0]
        _bond(half, here, free[0], Chem.BondType.SINGLE)
        names.add(_name(half, Chem, set(range(mol.GetNumAtoms())) - _side(mol, here, carbon)))
    match = re.fullmatch(rf'(\d+)-{free[1]}(\w[^ ]*one)', names.pop()) if len(names) == 1 else None
    return f"{match[1]},{match[1]}′-{text}di({match[2]})" if match else ''


def _hydroxy_sulfinamide(mol, Chem, _n):
    """P-66.1.1.3.2: N-hydroxy sulfinamides keep the amide suffix."""
    if len(_matches(mol, '[#6][SX3](=O)[NX3][OX2H1]')) != 1:
        return ''
    from .sulfonic_derivative_names import sulfonic_derivative_decision
    decision = sulfonic_derivative_decision(mol, Chem)
    return decision.name if decision else ''


_ROUTES = (
    (lambda n: n[6] <= 6 and 1 <= sum(n.values()) - n[1] - n[6] <= 2, cumulated_chalcogen_name, 'P-64.6.2/P-66.6.3'),
    (lambda n: n[16] == 1 and n[7] == 2 and not n[6], _hydrazine_acid, 'P-68.3.1.2'),
    (lambda n: n[16] == 1 and n[7] and n[8] >= 2, _hydroxy_sulfinamide, 'P-66.1.1.3.2'),
    (lambda n: n[17] + n[35] + n[53] and n[8], _halogen_oxo, 'P-67.1.4'),
    (lambda n: n[7] >= 4 and n[8], _cyanodiazenyl, 'P-41/P-68.3.1.3.2'),
    (lambda n: n[7] and n[8] + n[16] + n[7] > 2, _pseudohalide_beside_sulfonic, 'P-41/P-61.8'),
    (lambda n: n[16] and n[7] and n[8] >= 3, _sulfonylimino, 'P-66.1.1.4.3'),
    (lambda n: n[16] and n[7] and n[8] >= 2, _sulfonamide_ylidene, 'P-66.1.1.3.1/P-68.4.3'),
    (lambda n: n[16] >= 4 or n[16] == 3 and n[8], _trithiosulfo, 'P-65.3.2.3'),
    (lambda n: n[16] and n[8] >= 3 and n[6] >= 10, _assembly_sulfonic, 'P-52.2.8/P-65.3.0'),
    (lambda n: n[8] >= 3 and n[6] >= 5, _carbaldehydes, 'P-66.6.1.1.3'),
    (lambda n: n[6] == 1 and n[7] == 2 and n[8] == 1 and n[9] + n[17] + n[35] + n[53], _halogen_urea, 'P-66.1.6.1.1'),
    (lambda n: n[16] and n[7] and sum(n.values()) - n[1] - n[6] >= 3, _n_hetero_thioamide, 'P-66.1.4.1'),
    (lambda n: n[16] == 2 and n[7] and not n[8], _acyclic_thioimide, 'P-66.1.4/P-66.2'),
    (lambda n: n[6] <= 2 and n[9] + n[17] + n[35] + n[53] == 1, _carbonic_halide, 'P-65.5/P-65.2.1.5'),
    (lambda n: n[8] >= 2, _ring_ketone_with_acyl, 'P-44.1.2.2/P-64.5'),
    (lambda n: n[7] >= 2 and n[8] + n[7] >= 3 and n[6] >= 6, _fused_hydrazides, 'P-66.3.1.2'),
    (lambda n: n[7] >= 4 and n[8] and n[7] + n[16] >= 5, _hydrazide_beside_analogue, 'P-66.3.3'),
    (lambda n: n[7] >= 4 and n[16] == 1, _thioacyl_hydrazide, 'P-66.3.3'),
    (lambda n: n[7] == 1 and n[6] >= 8, _equal_arm_amine, 'P-62.2.1.1/P-51.3.1'),
    (lambda n: 4 <= n[7] <= 5 and n[8], _nitro_guanidine, 'P-61.5.3/P-66.4.1.2.1'),
    (lambda n: n[34] + n[52] == 1 and n[8] and not n[16], _selenium_acyl, 'P-63.6'),
    (lambda n: n[16] == 1 and n[7] and n[8] >= 3, _sulfinyl_on_ring_nitrogen, 'P-65.3.2.2.2'),
    (lambda n: n[16] and n[7], _thione_beside_nitrile, 'P-41/P-65.6.3.5'),
    (lambda n: n[34] == 1 and n[16] >= 2, _acyl_beside_thiones, 'P-64.3'),
    (lambda n: n[8] >= 4 and n[7] + n[16] >= 2 and n[6] >= 14, _diamido_link, 'P-66.1.1.4.3/P-65.2.1.7'),
    (lambda n: n[16] <= 1 and n[7] >= 2 and n[8] >= 2, _carbonyl_link, 'P-65.2.1.4'),
    (lambda n: n[7] + n[8] + n[16] >= 5, terminal_chain_name, 'P-51.4.1/P-65.5.1/P-66.4.1'),
)


def followup_decision(mol, Chem):
    numbers = Counter(a.GetAtomicNum() for a in iter_atoms(mol))
    if not numbers.keys() - {1, 6}:
        return None
    labelled = any(a.GetIsotope() for a in mol.GetAtoms())
    rows = _ROUTES + more.ROUTES + nitrogen_acids.ROUTES
    if labelled:
        rows = LABELLED
    elif any(a.GetFormalCharge() for a in mol.GetAtoms()):
        rows = CHARGED + more.CHARGED + rows
    routes = [row for row in rows if row[0](numbers)]
    if configured(mol) or mol.GetNumHeavyAtoms() > 70:
        name = (terminal_chain_name(mol, Chem, numbers)
                if not labelled and terminal_chain_name in {row[1] for row in routes} else '')
        return _decision(mol, name, 'P-51.4.1/P-65.1.2.1/P-65.6.3.3.1/P-93.5.1') if name else None
    if (not routes or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups()
            or any(a.GetNumRadicalElectrons() and not (a.GetAtomicNum() == 7 and a.GetFormalCharge() > 0)
                   or int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds()) or len(Chem.GetMolFrags(mol)) != 1):
        return None
    for _gate, route, rule in routes:
        name = route(mol, Chem, numbers)
        if name:
            return _decision(mol, name, rule)
    return None


def _decision(mol, name, rule):
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset(), heavy, rule,
                          component_roles=(('source-functional-graph', heavy, ()),))


# ---------------------------------------------------------------- repairs

_REPLACEMENT = re.compile(r'phane|\d-?(?:di|tri|tetra|penta|hexa|hepta)?(?:oxa|aza|thia|selena)(?![a-z]*(?:yl|ylidene)[)\]}])')


def repaired_name(mol, Chem, name):
    """The name on the senior carboxylic acid or ester when a general route missed it, or ''.

    A general route may cite the only ester or acid group as a prefix or as a
    substituted formate. The ester takes the name of its acid (P-65.6.3.3.1),
    and an imino group is placed as a sulfanylidene group is (P-62.3.1.2)."""
    if name.endswith(('ate', ' acid')) and not re.search(r'(?:yl|[)\]}])-?(?:formate|formic acid)$', name) or (
            _REPLACEMENT.search(name)) or name.endswith(('anhydride', 'nate)', 'oxide')):
        return ''
    if (mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() or int(a.GetChiralTag()) or a.GetFormalCharge()
            and not any(n.GetFormalCharge() for n in a.GetNeighbors()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return ''
    esters = {m[1]: m for m in _matches(mol, '[#6][CX3;!R](=[OX1])[OX2][#6]')}
    acids = {m[1] for m in _matches(mol, '[#6][CX3;!R](=[OX1])[OX2H1,OX1-]')}
    if len(esters) + len(acids) != 1 or _matches(mol, '[S,P,B,Si,As,Se](=O)[O,S;H1]') or _matches(
            mol, '[CX3](=[O,S])[O,S][CX3]=[O,S]') or _matches(mol, '[CX3](=O)[F,Cl,Br,I]') or _matches(
                mol, '[#6][CX3](=[O,S,N])[O,S][O,S]'):
        return ''
    if len(_matches(mol, '[P,S,As,B,Si]~[OX2][#6]')) and acids == set():
        return ''
    copy, gone, lead = Chem.RWMol(mol), set(), ''
    if esters:
        _host, carbon, _oxo, link, root = next(iter(esters.values()))
        if mol.GetBondBetweenAtoms(carbon, link).IsInRing():
            return ''
        lead, gone = arm_text(mol, Chem, root, link), _side(mol, root, link)
        if not lead or ' ' in lead or carbon in gone:
            return ''
        copy.GetAtomWithIdx(link).SetNoImplicit(False)
    if not esters or gone:
        imines = [m for m in _matches(mol, '[#6;!$([CX3][!#6])]=[NX2;!R][#6]') if m[0] not in gone and mol.GetAtomWithIdx(
            m[0]).GetTotalNumHs() + sum(n.GetAtomicNum() == 6 for n in mol.GetAtomWithIdx(m[0]).GetNeighbors()) == 2]
        if imines and not _matches(mol, '[SX1]') and len(imines) == 1:
            host, nitrogen, _far = imines[0]
            text = arm_text(mol, Chem, nitrogen, host)
            branch = _side(mol, nitrogen, host)
            if text.endswith('imino') and not branch & {*acids, *esters}:
                _bond(copy, host, 16, Chem.BondType.DOUBLE)
                gone = gone | branch
                acid = exchange(_name(copy, Chem, gone), {'sulfanylidene': text})
                return _ester_words(acid, lead)
        if not esters:
            return ''
    return _ester_words(_name(copy, Chem, gone), lead)


def _ester_words(acid, organyl):
    if not acid.endswith('ic acid') or re.search(r'(?:yl|[)\]}])-?formic acid$', acid) or ' ' in acid[:-5]:
        return ''
    return f"{organyl} {acid.removesuffix('ic acid')}ate" if organyl else acid
