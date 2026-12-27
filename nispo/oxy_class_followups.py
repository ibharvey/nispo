"""Further functional classes named from a related compound (P-61 to P-68).

Aminooxy groups, nitrolic acids, thioketones beside a ketone, sultine
thiones, thiocarbonic and thioperoxoic groups and chained azo groups. The
method is that of ``class_followups``.
"""
from __future__ import annotations

import re

from .modified_acid_names import arm_text, order


def _tools():
    from . import class_followups as c
    return c


def _neutral(mol):
    return not any(a.GetFormalCharge() and not any(n.GetFormalCharge() for n in a.GetNeighbors())
                   for a in mol.GetAtoms())


def thione_beside_ketone(mol, Chem, _n):
    """P-41, P-64.3: beside a ketone C=S is a sulfanylidene prefix; a fluorine atom keeps its place."""
    c = _tools()
    sites = c._matches(mol, '[SX1]=[CX3;!R;$(C[#6]);!$(C~[!#6;!S])]')
    if len(sites) != 1 or not c._matches(mol, '[#6][CX3](=[OX1])[#6]') or c._matches(
            mol, '[CX3](=O)[O,N,S]') or c._matches(mol, '[OX2H1,SX2H1,NX3;H1,H2]') or c._matches(
                mol, 'C=C=[O,S]') or c._matches(mol, '[SX1]~C~[CX3]=[O,S]'):
        return ''
    sulfur, _carbon = sites[0]
    free = c._free_markers(mol)
    if not free:
        return ''
    copy = Chem.RWMol(mol)
    c._turn(copy, sulfur, free[0][0])
    copy.GetBondBetweenAtoms(*sites[0]).SetBondType(Chem.BondType.SINGLE)
    name = c._name(copy, Chem)
    return c.exchange(name, {free[0][1]: 'sulfanylidene'}) if name.endswith('one') else ''


def nitrolic_acid(mol, Chem, _n):
    """P-68.3.1.1.2: R-C(NO2)=N-OH is an N-hydroxy imine with a nitro group on its first carbon atom."""
    c = _tools()
    sites = c._matches(mol, '[#6;!R][CX3;!R]([N+](=O)[O-])=[NX2][OX2H1]')
    if len(sites) != 1 or c._matches(mol, 'C=O') or c._matches(mol, '[OX2H1,SX2H1]') != ((sites[0][6],),) and len(
            c._matches(mol, '[OX2H1,SX2H1]')) != 1:
        return ''
    copy = Chem.RWMol(mol)
    name = c._name(copy, Chem, sites[0][2:5])
    from .formatting import format_prefixes
    split = c.split_prefixes(name)
    if split is None:
        return ''
    body = split[1]
    if ('N', 'hydroxy') not in split[0] or not re.fullmatch(r'[a-z]+(?:-1-)?imine', body):
        return ''
    rows = [*split[0], ('1', 'nitro')]
    body = body if body.endswith('-1-imine') else body.removesuffix('imine') + '-1-imine'
    return format_prefixes(rows, hierarchical_enclosures=True) + body


def aminooxy(mol, Chem, _n):
    """P-68.3.1.1.1: -O-NH2 is the prefix aminooxy; acyl-O-NH2 is a pseudoketone.

    A methoxy group keeps its place beside a nitrogen parent hydride or amine,
    an O-(methylamino) group its place on an acyl group."""
    c = _tools()
    sites = c._matches(mol, '[!#1][OX2][NX3H2]')
    if len(sites) != 1:
        return ''
    host, oxygen, nitrogen = sites[0]
    atom = mol.GetAtomWithIdx(host)
    if atom.GetAtomicNum() == 6 and c._matches(mol, '[#6][CX3](=[OX1])[OX2][NX3H2]'):
        if len(c._matches(mol, '[CX3]=[O,S,N]')) != 1 or c._matches(mol, '[O,S,N;H1,H2;!$(NO)]') or not _neutral(mol):
            return ''
        # A halogen in the place of the aminooxy group would be an acyl halide;
        # a methyl ketone is no pseudoketone. Name both arms on the carbonyl group.
        ring = next(n for n in atom.GetNeighbors() if n.GetAtomicNum() == 6)
        if not ring.IsInRing():
            return ''
        text = arm_text(mol, Chem, ring.GetIdx(), host)
        from .amine_oxide_names import _run
        return _run([text, 'aminooxy']) + 'methanone' if text else ''
    if c._matches(mol, '[OX2][CH3]') or c._matches(mol, '[CX3]=[O,S,N]') or not c._matches(
            mol, '[NX3;H1,H2;!$(NO)][NX3]') and atom.GetAtomicNum() != 7:
        return ''
    copy = Chem.RWMol(mol)
    c._turn(copy, nitrogen, 6)
    name = c._name(copy, Chem)
    return c.exchange(name, {'methoxy': 'aminooxy'}) if name.endswith(('amine', 'hydrazine')) else ''


def chained_azo(mol, Chem, _n):
    """P-68.3.1.3: with two azo groups and no suffix the parent is the diazene whose
    substituents come first in alphanumerical order (P-45.5)."""
    c = _tools()
    azo = c._matches(mol, '[#6;R][NX2;!R]=[NX2;!R][#6;R]')
    if len(azo) != 2 or c._matches(mol, '[CX3;!R]=[O,S,N]') or c._matches(mol, '[O,S,N;H1,H2,-]') or c._matches(
            mol, 'C#N') or c._matches(mol, '[S,P,B,Si]') or not _neutral(mol) or c._matches(mol, '[#6;R]=[OX1]'):
        return ''
    from .amine_oxide_names import _run
    from .formatting import prefix_alphabetization_key as key
    best = None
    for left, a, b, right in azo:
        texts = arm_text(mol, Chem, left, a), arm_text(mol, Chem, right, b)
        if not all(texts):
            return ''
        texts = sorted(texts, key=key)
        name = _run(texts) + 'diazene'
        letters = re.sub('[^a-z]', '', ''.join(texts))
        if best is None or (letters, name) < best:
            best = letters, name
    return best[1]


def sultine_thione(mol, Chem, _n):
    """P-65.6.3.5.2: S=S in a cyclic ester is named as its S=O analogue, with the ending thione."""
    c = _tools()
    sites = c._matches(mol, '[OX2;R][SX3;R](=[SX1])[#6]')
    if len(sites) != 1 or c._matches(mol, '[#6]=[O,S,N;!R]') or c._matches(mol, '[O,S,N;H1,H2]'):
        return ''
    copy = Chem.RWMol(mol)
    c._turn(copy, sites[0][2], 8)
    name = c._name(copy, Chem)
    renamed, count = re.subn(r'(an|en|ol|in|epin)(-\d+(?:\(\d+H\))?)-one$', r'\1e\2-thione', name)
    return renamed if count else ''


def thioanhydride_ring(mol, Chem, _n):
    """P-65.7.7.3: a cyclic thioanhydride of a benzene-1,2-diacid is a 2-benzothiophene dione."""
    c = _tools()
    sites = c._matches(mol, 'c1cccc2c1C(=S)SC2=O') or c._matches(mol, 'c1cccc2c1C(=O)SC2=S')
    if len(sites) != 1 or len(c._matches(mol, '[SX1]')) != 1:
        return ''
    ring_sulfur = next(i for i in sites[0] if mol.GetAtomWithIdx(i).GetAtomicNum() == 16
                       and mol.GetAtomWithIdx(i).GetDegree() == 2)
    copy = Chem.RWMol(mol)
    c._turn(copy, ring_sulfur, 8)
    name = c._name(copy, Chem)
    name = re.sub(r'(?<=ylidene)phthalide$', '-2-benzofuran-1(3H)-one', name)
    return name.replace('2-benzofuran', '2-benzothiophen') if name.count('2-benzofuran-1(3H)-one') == 1 else ''


def thioperoxy_carbonyl(mol, Chem, _n):
    """P-65.2.1.7: beside a senior acid X-CO-S-SH is cited with the prefix disulfanylcarbonyl."""
    c = _tools()
    rows = []
    for host, link, *_rest in c._matches(mol, '[#6][OX2,SX2,NX3H1][CX3](=[OX1])[SX2][SX2H1]'):
        word = {8: 'oxy', 16: 'sulfanyl', 7: 'amino'}[mol.GetAtomWithIdx(link).GetAtomicNum()]
        rows.append((host, link, f'(disulfanylcarbonyl){word}'))
    if len(rows) != 1 or not c._matches(mol, '[#6]C(=O)[OX2H1]'):
        return ''
    name = c._with_prefixes(mol, Chem, rows)
    return name if name.endswith('acid') else ''


def sulfonic_thioperoxoate(mol, Chem, _n):
    """P-65.6.3.3.6: R-SO2-O-S-R' and R-SO2-S-O-R' are esters of sulfono(thioperoxoic) acids."""
    c = _tools()
    sites = c._matches(mol, '[#6][SX4](=[OX1])(=[OX1])[OX2,SX2][OX2,SX2][#6]')
    if len(sites) != 1 or c._matches(mol, '[CX3]=[O,S,N]') or c._matches(mol, '[O,S,N;H1,H2]') or not _neutral(mol):
        return ''
    _host, sulfur, _o, _p, near, far, root = sites[0]
    pair = mol.GetAtomWithIdx(near).GetAtomicNum(), mol.GetAtomWithIdx(far).GetAtomicNum()
    word = {(8, 16): ('OS-', 'thio'), (16, 8): ('SO-', 'thio'), (16, 16): ('', 'dithio'), (8, 8): ('', '')}[pair]
    text = arm_text(mol, Chem, root, far)
    copy = Chem.RWMol(mol)
    c._turn(copy, near, 8)
    name = c._name(copy, Chem, c._side(mol, far, near))
    if not name.endswith('sulfonic acid') or not text or ' ' in text:
        return ''
    stem = name.removesuffix('sulfonic acid')
    ending = f'sulfono({word[1]}peroxoate)' if word[1] else 'sulfonoperoxoate'
    from .formatting import _enclose_prefix, _prefix_needs_parentheses
    text = _enclose_prefix(text, True) if word[0] and _prefix_needs_parentheses(text) else text
    return f'{word[0]}{text} {stem}{ending}'


_LIGHT = {14: 'sila', 32: 'germa', 50: 'stanna'}


def large_metallacycle(mol, Chem, _n):
    """P-22.2.3, P-68.2.2: a ring of more than ten members with one Si, Ge or Sn atom takes suffixes
    as its thia analogue does."""
    c = _tools()
    metals = [a for a in mol.GetAtoms() if a.GetAtomicNum() in _LIGHT]
    if len(metals) != 1 or not metals[0].IsInRing() or metals[0].GetTotalNumHs() != 2 or mol.GetRingInfo().NumRings() != 1:
        return ''
    ring = mol.GetRingInfo().AtomRings()[0]
    if len(ring) < 11 or sum(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in ring) != 1:
        return ''
    if any(mol.GetAtomWithIdx(i).GetAtomicNum() == 16 for i in range(mol.GetNumAtoms())):
        return ''
    copy = Chem.RWMol(mol)
    c._turn(copy, metals[0].GetIdx(), 16)
    name = c._name(copy, Chem)
    if name.count('thia') != 1 or not re.search(
            r'(?:carbonitrile|carboxylic acid|carboxamide|carbaldehyde|ol|one|amine|thiol)$', name):
        return ''
    return name.replace('thia', _LIGHT[metals[0].GetAtomicNum()])


def boranyl_diamine(mol, Chem, _n):
    """P-68.1.1.3.2: an alkanediamine is the parent of its N-(dialkylboranyl) derivatives."""
    c = _tools()
    sites = c._matches(mol, '[NX3;!R;$(N[CX4])][BX3;!R]([#6])[#6]')
    if len({m[1] for m in sites}) != 2 or len({m[0] for m in sites}) != 2 or len(sites) != 2 or c._matches(
            mol, '[!#6;!#7;!#5;!#1]'):
        return ''
    from .amine_oxide_names import _run
    texts = []
    for nitrogen, boron, *arms in sites:
        words = [arm_text(mol, Chem, i, boron) for i in arms]
        texts.append((nitrogen, boron, _run(words) + 'boranyl' if all(words) else ''))
    copy, removed = Chem.RWMol(mol), set()
    if texts[0][2] != texts[1][2] or not texts[0][2]:
        return ''
    for host, root, _text in texts:
        c._bond(copy, host, 6, Chem.BondType.SINGLE)
        removed |= c._side(mol, root, host)
    name = c._name(copy, Chem, removed)
    if name.count('methyl') != 1 or 'dimethyl' not in name or not name.endswith('diamine'):
        return ''
    from .formatting import format_prefixes
    split = c.split_prefixes(name)
    if split is None:
        return ''
    return format_prefixes([(loc, texts[0][2] if t == 'methyl' else t) for loc, t in split[0]],
                           hierarchical_enclosures=True) + split[1]


def two_chain_sulfonic_acids(mol, Chem, _n):
    """P-65.3.2.1, P-44.1.1: sulfonic acids on two chains of one unsymmetrical link; the
    analogous carboxylate chain cannot serve, so each alkane is tried as the parent."""
    c = _tools()
    sites = c._matches(mol, '[CX4;!R][SX4](=[OX1])(=[OX1])[OX2H1]')
    if len(sites) != 2 or mol.GetRingInfo().NumRings() or c._matches(mol, '[CX3]=[O,S,N]') or len(
            c._matches(mol, '[O,S,N;H1,H2]')) != 2:
        return ''
    from .heterochain_parents import _units
    if sites[0][0] != sites[1][0] and _units(mol, Chem.GetShortestPath(mol, sites[0][0], sites[1][0])) > 3:
        return ''                   # P-51.4.1.1: both acid groups are suffixes of one 'a' chain
    from .constants import ROOTS
    best = None
    for one, other in (sites, sites[::-1]):
        # The chain of this acid up to the hetero atom that leads to the other acid.
        path = Chem.GetShortestPath(mol, one[0], other[1])
        cut = next((k for k, i in enumerate(path) if mol.GetAtomWithIdx(i).GetAtomicNum() != 6), None)
        if cut is None or path[cut] == other[1]:
            return ''
        text = arm_text(mol, Chem, path[cut], path[cut - 1])
        name = c._with_prefixes(mol, Chem, [(path[cut - 1], path[cut], text)])
        found = re.search(r'([a-z]+)an(?:e-\d+-|e)sulfonic acid$', name)
        size = max((k for k, root in ROOTS.items() if found[1].endswith(root)), default=0) if found else 0
        if not size:
            return ''
        if best is None or (-size, name) < best:
            best = -size, name
    return best[1]


def peroxy_acid_on_cation(mol, Chem, _n):
    """P-65.1.4.2, P-73.3: beside a cationic ring -CO-O-OH is a carbonoperoxoyl prefix."""
    c = _tools()
    sites = c._matches(mol, '[#6][CX3](=[OX1])[OX2][OX2H1]')
    if len(sites) != 1 or _neutral(mol) or any(a.GetFormalCharge() < 0 and not any(
            n.GetFormalCharge() for n in a.GetNeighbors()) for a in mol.GetAtoms()):
        return ''
    name = c._with_prefixes(mol, Chem, [(sites[0][0], sites[0][1], 'carbonoperoxoyl')])
    return name if name.endswith('ium') else ''


ROUTES = (
    (lambda n: n[16] == 1 and n[8] and not n[7], thione_beside_ketone, 'P-41/P-64.3'),
    (lambda n: n[7] == 2 and n[8] == 3, nitrolic_acid, 'P-68.3.1.1.2/P-61.5.1'),
    (lambda n: n[7] and n[8], aminooxy, 'P-68.3.1.1.1'),
    (lambda n: n[7] >= 4, chained_azo, 'P-68.3.1.3/P-45.5'),
    (lambda n: n[16] == 2 and n[8], sultine_thione, 'P-65.6.3.5.2'),
    (lambda n: n[16] == 2 and n[8], thioanhydride_ring, 'P-65.7.7.3'),
    (lambda n: n[16] >= 2 and n[8] >= 3, thioperoxy_carbonyl, 'P-65.2.1.7'),
    (lambda n: n[16] and n[8] >= 2, sulfonic_thioperoxoate, 'P-65.6.3.3.6'),
    (lambda n: n[14] + n[32] + n[50] == 1 and n[6] > 9, large_metallacycle, 'P-22.2.3/P-68.2.2'),
    (lambda n: n[5] == 2 and n[7] == 2, boranyl_diamine, 'P-68.1.1.3.2'),
    (lambda n: n[16] >= 2 and n[8] >= 6, two_chain_sulfonic_acids, 'P-65.3.2.1'),
)
CHARGED = ((lambda n: n[8] == 3, peroxy_acid_on_cation, 'P-65.1.4.2/P-73.3'),)


def multiplicative_ester(mol, Chem, _n):
    """P-65.6.3.3.2, P-51.3.1: the ester of a multiplicatively named acid keeps the name of that acid;
    unlike organyl groups are cited in alphanumerical order when the acid groups are equivalent."""
    c = _tools()
    rows = c._matches(mol, '[#6][CX3](=[OX1])[OX2;!R][#6;!$(C=[O,S,N])]')
    if len(rows) < 2 or c._matches(mol, '[O,S,N;H1,H2,H3]') or not _neutral(mol) or c._matches(
            mol, '[S,P,B,Si,As]=,-[O]') or len(c._matches(mol, '[CX3]=[O,S,N]')) != len(rows):
        return ''
    texts, removed = [], set()
    for _host, _carbon, _oxo, link, root in rows:
        branch = c._side(mol, root, link)
        text = arm_text(mol, Chem, root, link)
        if not text or ' ' in text or branch & {i for row in rows for i in row[:4]}:
            return ''
        texts.append(text)
        removed |= branch
    copy = Chem.RWMol(mol)
    kept = [copy.GetAtomWithIdx(row[1]) for row in rows]
    for k, atom in enumerate(kept):
        atom.SetIntProp('_site', k)
    acid = c._name(copy, Chem, removed)
    if not re.search(r"[′'].*acid\)?$", acid) or 'carboxy' in acid or ' and ' in acid:
        return ''
    if len(set(texts)) > 1:
        bare = Chem.Mol(copy)
        Chem.SanitizeMol(bare)
        ranks = list(Chem.CanonicalRankAtoms(bare, breakTies=False))
        if len({ranks[a.GetIdx()] for a in bare.GetAtoms() if a.HasProp('_site')}) != 1:
            return ''
    from .formatting import multiply_component, prefix_alphabetization_key as key
    words = [multiply_component(t, texts.count(t)) if texts.count(t) > 1 else t for t in sorted(set(texts), key=key)]
    ester = re.sub(r'ic acid(\)?)$', r'ate\1', acid)
    return ' '.join(words) + ' ' + ester if all(words) and ester != acid else ''


def silane_pseudohalide(mol, Chem, _n):
    """P-61.2.3, P-68.2.2: several isocyanato groups on one silane are prefixes, as chloro groups are."""
    c = _tools()
    rows = c._matches(mol, '[Si,Ge,Sn,Pb;!R][NX2]=C=[OX1,SX1]')
    free = c._free_markers(mol)
    if len(rows) < 2 or len({row[0] for row in rows}) != 1 or not free or len({mol.GetAtomWithIdx(r[3]).GetAtomicNum()
                                                                            for r in rows}) != 1:
        return ''
    if any(a.GetAtomicNum() not in (1, 6) and a.GetIdx() not in {i for r in rows for i in r} for a in mol.GetAtoms()):
        return ''
    copy, removed = Chem.RWMol(mol), set()
    for host, nitrogen, carbon, end in rows:
        c._bond(copy, host, free[0][0], Chem.BondType.SINGLE)
        removed |= {nitrogen, carbon, end}
    name = c._name(copy, Chem, removed)
    if not name.endswith(('silane', 'germane', 'stannane', 'plumbane')) or name.count(free[0][1]) != 1:
        return ''
    word = 'isocyanato' if mol.GetAtomWithIdx(rows[0][3]).GetAtomicNum() == 8 else 'isothiocyanato'
    if name.startswith('(' ) or re.search(r'\d', name):
        return ''
    from .formatting import multiply_component
    lead = multiply_component(free[0][1], len(rows))
    if name.count(lead) != 1:
        return ''
    rest = name.replace(lead, '', 1)
    parent = re.search(r'(?:silane|germane|stannane|plumbane)$', rest)[0]
    others = rest.removesuffix(parent)
    if not others:
        return multiply_component(word, len(rows)) + parent
    from .amine_oxide_names import _run
    host = mol.GetAtomWithIdx(rows[0][0])
    arms = [arm_text(mol, Chem, n.GetIdx(), host.GetIdx()) for n in host.GetNeighbors() if n.GetAtomicNum() == 6]
    return _run(arms + [word] * len(rows)) + parent if all(arms) else ''


def benziodole(mol, Chem, _n):
    """P-68.5.1, P-14.1: 1λ3-benziodoles and 1λ3,2-benziodoxoles, numbered as 2,1-benzoxazole and phosphindole are."""
    c = _tools()
    iodine = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 53]
    if len(iodine) != 1 or c._matches(mol, '[P,As]'):
        return ''
    ion = iodine[0].GetFormalCharge()
    if any(a.GetFormalCharge() and not (a.GetIdx() == iodine[0].GetIdx() and ion == 1) and not any(
            n.GetFormalCharge() for n in a.GetNeighbors()) for a in mol.GetAtoms()):
        return ''
    idx = iodine[0].GetIdx()
    copy = Chem.RWMol(mol)
    twin = copy.GetAtomWithIdx(idx)
    outside = [n for n in iodine[0].GetNeighbors() if not mol.GetBondBetweenAtoms(idx, n.GetIdx()).IsInRing()]
    if iodine[0].GetTotalValence() + ion not in (3, 2 + 2 * ion) or len(outside) + iodine[0].GetTotalNumHs() != 1 - ion:
        return ''
    if any(b.GetBondTypeAsDouble() != 1 for b in iodine[0].GetBonds()):
        return ''
    if c._matches(mol, '[I;R1]1[#8;R1][#6;R1]c2ccccc21'):
        if ion or outside and c._matches(mol, '[I][#6;!R]=[O,S,N]'):
            return ''
        twin.SetAtomicNum(7)
        old, new = '2,1-benzoxazol', '1λ3,2-benziodoxol'
    elif c._matches(mol, '[I;R1]1[#6;R1]=,:[#6;R1]c2ccccc21'):
        if outside and outside[0].GetAtomicNum() != 6:
            return ''
        twin.SetAtomicNum(15)
        twin.SetFormalCharge(0)
        old, new = '1H-phosphindol', '1H-1λ3-benziodol'
    else:
        return ''
    twin.SetNumExplicitHs(iodine[0].GetTotalNumHs() + ion)
    twin.SetNoImplicit(True)
    name = c._name(copy, Chem)
    if name.count(old) != 1 or old == '2,1-benzoxazol' and not re.search(r'2,1-benzoxazol(?:e|-3\(1H\)-one)$', name):
        return ''
    name = name.replace(old, new)
    if ion:
        if not name.endswith('1H-1λ3-benziodole'):
            return ''
        name = name.replace('1H-1λ3', '1λ3').removesuffix('e') + '-1-ylium'
    return name


ROUTES += (
    (lambda n: n[8] >= 4, multiplicative_ester, 'P-65.6.3.3.2/P-51.3.1'),
    (lambda n: n[14] + n[32] + n[50] + n[82] == 1 and n[7] >= 2, silane_pseudohalide, 'P-61.2.3/P-68.2.2'),
    (lambda n: n[53] == 1 and n[6] >= 7, benziodole, 'P-68.5.1/P-14.1'),
)
CHARGED += ((lambda n: n[53] == 1 and n[6] >= 7, benziodole, 'P-73.2/P-14.1'),)


def thioanhydride_prefix(mol, Chem, _n):
    """P-65.7.7.1, P-41: beside a ring carboxylic acid or its anhydride R-CO-S-CO- is an
    (acylsulfanyl)carbonyl prefix, or part of the chain that carries it."""
    c = _tools()
    rows = c._matches(mol, '[#6;!R][CX3](=O)[SX2;!R][CX3](=O)[#6]') + c._matches(
        mol, '[#6;R][CX3](=O)[SX2;!R][CX3](=O)[#6;!R]')
    rings = {i for m in c._matches(mol, '[#6;R][CX3](=[OX1])[OX2;!R;$([H1]),$(OC(=O)[#6])]') for i in m[:1]}
    if not rows or len(c._matches(mol, 'C(=O)SC=O')) != 1 or len(rings) != 1 or not _neutral(mol):
        return ''
    host = next(iter(rings))
    ring_atoms = {i for r in mol.GetRingInfo().AtomRings() for i in r}
    sulfur = rows[0][3]
    path = Chem.GetShortestPath(mol, host, sulfur)
    last = max(k for k, i in enumerate(path) if i in ring_atoms)
    if any(i not in ring_atoms for i in path[:last]) or last + 1 >= len(path) - 1:
        return ''
    root, near = path[last + 1], path[last]
    text, free = arm_text(mol, Chem, root, near), c._free_markers(mol)
    if not text or not free:
        return ''
    copy = Chem.RWMol(mol)
    c._bond(copy, near, free[0][0], Chem.BondType.SINGLE)
    name = c._name(copy, Chem, c._side(mol, root, near))
    back = {free[0][1]: text}
    if name.endswith(' anhydride'):
        words = name.removesuffix(' anhydride').split(' ')
        marked = [w for w in words if free[0][1] in w]
        if len(words) != 2 or len(marked) != 1:
            return ''
        words[words.index(marked[0])] = c.exchange(marked[0], back)
        from .formatting import prefix_alphabetization_key as key
        return ' '.join(sorted(words, key=key)) + ' anhydride' if all(words) else ''
    return c.exchange(name, back) if name.endswith(' acid') else ''


def silane_bisaminium(mol, Chem, _n):
    """P-73.1.2.1: two protonated amino groups on one silicon atom are the suffix bis(aminium)."""
    c = _tools()
    rows = c._matches(mol, '[NX4+;H1,H2,H3][Si][NX4+;H1,H2,H3]')
    if len(rows) != 1 or sum(bool(a.GetFormalCharge()) for a in mol.GetAtoms()) != 2:
        return ''
    copy = Chem.RWMol(mol)
    for i in (rows[0][0], rows[0][2]):
        c._turn(copy, i, 7)
    name = c._name(copy, Chem)
    return name.removesuffix('diamine') + 'bis(aminium)' if name.endswith('silanediamine') else ''


ROUTES += ((lambda n: n[16] == 1 and n[8] >= 4 and n[6] >= 9, thioanhydride_prefix, 'P-65.7.7.1/P-41'),)
CHARGED += ((lambda n: n[14] and n[7] == 2, silane_bisaminium, 'P-73.1.2.1'),)


def cyanide_beside_isocyanate(mol, Chem, _n):
    """P-65.5.1, P-65.5.3.2: beside an acyl isocyanate -CO-CN and -CS-CN are carbonocyanidoyl prefixes."""
    c = _tools()
    rows = c._matches(mol, '[#6][CX3](=[OX1,SX1])C#N')
    if len(rows) != 1 or len(c._matches(mol, '[#6][CX3](=[OX1])[NX2]=C=[OX1,SX1]')) != 1:
        return ''
    host, carbon, end = rows[0][:3]
    word = 'carbonocyanidoyl' if mol.GetAtomWithIdx(end).GetAtomicNum() == 8 else 'carbonocyanidothioyl'
    free = c._free_markers(mol)
    copy = Chem.RWMol(mol)
    if not free:
        return ''
    c._bond(copy, host, free[0][0], Chem.BondType.SINGLE)
    name = c._name(copy, Chem, c._side(mol, carbon, host))
    ending = re.search(r' iso(?:thio)?cyanate$', name)
    if not ending or name.count(free[0][1]) != 1 or name.count(' ') != 1:
        return ''
    name = re.sub(r'^2-(\([^()]*\))acetyl(?= iso)', r'\1acetyl', name)     # P-14.3.4
    return name.replace(free[0][1], word)


def nitrous_hydrazide(mol, Chem, _n):
    """P-67.1.2.5.2: R=N-NH-NO is a hydrazide of nitrous acid with a ylidene prefix on N'."""
    c = _tools()
    rows = c._matches(mol, '[#6;$([CX3]([#6])),$([CH2])]=[NX2][NX3H1][NX2]=[OX1]')
    if len(rows) != 1 or c._matches(mol, '[CX3]=[O,S]') or c._matches(mol, '[O,S;H1]') or not _neutral(mol):
        return ''
    text = arm_text(mol, Chem, rows[0][0], rows[0][1])
    if not text.endswith('ylidene'):
        return ''
    return f"N'-{text}nitrous hydrazide" if text.isalpha() else f"N'-({text})nitrous hydrazide" if not re.search(
        r'[(\[{]', text) else ''


def acyloxycarbonyloxy_formic(mol, Chem, _n):
    """P-65.2.3: HO-CO-O-CO-O-CO-R, with an acyl group at the end, is a substituted formic acid."""
    c = _tools()
    rows = c._matches(mol, '[OX2H1][CX3](=[OX1])[OX2][CX3](=[OX1])[OX2][CX3](=[OX1])[#6]')
    if len(rows) != 1 or len(c._matches(mol, '[OX2H1,SX2H1,NX3;H1,H2]')) != 1:
        return ''
    text = arm_text(mol, Chem, rows[0][3], rows[0][1])
    from .prefix_presentation import normalize_enclosing_marks
    return normalize_enclosing_marks(f'({text})formic acid') if text else ''


ROUTES += (
    (lambda n: n[7] == 2 and n[8] + n[16] >= 3, cyanide_beside_isocyanate, 'P-65.5.1'),
    (lambda n: n[7] == 3 and n[8] == 1, nitrous_hydrazide, 'P-67.1.2.5.2'),
    (lambda n: n[8] >= 6 and not n[7], acyloxycarbonyloxy_formic, 'P-65.2.3'),
)
