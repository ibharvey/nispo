"""Ions, zwitterions and labelled diazenes named from a related neutral compound (P-73 to P-82).

The rules exchange one charged group for a neutral one that the ordinary
engine names, and add the ion ending or prefix to that name. A rule that does
not recognise the related name declines.
"""
from __future__ import annotations

import re

from .formatting import format_prefixes
from .modified_acid_names import arm_text
from .prefix_presentation import normalize_enclosing_marks

_HYDRIDE = {15: 5, 33: 5, 51: 5, 16: 4, 34: 4, 52: 4}


def _tools():
    from . import class_followups as c
    return c


def diazonium_with_prefixes(mol, Chem, _n):
    """P-73.2.2.3: a diazonium cation is the suffix before every acid, amide and ketone.

    A sulfonic acid keeps its place; carboxylic acids alone rank before that."""
    c = _tools()
    ions = c._matches(mol, '[#6][N+]#[NX1]')
    if len(ions) != 1 or any(a.GetFormalCharge() and a.GetIdx() != ions[0][1] and not any(
            n.GetFormalCharge() for n in a.GetNeighbors()) for a in mol.GetAtoms()) or c._matches(
                mol, '[S,Se,Te,P,As,B](=O)[O,S;H1]') or c._matches(mol, '[P,As,B]'):
        return ''
    acids = c._matches(mol, '[#6][CX3](=[OX1])[OX2H1]')
    if any(not mol.GetAtomWithIdx(m[0]).IsInRing() for m in acids) or not mol.GetAtomWithIdx(ions[0][0]).IsInRing():
        return ''
    copy, removed = Chem.RWMol(mol), {ions[0][2]}
    free = c._free_markers(mol)
    if acids and not free:
        return ''
    for host, carbon, *_rest in acids:
        c._bond(copy, host, free[0][0], Chem.BondType.SINGLE)
        removed |= c._side(mol, carbon, host)
    centre = ions[0][1]
    c._turn(copy, centre, 16)
    copy.GetBondBetweenAtoms(centre, ions[0][2]).SetBondType(Chem.BondType.SINGLE)
    for kind in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
        c._bond(copy, centre, 8, kind)
    name = c._name(copy, Chem, removed)
    if not name.endswith('sulfonic acid') or name.count('sulfonic') != 1 or 'disulfonic' in name:
        return ''
    name = name.removesuffix('sulfonic acid') + 'diazonium'
    return c.exchange(name, {free[0][1]: 'carboxy'}) if acids else name


def diazonio_anion(mol, Chem, _n):
    """P-74.1.1: the anion of the zwitterion is the parent; -N2+ is the prefix diazyn-1-ium-1-yl."""
    c = _tools()
    ions = c._matches(mol, '[#6][N+]#[NX1]')
    if len(ions) != 1 or sum(a.GetFormalCharge() for a in mol.GetAtoms()) or sum(
            a.GetFormalCharge() > 0 for a in mol.GetAtoms()) != 1:
        return ''
    name = c._with_prefixes(mol, Chem, [(*ions[0][:2], 'diazyn-1-ium-1-yl')])
    return name if name.endswith('ate') and ' ' not in name else ''


def imine_oxide(mol, Chem, _n):
    """P-62.6: an imine N-oxide keeps the name of its imine."""
    c = _tools()
    sites = c._matches(mol, '[#6]=[N+;!R]([OX1-])[#6]')
    if len(sites) != 1 or sum(bool(a.GetFormalCharge()) for a in mol.GetAtoms()) != 2:
        return ''
    copy = Chem.RWMol(mol)
    c._turn(copy, sites[0][1], 7)
    name = c._name(copy, Chem, {sites[0][2]})
    if not name.endswith('imine') or ' ' in name or name.count('N-') != 1 or 'N,' in name:
        return ''
    return name + ' N-oxide'


def acyl_nitrenium(mol, Chem, _n):
    """P-73.2.2.1: R-CO-N(2+) is an acyl derivative of azanebis(ylium)."""
    c = _tools()
    sites = c._matches(mol, '[#6][CX3](=O)[NX1+2]')
    if len(sites) != 1 or sum(bool(a.GetFormalCharge()) for a in mol.GetAtoms()) != 1:
        return ''
    text = arm_text(mol, Chem, sites[0][1], sites[0][3])
    return format_prefixes([('', text)], omit_locants=True, hierarchical_enclosures=True) + 'azanebis(ylium)' if text else ''


def lambda_ring_ion(mol, Chem, _n):
    """P-72.3, P-73.2.2.1.2: a ring atom PR4+ is a λ5-phosphane that lost hydride (-ylium);
    PH2R4- is one that gained hydride (-uide)."""
    c = _tools()
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 1:
        return ''
    atom = charged[0]
    number, idx = atom.GetAtomicNum(), atom.GetIdx()
    high = _HYDRIDE.get(number)
    ring_bonds = sum(b.IsInRing() for b in atom.GetBonds())
    if high is None or ring_bonds != 4 or atom.GetDegree() != 4 or number not in (15, 33, 51) or any(
            b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds()):
        return ''
    if atom.GetFormalCharge() == 1 and atom.GetTotalNumHs() == 0:
        ending = 'ylium'
    elif atom.GetFormalCharge() == -1 and atom.GetTotalNumHs() == 2:
        ending = 'uide'
    else:
        return ''
    copy = Chem.RWMol(mol)
    twin = copy.GetAtomWithIdx(idx)
    twin.SetFormalCharge(0)
    twin.SetNumExplicitHs(1)
    twin.SetNoImplicit(True)
    name = c._name(copy, Chem)
    places = re.findall(r"(\d+[a-z]?[′']*)(?:λ|lambda)5", name)
    # The parent hydride only: any suffix would rank after the ion.
    if len(places) != 1 or ' ' in name or not re.search(r'(?:ane|ene|ole|ine|in|an|\])$', name) or re.search(
            r'\d-(?:di|tri)?(?:amine|imine)$', name):
        return ''
    name = re.sub(r'e(\]?)$', r'\1', name)
    return f'{name}-{places[0]}-{ending}'


def imide_ions(mol, Chem, _n):
    """P-72.2.2.2.3, P-73.2.2.1: two imide nitrogen atoms of one ring system as -diide or -bis(ylium)."""
    c = _tools()
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 2 or len({a.GetFormalCharge() for a in charged}) != 1 or any(
            a.GetAtomicNum() != 7 or not a.IsInRing() or a.GetTotalNumHs() or a.GetDegree() != 2
            for a in charged):
        return ''
    ending = {-1: 'diide', 1: 'bis(ylium)'}.get(charged[0].GetFormalCharge())
    if ending is None:
        return ''
    copy = Chem.RWMol(mol)
    for a in charged:
        twin = copy.GetAtomWithIdx(a.GetIdx())
        twin.SetFormalCharge(0)
        twin.SetNumExplicitHs(1)
        twin.SetNumRadicalElectrons(0)
    name = c._name(copy, Chem)
    found = re.fullmatch(r"(.*[a-z\]])-([\d,]+)\((\d+)H,(\d+)H\)-(tetr|di)one", name)
    if not found or mol.GetRingInfo().NumRings() != 3:
        return ''
    ring, oxo, one, two, count = found.groups()
    places = oxo.split(',')
    if len(places) != {'tetr': 4, 'di': 2}[count]:
        return ''
    return ring, oxo, one, two, ending


def labelled_diazene(mol, Chem, _n):
    """P-82.2: a diazene with 15N on its azo group; the first-cited group takes N-1 (P-31.1.4.3.4)."""
    c = _tools()
    labels = [a for a in mol.GetAtoms() if a.GetIsotope()]
    if not labels or any(a.GetAtomicNum() != 7 for a in labels):
        return ''
    plain = c._matches(mol, '[#6][NX2;!R]=[NX2;!R][#6]')
    oxide = c._matches(mol, '[#6][NX2;!R]=[N+;!R]([OX1-])[#6]')
    if len(plain) + len(oxide) != 1:
        return ''
    if plain:
        left, a, b, right = plain[0]
    else:
        left, a, b, _oxygen, right = oxide[0]
    if any(x.GetIdx() not in (a, b) for x in labels) or sum(
            bool(x.GetFormalCharge()) for x in mol.GetAtoms()) != 2 * len(oxide):
        return ''
    bare = Chem.Mol(mol)
    for x in bare.GetAtoms():
        x.SetIsotope(0)
    # A senior suffix elsewhere makes another parent.
    if c._matches(bare, '[CX3]=[O,S,N]') or c._matches(bare, '[#6][O,S,N;!$(N=N);H1,H2,-]') or c._matches(
            bare, 'C#N') or c._matches(bare, '[S,P](=O)'):
        return ''
    texts = {a: arm_text(bare, Chem, left, a), b: arm_text(bare, Chem, right, b)}
    if not all(texts.values()):
        return ''
    from .formatting import prefix_alphabetization_key as key
    if texts[a] == texts[b]:
        # Alike groups: the oxide has the lowest locant, then the label.
        first = b if oxide else min((a, b), key=lambda i: not mol.GetAtomWithIdx(i).GetIsotope())
    else:
        first = min((a, b), key=lambda i: key(texts[i]))
    place = {first: '1', (b if first == a else a): '2'}
    rows = [(place[i], texts[i]) for i in (a, b)]
    marks = {}
    for x in labels:
        marks.setdefault(x.GetIsotope(), []).append(place[x.GetIdx()])
    label = ','.join(f'{",".join(sorted(p))}-{mass}N{len(p) if len(p) > 1 else ""}' for mass, p in sorted(marks.items()))
    name = format_prefixes(rows, hierarchical_enclosures=True) + f'({label})diazene'
    return normalize_enclosing_marks(name) + (f' {place[b]}-oxide' if oxide else '')


def _imide_text(mol, Chem, n):
    """The ring, with its oxo groups as prefixes and the added hydrogen of P-31.1.4.3.4."""
    row = imide_ions(mol, Chem, n)
    if not row:
        return ''
    ring, oxo, one, two, ending = row
    places = oxo.split(',')
    # Every oxo group is a prefix now, so its sp3 ring atoms carry hydro prefixes and
    # indicated hydrogen in place of the hydrogen added for the ketone suffix.
    if len(places) != 4 or places != ['1', '3', '5', '7']:
        return ''
    return f"{oxo}-tetraoxo-{places[2]},{places[3]}-dihydro{ring}-{one},{two}({places[0]}H,{places[1]}H)-{ending}"


CHARGED = (
    (lambda n: n[7] >= 2, diazonium_with_prefixes, 'P-73.2.2.3'),
    (lambda n: n[7] >= 2 and n[8] >= 2, diazonio_anion, 'P-74.1.1/P-73.6'),
    (lambda n: n[7] and n[8], imine_oxide, 'P-62.6/P-74.2.1.1'),
    (lambda n: n[7] == 1 and n[8], acyl_nitrenium, 'P-73.2.2.1'),
    (lambda n: n[15] + n[33] + n[51] == 1, lambda_ring_ion, 'P-72.3/P-73.3'),
    (lambda n: n[7] >= 2 and n[8] >= 4, _imide_text, 'P-72.2/P-73.2'),
)
LABELLED = ((lambda n: n[7] >= 2, labelled_diazene, 'P-82.2/P-68.3.1.3'),)
