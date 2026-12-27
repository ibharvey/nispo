"""Chalcogen analogues of one- and two-carbon aldehydes and ketones, and mixed derivatives of carbonic acid.

P-64.6.2 and P-64.7.3: C=O is senior to C=S, C=Se and C=Te as a suffix.
P-66.6.3: H-C(=S) is an aldehyde analogue. P-65.2.1.4 and P-65.5.3.1: a halide,
azide or cyanide on C(=X) with an ester group is an ester of the acid with the
infix of that group, and two halides are halides of the acyl group.
"""
from __future__ import annotations

from .constants import MULT

_HALIDE = {9: 'fluorid', 17: 'chlorid', 35: 'bromid', 53: 'iodid'}
_INFIX = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_WIDE = '[$([OX1]),$([SX1]),$([SeX1]),$([TeX1]),$([NX2]([#6,#1])),$([NX2H1]),$([NX2][OH1])]'
_HALOGENATED = f'[F,Cl,Br,I][CX3;!R](={_WIDE})[F,Cl,Br,I,$([OX2,SX2,SeX2;!R][#6;!$([CX3]=[O,S,N]);!$(C#N)]),$([NX3;!R])]'
_DITHIOIMIDATE = '[#6;!$([CX3]=[O,S,N]);!$(C#N)][OX2,SX2;!R][CX3;!R](=[NX2;$([N][#6;!$([#6]#N)]),$([NH1])])[OX2,SX2;!R][#6;!$([CX3]=[O,S,N]);!$(C#N)]'

_ORDER = (8, 16, 34, 52)
_ONE = {8: 'one', 16: 'thione', 34: 'selone', 52: 'tellone'}
_AL = {8: 'al', 16: 'thial', 34: 'selenal', 52: 'tellanal'}
_YLIDENE = {7: 'imino', 8: 'oxo', 16: 'sulfanylidene', 34: 'selanylidene', 52: 'tellanylidene'}
_CARBON = {1: 'meth', 2: 'eth', 3: 'prop', 4: 'but', 5: 'pent', 6: 'hex'}


def small_carbon_name(mol, Chem, name):
    """The name of these classes where ``name`` misses them, or ''."""
    if len(name) > 400 or not name:
        return ''
    from .class_followups import _matches

    if mol.GetNumHeavyAtoms() > 60 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ''
    rows = {row[1]: row for row in _matches(mol, _HALOGENATED)}
    if len(rows) == 1 and not name.endswith(('ate', 'ic amide')):
        text = _halogenated(mol, Chem, next(iter(rows.values())))
        return text if text != name else ''
    rows = {row[2]: row for row in _matches(mol, _DITHIOIMIDATE)}
    if len(rows) == 1 and not name.endswith('ate'):
        return _imidate(mol, Chem, next(iter(rows.values())))
    return ring_ketene_name(mol, Chem, name)


def _alone(mol, centre, amides=False):
    """Whether no other acid, ester or charged group of at least the same class is present."""
    from .cited_ester_parents import _centres
    from .class_followups import _matches
    from .modified_acid_names import _nitro_only

    others = _centres(mol) | {row[0] for row in _matches(mol, '[CX3](=[O,S,N])[OX2H1,OX1-]')}
    if amides:
        others |= {row[0] for row in _matches(mol, '[CX3,S,P;!R](=[O,S])[NX3,F,Cl,Br,I]')}
    return _nitro_only(mol) and not others - {centre}


def _ylidene_part(mol, Chem, centre, end):
    """('' or 'imid' or infix, prefix on the imide nitrogen) for the doubly bonded atom, or None."""
    from .hetero_prefix_names import prefix_text

    atom = mol.GetAtomWithIdx(end)
    if atom.GetAtomicNum() != 7:
        return _INFIX.get(atom.GetAtomicNum(), ''), ''
    root = next((n for n in atom.GetNeighbors() if n.GetIdx() != centre), None)
    if root is None:
        return 'imid', ''
    text = prefix_text(mol, Chem, root.GetIdx(), end)
    return ('imid', text) if text and ' ' not in text else None


def _joined_acid(halide, double, link):
    """'carbonochloridothio' and its like: the infixes in alphabetical order (P-65.2.1.4)."""
    parts = [halide + 'o'] + (['imido'] if double == 'imid' else [])
    chalcogens = sorted(x for x in (double if double != 'imid' else '', link) if x)
    parts += ['di' + chalcogens[0]] if len(chalcogens) == 2 and chalcogens[0] == chalcogens[1] else chalcogens
    return 'carbono' + ''.join(parts).replace('oimido', 'imido')


def _ended(stem, ending):
    """The stem with its last infix before a vowel: chloridate, imidate, but thioate."""
    return (stem.removesuffix('o') if stem.endswith('ido') else stem) + ending


def _halogenated(mol, Chem, row):
    """P-65.2.1.4, P-65.5.3.1, P-66.1.1.1.2.2: ester, dihalide or amide of an acid C(=X)(halogen)OH."""
    from .constants import MULT as _multiples
    from .formatting import format_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    halogen, centre, end, other = row
    atom, near = mol.GetAtomWithIdx(other), _HALIDE[mol.GetAtomWithIdx(halogen).GetAtomicNum()]
    part = _ylidene_part(mol, Chem, centre, end)
    if part is None or not _alone(mol, centre, amides=atom.GetAtomicNum() == 7):
        return ''
    double, on_imide = part
    lead = format_prefixes([('N', on_imide)], hierarchical_enclosures=True) if on_imide else ''
    if atom.GetAtomicNum() in _HALIDE:
        acyl = {'': 'carbonyl', 'imid': 'carbonimidoyl'}.get(double, 'carbono' + double + 'yl')
        words = sorted((near + 'e', _HALIDE[atom.GetAtomicNum()] + 'e'))
        words = _multiples[2] + words[0] if words[0] == words[1] else ' '.join(words)
        return normalize_enclosing_marks(f'{lead}{acyl} {words}')
    if atom.GetAtomicNum() == 7:
        arms = [_arm(mol, Chem, n.GetIdx(), other) for n in atom.GetNeighbors() if n.GetIdx() != centre]
        if not all(arms) or any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
            return ''
        marks = [('N', text) for text in arms] + ([('N′', on_imide)] if on_imide else [])
        return normalize_enclosing_marks(format_prefixes(marks, hierarchical_enclosures=True) + _ended(
            _joined_acid(near, double, ''), 'ic amide'))
    root = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != centre)
    organyl, link = _arm(mol, Chem, root, other), _INFIX.get(atom.GetAtomicNum(), '')
    if not organyl:
        return ''
    # P-65.6.3.3.5: the letter tells which atom bears the organyl group.
    mixed = double != 'imid' and double != link
    letter = atom.GetSymbol() + '-' if mixed else ''
    return normalize_enclosing_marks(f"{letter}{_enclosed(organyl) if letter else organyl} {lead}{_ended(_joined_acid(near, double, link), 'ate')}")


def _enclosed(text):
    from .formatting import enclose_name_unit
    return text if text.isalpha() else enclose_name_unit(text)


# C=N-CN stays a cyanamide, which is an amide (P-66.1.6.2).
def _imidate(mol, Chem, row):
    """P-65.2.1.3 and P-65.6.3.3.2: diesters of carbonimidic acid and its thio analogues."""
    from .formatting import format_prefixes, prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    centre, part = row[2], _ylidene_part(mol, Chem, row[2], row[3])
    if part is None or not _alone(mol, centre):
        return ''
    links = [(mol.GetAtomWithIdx(i).GetSymbol(), _arm(mol, Chem, root, i)) for root, i in ((row[0], row[1]), (row[5], row[4]))]
    if not all(text for _letter, text in links):
        return ''
    lead = format_prefixes([('N', part[1])], hierarchical_enclosures=True) if part[1] else ''
    letters = [letter for letter, _text in links]
    acid = _ended('carbonimido' + ('', 'thio', 'dithio')[letters.count('S')], 'ate')
    links.sort(key=lambda pair: (prefix_alphabetization_key(pair[1]), pair[0]))
    mixed, same = len(set(letters)) == 2, links[0][1] == links[1][1]
    if same:
        text = links[0][1]
        words = ('O,S-' if mixed else '') + ('di' + text if text.isalpha() else 'bis' + _enclosed(text))
    else:
        words = ' '.join((f'{letter}-{_enclosed(text)}' if mixed else text) for letter, text in links)
    return normalize_enclosing_marks(f'{words} {lead}{acid}')


def cumulated_chalcogen_name(mol, Chem, _numbers):
    """X=C=Y, X=C=C=Y ... and H2C=X without other atoms (P-64.6, P-66.6.3), or ''."""
    ends = [a for a in mol.GetAtoms() if a.GetAtomicNum() != 6]
    chain = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 6]
    if not 1 <= len(ends) <= 2 or len(chain) not in _CARBON or any(
            b.GetBondType() != Chem.BondType.DOUBLE for b in mol.GetBonds()) or any(a.GetDegree() > 2 for a in chain):
        return ''
    numbers = sorted((a.GetAtomicNum() for a in ends), key=lambda z: (z == 7, z))
    if any(z not in _YLIDENE for z in numbers) or numbers[0] == 7 or any(
            a.GetDegree() != 1 or a.GetFormalCharge() for a in ends):
        return ''
    size, bonds = len(chain), len(chain) - 1
    stem = _CARBON[size] + ('ane' if not bonds else 'ene' if bonds == 1 else
                            'a-' + ','.join(map(str, range(1, size))) + f'-{MULT[bonds]}ene')
    if len(ends) == 1:
        if size == 1:
            return 'methane' + _AL[numbers[0]] if numbers[0] != 8 else ''
        return _joined(stem, _ONE[numbers[0]], '1' if size > 2 else '')
    if numbers[0] == numbers[1]:
        return _joined(stem, 'di' + _ONE[numbers[0]], f'1,{size}' if size > 2 else '')
    prefix = _YLIDENE[numbers[1]]
    return (f'{size}-' if size > 2 else '') + prefix + _joined(stem, _ONE[numbers[0]], '1' if size > 2 else '')


def _joined(stem, suffix, locants):
    stem = stem.removesuffix('e') if suffix[0] in 'aeio' else stem
    return stem + (f'-{locants}-' if locants else '') + suffix


_KETENE = '[#6,#1,F,Cl,Br,I][CX3;!R]=[CX2;!R]=[OX1,SX1,$([SeX1]),$([TeX1])]'


def ring_ketene_name(mol, Chem, name):
    """P-41 and P-64.2.2.4: a ketene with ring groups is an ethenone, senior to the rings, or ''."""
    from .class_followups import _matches
    from .formatting import format_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    rows = {row[2]: row for row in _matches(mol, _KETENE)}
    if len(rows) != 1 or name.endswith(('one', 'selone', 'tellone')) or ' ' in name or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    _near, host, centre, end = next(iter(rows.values()))
    if len(_matches(mol, '[#6]=[!#6]')) != 1 or _matches(mol, '[#6]#[#7]') or _matches(mol, '[P,S,B](=O)[O,N]') or _matches(
            mol, '[#7,#8;H1]'):
        return ''
    roots = [n.GetIdx() for n in mol.GetAtomWithIdx(host).GetNeighbors() if n.GetIdx() != centre]
    if not any(mol.GetAtomWithIdx(i).IsInRing() for i in roots) or any(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing() for i in roots):
        return ''
    arms = [_arm(mol, Chem, i, host) for i in roots]
    if not all(arms):
        return ''
    text = format_prefixes([('2', arm) for arm in arms], omit_locants=True, hierarchical_enclosures=True)
    return normalize_enclosing_marks(text + 'ethen' + _ONE[mol.GetAtomWithIdx(end).GetAtomicNum()].replace(
        'thione', 'ethione').replace('selone', 'eselone').replace('tellone', 'etellone'))
