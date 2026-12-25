"""Names read from a stand-in group that the ordinary engine names well.

A pseudohalogen behaves like a halogen (P-61.8, P-61.9), a selenonic acid
like a sulfonic acid (P-65.3), a peroxol on a ring nitrogen like a carboxylic
acid on it (P-63.4.2), a thioketone like a ketone (P-64.3) and a germane like
a silane (P-68.2). The group is exchanged, the related compound is named and
only the word for the exchanged group is replaced.
"""
from __future__ import annotations

import re

from .modified_acid_names import split_prefixes
from .naming_methods import MethodDecision


def _related_name(copy, Chem):
    from .modified_acid_prefixes import _named
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    return _named(Chem.MolToSmiles(related))


def _without(copy, atoms):
    for idx in sorted(atoms, reverse=True):
        copy.RemoveAtom(idx)
    return copy


def _swap_word(name, old, new):
    """``new`` for the detachable prefix ``old``, with alphabetical order."""
    from .formatting import format_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    split = split_prefixes(name)
    if split is not None and not split[0] and re.match(rf'[(\[{{]*{old}', name) and name.count(old) == 1:
        return normalize_enclosing_marks(name.replace(old, new))
    if split is None or old in split[1]:
        return ''
    rows = []
    for locant, text in split[0]:
        nested = text != old and old in text
        rows.append((locant, re.sub(rf'{old}(?=[a-z])', new, text) if nested else new if text == old else text))
    if any(old in text for _loc, text in rows):
        return ''
    parent = split[1]
    return normalize_enclosing_marks(format_prefixes(rows, hierarchical_enclosures=True)
                                     + ('-' if parent[:1].isdigit() else '') + parent)


def _pseudohalide(mol, Chem, numbers):
    """P-61.8/P-61.9: one kind of pseudohalogen on a hydrocarbon or silane."""
    if set(numbers) - {6, 7, 8, 14, 16}:
        return ''
    for smarts, size, word in (('[#6,Si][N;D2]=[C;D2]=[O;D1]', 3, 'isocyanato'),
                               ('[#6,Si][N;D2]=[C;D2]=[S;D1]', 3, 'isothiocyanato'),
                               ('[#6,Si][N;D2]=[N;D2]=[N;D1]', 3, 'azido')):
        matches = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
        if not matches:
            continue
        gone = {i for match in matches for i in match[1:]}
        if len(gone) != size * len(matches) or any(
                a.GetAtomicNum() not in {6, 14} for a in mol.GetAtoms() if a.GetIdx() not in gone):
            return ''
        copy = Chem.RWMol(mol)
        for match in matches:
            copy.AddBond(match[0], copy.AddAtom(Chem.Atom(17)), Chem.BondType.SINGLE)
        name = _related_name(_without(copy, gone), Chem)
        return _swap_word(name, 'chloro', word) if name else ''
    return ''


def _chalcogen_acid(mol, Chem, _numbers):
    """P-65.3.1: a selenium or tellurium oxo acid on carbon."""
    acids = [a for a in mol.GetAtoms() if a.GetAtomicNum() in {34, 52}]
    if len(acids) != 1 or any(a.GetAtomicNum() == 16 for a in mol.GetAtoms()):
        return ''
    atom = acids[0]
    kinds = sorted((n.GetAtomicNum(), int(mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble()),
                    n.GetTotalNumHs() if n.GetAtomicNum() == 8 else 0) for n in atom.GetNeighbors())
    oxo = kinds.count((8, 2, 0))
    if [k for k in kinds if k != (8, 2, 0)] != [(6, 1, 0), (8, 1, 1)] or oxo not in {1, 2}:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(16)
    old, new = {1: ('sulfinic acid', 'inic acid'), 2: ('sulfonic acid', 'onic acid')}[oxo]
    name = _related_name(copy, Chem)
    if not name.endswith(old) or name.count('sulf') != 1:
        return ''
    return name.removesuffix(old) + ('selen' if atom.GetAtomicNum() == 34 else 'tellur') + new


def _ring_nitrogen_peroxol(mol, Chem, numbers):
    """P-63.4.2: a hydroperoxy group on a ring nitrogen is a suffix."""
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts('[N;R][O;D2][O;H1]'))
    if len(matches) != 1 or numbers[8] != 2 or set(numbers) - {6, 7, 8}:
        return ''
    ring, first, second = matches[0]
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(first).SetAtomicNum(6)
    copy.AddBond(first, copy.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    name = _related_name(copy, Chem)
    return name.removesuffix('carboxylic acid') + 'peroxol' if name.endswith('-1-carboxylic acid') else ''


def _nitrogen_acid(mol, Chem, _numbers):
    """P-68.3.1.2/P-66.3.1: sulfonic acids of hydrazine; ring-N carbohydrazides."""
    match = mol.GetSubstructMatch(Chem.MolFromSmarts('[NH2][NH]S(=O)[OH]'))
    if match and mol.GetNumHeavyAtoms() - len(match) <= 1:
        sulfur = mol.GetAtomWithIdx(match[2])
        if all(n.GetAtomicNum() in {7, 8} and n.GetDegree() == (2 if n.GetAtomicNum() == 7 else 1)
               for n in sulfur.GetNeighbors()):
            return {4: 'hydrazinesulfinic acid', 6: 'hydrazinesulfonic acid'}.get(sulfur.GetTotalValence(), '')
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts('[N;R]!@C(=O)[NH][NH2]'))
    if len(matches) != 1 or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(matches[0][3]).SetAtomicNum(8)
    name = _related_name(_without(copy, [matches[0][4]]), Chem)
    ending = '-1-carboxylic acid'
    return name.removesuffix(ending) + '-1-carbohydrazide' if name.endswith(ending) else ''


def _selenol_beside_senior(mol, Chem, numbers):
    """P-41: beside an alcohol or thiol a selenol is a selanyl prefix."""
    groups = mol.GetSubstructMatches(Chem.MolFromSmarts('[#6][Se,Te;H1;D1]'))
    senior = mol.GetSubstructMatches(Chem.MolFromSmarts('[#6][O,S;H1;D1]'))
    if len(groups) != 1 or not senior or set(numbers) - {6, 8, 16, 34, 52} or numbers[8] + numbers[16] != len(senior):
        return ''
    selenium = groups[0][1]
    word = 'selanyl' if mol.GetAtomWithIdx(selenium).GetAtomicNum() == 34 else 'tellanyl'
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(selenium).SetAtomicNum(17)
    copy.GetAtomWithIdx(selenium).SetNumExplicitHs(0)
    name = _related_name(copy, Chem)
    return _swap_word(name, 'chloro', word) if name.endswith(('ol', 'phenol')) else ''


def _thioketone(mol, Chem, numbers):
    """P-64.3: thioketones named as their ketones are."""
    if set(numbers) - {6, 7, 16} or not numbers[16]:
        return ''
    rows = [(a, a.GetNeighbors()[0]) for a in mol.GetAtoms() if a.GetAtomicNum() == 16 and a.GetDegree() == 1
            and not a.GetTotalNumHs()]
    if len(rows) != numbers[16]:
        return ''
    for sulfur, carbon in rows:
        around = [n for n in carbon.GetNeighbors() if n.GetIdx() != sulfur.GetIdx()]
        if carbon.GetIsAromatic() or len(around) != 2:
            return ''
        if any(n.GetAtomicNum() != 6 for n in around) and not (
                len(rows) == 1 and all(n.GetAtomicNum() == 7 and n.GetIsAromatic() for n in around)):
            return ''
    copy = Chem.RWMol(mol)
    for sulfur, _carbon in rows:
        copy.GetAtomWithIdx(sulfur.GetIdx()).SetAtomicNum(8)
    name = _related_name(copy, Chem)
    match = re.fullmatch(r'(.*?)(-[^-]*-)?(di|tri|tetra)?one', name)
    if not match or 'carbonyl' in name or 'benzoyl' in name or 'formyl' in name:
        return ''
    stem, locants, count = match[1], match[2] or '', match[3] or ''
    if not count and not stem.endswith('ne'):
        stem += 'e'
    stem = stem.replace('acetyl', '(ethanethioyl)').replace('oxo', 'sulfanylidene')
    stem = re.sub(r'\((\w*an)oyl\)', r'(\1ethioyl)', stem)
    stem = re.sub(r'(?<![a-z(])([a-z]+an)oyl', r'(\1ethioyl)', stem)
    return '' if 'noyl' in stem else f'{stem}{locants}{count}thione'


def _diaryl_ketone(mol, Chem, numbers):
    """P-64.2.2.1/P-64.3: two unsubstituted ring systems on C=O or C=S."""
    from .formatting import format_prefixes
    from .modified_acid_names import arm_text
    chains = [a for a in mol.GetAtoms() if not a.GetIsAromatic()]
    if len(chains) != 2 or {a.GetDegree() for a in chains} != {1, 3}:
        return ''
    carbon, end = sorted(chains, key=lambda a: -a.GetDegree())
    if (carbon.GetAtomicNum() != 6 or end.GetAtomicNum() not in {8, 16} or end.GetTotalNumHs()
            or mol.GetBondBetweenAtoms(carbon.GetIdx(), end.GetIdx()) is None):
        return ''
    if not any(a.GetAtomicNum() not in {1, 6} for a in mol.GetAtoms() if a.GetIsAromatic()):
        return ''
    around = [n.GetIdx() for n in carbon.GetNeighbors() if n.GetIdx() != end.GetIdx()]
    if any(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in around) and end.GetAtomicNum() == 8:
        return ''
    rows = [('', arm_text(mol, Chem, i, carbon.GetIdx())) for i in around]
    if not all(text for _loc, text in rows):
        return ''
    return (format_prefixes(rows, hierarchical_enclosures=True, omit_locants=True, separate_unlocanted=True)
            + ('methanone' if end.GetAtomicNum() == 8 else 'methanethione'))


def _organogermane(mol, Chem, numbers):
    """P-68.2: one germanium, tin or lead atom with simple ligands."""
    centers = [a for a in mol.GetAtoms() if a.GetAtomicNum() in {32, 50, 82}]
    halogens = {9, 17, 35, 53}
    if len(centers) != 1 or centers[0].IsInRing() or centers[0].GetTotalValence() != 4:
        return ''
    if set(numbers) - {6, 32, 50, 82} - halogens or not set(numbers) & halogens:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(centers[0].GetIdx()).SetAtomicNum(14)
    name = _related_name(copy, Chem)
    word = {32: 'germane', 50: 'stannane', 82: 'plumbane'}[centers[0].GetAtomicNum()]
    return name.removesuffix('silane') + word if name.endswith('silane') and name.count('sil') == 1 else ''


def _halogen_imine(mol, Chem, numbers):
    """P-62.3.1.3, P-62.6: an N-halogen imine and its N-oxide.

    The halogen takes the place of the hydroxy group of an N-hydroxy imine."""
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts('[#6]=[N;!R;D2,$([N+]-[O-;D1])]-[F,Cl,Br,I]'))
    charges = sum(bool(a.GetFormalCharge()) for a in mol.GetAtoms())
    if len(sites) != 1:
        return ''
    _carbon, nitrogen, halogen = sites[0]
    word = {9: 'fluoro', 17: 'chloro', 35: 'bromo', 53: 'iodo'}[mol.GetAtomWithIdx(halogen).GetAtomicNum()]
    copy, oxide = Chem.RWMol(mol), mol.GetAtomWithIdx(nitrogen).GetFormalCharge() == 1
    if charges != 2 * oxide:
        return ''
    copy.GetAtomWithIdx(halogen).SetAtomicNum(8)
    if oxide:
        copy.GetAtomWithIdx(nitrogen).SetFormalCharge(0)
        _without(copy, [n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetFormalCharge()])
    name = _related_name(copy, Chem)
    if not name.endswith('imine') or ' ' in name or name.count('N-hydroxy') != 1 or name.count('hydroxy') != 1:
        return ''
    geometry = re.match(r'(?:\([\dEZ,]+\)-)?', name)[0]
    name = _swap_word(name[len(geometry):], 'hydroxy', word)
    return geometry + name + (' N-oxide' if oxide else '') if name else ''


_ROUTES = (
    (lambda n: n[7] and n[6] + n[14], _pseudohalide, 'P-61.8/P-61.9'),
    (lambda n: n[34] + n[52] == 1 and n[8] >= 2, _chalcogen_acid, 'P-65.3.1'),
    (lambda n: n[7] and n[8] == 2, _ring_nitrogen_peroxol, 'P-63.4.2'),
    (lambda n: n[7] >= 2 and n[8], _nitrogen_acid, 'P-66.3.1/P-68.3.1.2'),
    (lambda n: n[34] + n[52] == 1 and n[8] + n[16], _selenol_beside_senior, 'P-41/P-63.1'),
    (lambda n: n[8] + n[16] and n[7] + n[8] + n[16] > 1, _diaryl_ketone, 'P-64.2.2.1/P-64.3'),
    (lambda n: n[16] and not n[8], _thioketone, 'P-64.3'),
    (lambda n: n[32] + n[50] + n[82] == 1, _organogermane, 'P-68.2'),
    (lambda n: n[7] and n[9] + n[17] + n[35] + n[53], _halogen_imine, 'P-62.3.1.3/P-62.6'),
)


def stand_in_decision(mol, Chem, numbers):
    routes = [row for row in _ROUTES if row[0](numbers)]
    if (not routes or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups()
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() or int(a.GetChiralTag()) for a in mol.GetAtoms())
            or len(Chem.GetMolFrags(mol)) != 1):
        return None
    if any(int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        # A halogen and a hydroxy group both rank above the lone pair of the imine.
        routes = [] if any(a.GetFormalCharge() for a in mol.GetAtoms()) else [
            row for row in routes if row[1] is _halogen_imine]
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        routes = [row for row in routes if row[1] in (_pseudohalide, _halogen_imine)]
    for _gate, route, rule in routes:
        name = route(mol, Chem, numbers)
        if name:
            heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
            return MethodDecision(name, 'substitutive', frozenset(), heavy, rule,
                                  component_roles=(('source-functional-graph', heavy, ()),))
    return None
