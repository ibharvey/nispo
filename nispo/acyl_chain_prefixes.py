"""Acyl prefixes of carbon chains whose carbonyl carbon was written apart (P-65.1.7).

``alkanoyl_from_alkyl`` respells an alkyl ligand of a carbonyl group, attached
by its first atom, as the acyl prefix of the whole chain: the carbonyl carbon
becomes C-1 and every locant of the ligand rises by one.
"""
from __future__ import annotations

import re

from .constants import ROOT_LENGTHS, ROOTS
from .formatting import format_prefixes
from .modified_acid_names import split_prefixes

_ALKYL = re.compile(r'(?P<root>[a-z]+?)(?P<unsaturated>(?:a?-[\d,]+-(?:di|tri|tetra)?(?:en|yn))+|en|yn|)(?:-1-)?yl')
_ACYL = re.compile(r'(?P<root>[a-z]+?)(?P<unsaturated>(?:a?-[\d,]+-(?:di|tri|tetra)?(?:en|yn))+|an)oyl')
_HEAD = re.compile(r'\((?:\d+[RSEZrs],?)+\)-|\([RSEZ]\)-')


def _raised(text):
    return re.sub(r'\d+', lambda number: str(int(number[0]) + 1), text)


def _stem(parent):
    """(carbon atoms, unsaturation, whether an acyl group) of an alkyl or acyl prefix, or None."""
    if parent == 'acetyl':
        return 2, '', True
    match = next((m for m in (_ALKYL.fullmatch(parent), _ACYL.fullmatch(parent))
                  if m is not None and m['root'] in ROOT_LENGTHS), None)
    if match is None:
        return None
    unsaturated = {'en': '-1-en', 'yn': '-1-yn', 'an': ''}.get(match['unsaturated'], match['unsaturated'])
    return ROOT_LENGTHS[match['root']], unsaturated, match.re is _ACYL


def _rows(text):
    """(rows, stem) of a ligand, with the locant 1 for the prefixes of a methyl group, or None."""
    split = split_prefixes(text)
    if split is not None and (stem := _stem(split[1])) is not None:
        return split[0], stem
    from .senior_class_repairs import _unlocanted

    split = _unlocanted(text)
    if split is None or not split[0] or split[1] not in {'methyl', 'acetyl'}:
        return None
    place = '1' if split[1] == 'methyl' else '2'
    return [(place, unit) for _none, unit in split[0]], _stem(split[1])


def alkanoyl_from_alkyl(text, *, locants=False):
    """3-carboxypropanoyl for the ligand 2-carboxyethyl of a carbonyl group, or ''.

    ``locants`` cites them for an acetyl group too, as acetamido needs them.
    """
    match = _HEAD.match(text)
    head = re.sub(r'(?<!\d)([RSEZ])', r'1\1', match[0]) if match else ''
    found = _rows(text[match.end() if match else 0:])
    if found is None:
        return ''
    rows, (count, unsaturated, acyl) = found
    if acyl:
        rows = [*rows, ('1', 'oxo')]     # propanoyl on C=O is 2-oxobutanoyl
    if count + 1 not in ROOTS or any(not loc.isdigit() for loc, _unit in rows) or count == 1 and not rows:
        return ''
    head = _raised(head)
    if count == 1 and not locants:
        return head.replace('2', '', 1) + format_prefixes(
            [('', unit) for _loc, unit in rows], omit_locants=True, hierarchical_enclosures=True,
            separate_unlocanted=True) + 'acetyl'
    prefix = format_prefixes([(str(int(loc) + 1), unit) for loc, unit in rows], hierarchical_enclosures=True)
    if count == 1:
        return head + prefix + 'acetyl'
    return head + prefix + ROOTS[count + 1] + (_raised(unsaturated) or 'an') + 'oyl'


_ACYLAMINO = re.compile(r'[(\[{](?P<acyl>.*(?:(?:an|en|yn|(?<=[)\]}]|[a-z])benz)(?=oyl)|acet(?=yl)))o?yl[)\]}]amino')
_ION_CARBONYL = re.compile(r'[(\[{](?P<ligand>.*azaniumyl.*yl)carbonyl[)\]}]amino')


def amido_from_acylamino(text):
    """P-66.1.1.4.3: butanamido, not butanoylamino, for a single acyl group on NH."""
    ion = _ION_CARBONYL.fullmatch(text)
    if ion is not None and (acyl := alkanoyl_from_alkyl(ion['ligand'], locants=True)):
        text = f'({acyl})amino'      # P-65.1.7.4.1: the chain of the acid with its azaniumyl group (P-73.6)
    match = _ACYLAMINO.fullmatch(text)
    if match is None:
        return text
    depth = 0
    for mark in match['acyl']:
        depth += (mark in '([{') - (mark in ')]}')
        if depth < 0:
            return text
    return match['acyl'] + 'amido' if not depth else text


_CARBAMOYL = re.compile(r'carbam(?:o(?:thio|seleno|telluro)?|imido)yl')


def hydrazine_ligand_unit(text):
    """P-16.5.1: carbamothioyl joins hydrazinylidene directly; methylcarbamothioyl is compound."""
    from .formatting import enclose_name_unit

    if _CARBAMOYL.fullmatch(text) or text.isalpha() and 'carbam' not in text:
        return text
    return enclose_name_unit(text)


_OXOMETHYL = re.compile(r'(?P<first>.+)\(oxo\)methyl|oxo(?P<last>[(\[{].+[)\]}])methyl')
_ONE_LOCANT = re.compile(r'1-.+-1-.+methan-1-one')


def _unit_text(text):
    """``text`` without its own enclosing marks, or as it stands."""
    from .modified_acid_names import _enclosed_end

    return text[1:-1] if text[:1] in '([{' and _enclosed_end(text, 0) == len(text) else text


def carbonyl_from_oxomethyl(mol, root, blocked, text):
    """P-65.1.7.2.1, P-65.1.7.4.2 and P-65.6.3.2.3: C(=O)R with R a ring or RO is an acyl prefix.

    [2-chloro-4-(methanesulfonyl)phenyl](oxo)methyl is 2-chloro-4-(methanesulfonyl)benzoyl,
    and (cyclopentyloxy)(oxo)methyl is (cyclopentyloxy)carbonyl.
    """
    match = _OXOMETHYL.fullmatch(text)
    if match is None:
        return text
    atom = mol.GetAtomWithIdx(root)
    ligands = [n for n in atom.GetNeighbors() if n.GetIdx() != blocked
               and mol.GetBondBetweenAtoms(root, n.GetIdx()).GetBondTypeAsDouble() == 1 and n.GetAtomicNum() > 1]
    if len(ligands) != 1 or atom.IsInRing() or atom.GetIsotope() or atom.GetDegree() != 3:
        return text
    whole, ligand = match['first'] or match['last'], ligands[0]
    unit = _unit_text(whole)
    if ligand.GetAtomicNum() == 8 and unit.endswith('oxy') and (unit != whole or unit.isalpha()):
        return (unit if unit in {'methoxy', 'ethoxy', 'propoxy', 'butoxy', 'phenoxy'} else f'({unit})') + 'carbonyl'
    if ligand.GetAtomicNum() == 7 and ligand.GetDegree() == 2 and unit.endswith('amino') and not ligand.IsInRing():
        organyl = unit.removesuffix('amino')     # P-66.1.1.4.1.1: R-NH-CO- is an N-substituted carbamoyl group
        return organyl + 'carbamoyl' if organyl and (organyl.isalpha() or _unit_text(organyl) != organyl) else text
    if ligand.GetAtomicNum() == 16 and unit == 'sulfanyl' and not ligand.GetFormalCharge():
        return 'sulfanylcarbonyl'               # P-65.2.1.6
    if not ligand.IsInRing() or unit == whole and not unit.isalpha():
        return text
    if unit.endswith('phenyl') and ligand.GetIsAromatic():
        return unit.removesuffix('phenyl') + 'benzoyl'
    from .branch.functional_groups import ring_acyl_spelling

    return ring_acyl_spelling(unit, 'carbonyl') or text


def methanone_spelling(name):
    """P-64.2.2.1 and P-14.3.4.1: (A)(B)methanone has no locants, since all its positions are one atom."""
    from .modified_acid_names import _enclosed_end

    if name.startswith('1,1-') and (match := re.fullmatch(r'1,1-((?:di|bis|tris).+)methan-1-one', name)):
        head = match[1]
        whole = head.startswith('di') and head.isalpha() or _enclosed_end(head, 3) == len(head)
        return head + 'methanone' if whole else name
    match = _ONE_LOCANT.fullmatch(name)
    if match is None:
        return name
    body = name[2:-len('methan-1-one')]
    end = _enclosed_end(body, 0) if body[0] in '([{' else body.find('-1-')
    if end <= 0 or not body.startswith('-1-', end):
        return name
    first, second = body[:end], body[end + 3:]
    if second.isalpha():
        second = f'({second})'
    if _enclosed_end(second, 0) != len(second) or not (first[0] in '([{' or first.isalpha()):
        return name
    return first + second + 'methanone'


_COMPOUND_CARBONYL = re.compile(r'[)\]}](oxy|sulfanyl|selanyl)carbonyl')
_COMPOUND_PHOSPHORYL = re.compile(r'phosphor(?:yl|othioyl|oselenoyl)(?=oxy[)\]}])')


def _opening(name, at):
    """Index of the mark that opens the unit closed at ``at``, or -1."""
    depth = 0
    for first in range(at, -1, -1):
        depth += (name[first] in ')]}') - (name[first] in '([{')
        if not depth:
            return first
    return -1


def enclosed_oxy(name):
    """P-16.5.1.1: carbonyl joins a compound prefix, as in {[(4-nitrobenzyl)oxy]carbonyl}, and so does oxy."""
    from .prefix_presentation import normalize_enclosing_marks

    start, changed = 0, False
    while (match := _COMPOUND_CARBONYL.search(name, start)) is not None:
        first, start = _opening(name, match.start()), match.end()
        if first > 0 and name[first - 1] in '([{':
            end = match.end(1)
            name = f'{name[:first]}({name[first:end]}){name[end:]}'
            changed = True
    start = 0
    while (match := _COMPOUND_PHOSPHORYL.search(name, start)) is not None:
        first, start = _opening(name, match.end() + 3), match.end() + 3     # the whole unit, [(R)(R)phosphoryl]oxy
        if first >= 0 and not name[first + 1].isdigit() and first + 1 < match.start():
            name = f'{name[:first + 1]}({name[first + 1:match.end()]}){name[match.end():]}'
            changed = True
    return normalize_enclosing_marks(name) if changed else name


_ONE_CARBON = re.compile(r'(?:methane(?:di(?:ol|thiol|sulfonic acid)|-1-(?:thi|sel)one)?|methylene)$')


def one_carbon_spelling(name):
    """P-14.3.4.1: the prefixes of a methane parent with one kind of suffix have no locants."""
    from .formatting import format_prefixes
    from .modified_acid_names import split_prefixes

    end = _ONE_CARBON.search(name)
    split = split_prefixes(name[:end.start()] + 'methane') if end else None
    if not split or not split[0] or split[1] != 'methane' or {locant for locant, _text in split[0]} != {'1'}:
        return name
    return format_prefixes(split[0], omit_locants=True, hierarchical_enclosures=True,
                           separate_unlocanted=True) + end[0].replace('-1-', '')