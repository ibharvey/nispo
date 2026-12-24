"""P-65.3.1/P-66.4.1: sulfonic, sulfinic and selenium analogue derivatives.

The replaced oxygen atoms are infixes of the acid suffix in alphabetical
order (hydrazono, imido, thio), so the compound takes the name of its plain
sulfonic or sulfinic acid with another ending.
"""
from __future__ import annotations

import re

from .formatting import format_prefixes
from .modified_acid_names import arm_text, order, split_prefixes
from .naming_methods import MethodDecision

RULE = 'P-65.3.1/P-66.1.6'
_HALIDE = {9: 'fluoride', 17: 'chloride', 35: 'bromide', 53: 'iodide'}


def _acid_name(mol, Chem, centers):
    """Name of the acid in which every group of ``centers`` is plain."""
    from .branch_rules import collect_subtree
    from .modified_acid_prefixes import _named
    copy, removed = Chem.RWMol(mol), set()
    for center, host in centers:
        copy.GetAtomWithIdx(center).SetAtomicNum(16)
        for n in mol.GetAtomWithIdx(center).GetNeighbors():
            if n.GetIdx() == host:
                continue
            kind = mol.GetBondBetweenAtoms(center, n.GetIdx()).GetBondType()
            copy.AddBond(center, copy.AddAtom(Chem.Atom(8)), kind)
            removed |= set(collect_subtree(mol, n.GetIdx(), center))
    if removed & {h for _c, h in centers}:
        return ''
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    return _named(Chem.MolToSmiles(acid))


def _double(mol, center, n):
    """(infix, substituent roots, nitrogen) of a doubly bound group."""
    number = n.GetAtomicNum()
    if number in {8, 16} and n.GetDegree() == 1:
        return ('' if number == 8 else 'thio'), []
    if number != 7 or n.GetFormalCharge() or n.IsInRing():
        return None
    rest = [m for m in n.GetNeighbors() if m.GetIdx() != center]
    if rest and rest[0].GetAtomicNum() == 7:
        return ('hydrazono', []) if rest[0].GetDegree() == 1 and rest[0].GetTotalNumHs() == 2 else None
    return 'imido', [(m.GetIdx(), n.GetIdx()) for m in rest]


def _single(mol, center, n):
    """(class, infix, substituent roots) of a singly bound group."""
    number = n.GetAtomicNum()
    if number in _HALIDE:
        return 'halide', '', []
    if number in {8, 16} and n.GetDegree() == 1 and n.GetTotalNumHs() == 1:
        return 'acid', '' if number == 8 else 'thio', []
    if number != 7 or n.GetFormalCharge() or n.IsInRing():
        return None
    rest = [m for m in n.GetNeighbors() if m.GetIdx() != center]
    if any(order(mol, n.GetIdx(), m.GetIdx()) != 1 for m in rest):
        return None
    if any(m.GetAtomicNum() == 7 for m in rest):
        return ('hydrazide', '', []) if len(rest) == 1 and rest[0].GetDegree() == 1 and rest[0].GetTotalNumHs() == 2 \
            else None
    return 'amide', '', [(m.GetIdx(), n.GetIdx()) for m in rest]


def _suffix(stem, infixes, kind):
    counted = [('di' if infixes.count(w) == 2 else '') + w for w in ('hydrazono', 'imido', 'thio') if w in infixes]
    text = stem
    for word in [*counted, {'acid': 'ic acid', 'amide': 'amide', 'hydrazide': 'hydrazide'}[kind]]:
        text = (text[:-1] if text.endswith('o') and word[0] in 'ai' and not (
            text.endswith('thio') and word[0] in 'ai') else text) + word
    return text


def sulfonic_derivative_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 60 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or int(a.GetChiralTag())
                   for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    centers = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in {16, 34} or atom.IsInRing() or atom.GetTotalValence() not in {4, 6}:
            continue
        hosts = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 6]
        if len(hosts) != 1 or atom.GetDegree() != (3 if atom.GetTotalValence() == 4 else 4):
            return None
        centers.append((atom.GetIdx(), hosts[0].GetIdx()))
    if len(centers) == 2:
        return _dihalide(mol, Chem, centers)
    if len(centers) != 1:
        return None
    center, host = centers[0]
    atom = mol.GetAtomWithIdx(center)
    others = [n for n in atom.GetNeighbors() if n.GetIdx() != host]
    doubles = [_double(mol, center, n) for n in others if order(mol, center, n.GetIdx()) == 2]
    singles = [_single(mol, center, n) for n in others if order(mol, center, n.GetIdx()) == 1]
    if None in doubles or None in singles or len(singles) != 1 or singles[0][0] == 'halide':
        return None
    kind, infix, own = singles[0]
    infixes = [d[0] for d in doubles if d[0]] + ([infix] if infix else [])
    if any(a.GetAtomicNum() in {8, 16} and a.GetIdx() != center and any(b.GetBondTypeAsDouble() == 2 for b in a.GetBonds())
           and a.GetNeighbors()[0].GetIdx() != center for a in mol.GetAtoms()):
        return None
    imides = [d[1] for d in doubles if d[0] == 'imido']
    if own and any(imides) or len(imides) == 2 and any(imides) or imides and own:
        return None
    if kind == 'amide' and any(imides):
        return None
    if not infixes and not (own and any(mol.GetAtomWithIdx(r).GetAtomicNum() == 8 for r, _n in own)):
        return None  # the plain classes have their own routes
    acid = _acid_name(mol, Chem, centers)
    match = re.fullmatch(r'(.*)sulf(on|in)ic acid', acid)
    if not match or (match[2] == 'on') != (atom.GetTotalValence() == 6):
        return None
    ending = _suffix({16: 'sulf', 34: 'selen'}[atom.GetAtomicNum()] + match[2] + 'o', infixes, kind)
    if kind == 'acid' and 'thio' in infixes and any(d[0] == '' for d in doubles) or (
            kind == 'acid' and not infix and 'thio' in infixes):
        ending = ending.replace(' acid', ' S-acid' if infix else ' O-acid')
    rows = [('N', arm_text(mol, Chem, root, nitrogen)) for root, nitrogen in (own or [r for i in imides for r in i])]
    if not all(text for _loc, text in rows):
        return None
    split = split_prefixes(match[1])
    if split is None or rows and not split[0] and re.match(r'[(\[{]', match[1]):
        return None
    parent = split[1] + ending
    name = format_prefixes([*split[0], *rows], hierarchical_enclosures=True)
    return _decision(mol, name + ('-' if name and parent[:1].isdigit() else '') + parent, {center})


def _dihalide(mol, Chem, centers):
    """P-65.5.1: two identical sulfonyl halides are one suffix."""
    halogens = set()
    for center, host in centers:
        others = [n for n in mol.GetAtomWithIdx(center).GetNeighbors() if n.GetIdx() != host]
        ends = [n.GetAtomicNum() for n in others if n.GetAtomicNum() in _HALIDE]
        if len(ends) != 1 or [n.GetAtomicNum() for n in others].count(8) != len(others) - 1 or any(
                n.GetDegree() != 1 for n in others):
            return None
        halogens.add(ends[0])
    if len(halogens) != 1 or any(a.GetAtomicNum() in {7, 8, 15, 16} and a.GetIdx() not in {c for c, _h in centers}
                                 and a.GetNeighbors()[0].GetIdx() not in {c for c, _h in centers}
                                 for a in mol.GetAtoms()):
        return None
    match = re.fullmatch(r'(.*disulf(?:on|in))ic acid', _acid_name(mol, Chem, centers))
    if not match:
        return None
    return _decision(mol, f'{match[1]}yl di{_HALIDE[halogens.pop()]}', {c for c, _h in centers})


def _decision(mol, name, centers):
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(centers), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
