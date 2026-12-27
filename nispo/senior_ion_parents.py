"""Parent anions and cations that a general route cites as a prefix (P-41, P-72.6, P-73.6, P-73.7).

Anions (class 4) rank before zwitterions, cations (class 6) and every neutral
class. An anionic phosphate or diphosphate ester is therefore the parent, and a
cation or a carboxylic acid beside it is a prefix of the organyl group. Among
cations a guanidinium ion ranks before the ammonium ions and hydrides.
"""
from __future__ import annotations

import re

_ESTER_WORD = {1: 'phosphate', 2: 'diphosphate', 3: 'triphosphate'}
_HYDROGEN = re.compile(r' (?P<open>(?:di|bis|tris|tetrakis)?\(?)(?:di|tri|tetra)hydrogen (?P<word>(?:di|tri)?phosphate\)?)$')
_GUANIDINIUM = '[CX3;!R](=[NX3+;!R])([NX3+0;!R])[NX3+0;!R]'
_SHORT_VINYL = re.compile(r'^(1-[a-z]+)-ethenyl$')


def _phosphate_chains(mol):
    """[(organyl atom, ester oxygen, phosphorus atoms)] of fully ionized ester groups, or None for other anions."""
    rows, owned = [], set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 15 or atom.IsInRing():
            continue
        links = [n for n in atom.GetNeighbors() if n.GetDegree() == 2 and n.GetAtomicNum() == 8]
        roots = [(o, c) for o in links for c in o.GetNeighbors() if c.GetAtomicNum() == 6]
        if not roots:
            continue
        chain, before = [atom.GetIdx()], roots[0][0].GetIdx()
        here = atom
        while True:
            around = list(here.GetNeighbors())
            onward = [n for n in around if n.GetDegree() == 2 and n.GetIdx() != before]
            ends = [n for n in around if n.GetDegree() == 1]
            if (here.GetAtomicNum() != 15 or len(around) != 4 or any(n.GetAtomicNum() != 8 for n in around)
                    or len(onward) > 1 or len(onward) + len(ends) != 3
                    or sorted(n.GetFormalCharge() for n in ends) != [-1] * (len(ends) - 1) + [0]
                    or any(n.GetTotalNumHs() for n in ends)):
                return None
            owned |= {n.GetIdx() for n in ends}
            if not onward:
                break
            before = onward[0].GetIdx()
            here = next(n for n in onward[0].GetNeighbors() if n.GetIdx() != here.GetIdx())
            if here.GetAtomicNum() != 15:
                return None         # a diester of the acid
            chain.append(here.GetIdx())
        rows.append((roots[0][1].GetIdx(), roots[0][0].GetIdx(), tuple(chain)))
    from .acid_class_seniority import _nitro_charges
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0} - owned - _nitro_charges(mol):
        return None
    return rows


def _supported(mol, Chem):
    return not (mol.GetNumHeavyAtoms() > 100 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
        a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()))


def _ion_arm(mol, Chem, root, link):
    """An organyl prefix; -NH3(+) on carbon is the prefix azaniumyl in it (P-73.6), never part of an 'a' chain."""
    from .branch_rules import collect_subtree
    from .class_followups import _free_markers, _matches
    from .senior_class_repairs import _same_labels, _swap
    from .senior_inorganic_esters import _arm

    branch, words = set(collect_subtree(mol, root, link)), {}
    ions = [row[0] for row in _matches(mol, '[NX4H3+][#6]') if row[0] in branch]
    free = _free_markers(mol)
    if link in branch or root in ions or ions and not free:
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    for i in (*ions, link):
        atom = copy.GetAtomWithIdx(i)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        if i != link:
            atom.SetAtomicNum(free[0][0])
            words = {free[0][1]: ('azaniumyl', 1)}
    # The arm on its link atom alone, so that nothing else of the ion changes its writer.
    for i in sorted({a.GetIdx() for a in mol.GetAtoms()} - branch - {link}, reverse=True):
        copy.RemoveAtom(i)
    mol = copy.GetMol()
    if Chem.SanitizeMol(mol, catchErrors=True) or not _same_labels(source, mol, Chem, set()):
        return ''
    root, link = (next(a.GetIdx() for a in mol.GetAtoms() if a.GetIntProp('_source') == i) for i in (root, link))
    text = _SHORT_VINYL.sub(r'\1ethen-1-yl', _arm(mol, Chem, root, link))
    text = _swap(text, words) if words else text
    return '' if 'onia' in text or any(word in text for word in words) else text


_DIESTER_ANION = '[#6;!$([CX3]=[O,S,N])][OX2;!R][PX4;!R](=[OX1])([OX1-])[OX2;!R][#6;!$([CX3]=[O,S,N])]'
_PHOSPHA_CHAIN = re.compile(r'(?:di|tri|tetra)phospha[a-z]*(?:-[\d,]+-[a-z]+)*$')


def anionic_diester_name(mol, Chem, name):
    """One of several like diester anions as the parent of a name that cites them all as prefixes, or ''.

    P-41 (class 4) and P-72.6: the parent is an anion, never the hydride. Of like
    esters the name is the first in alphabetical order (P-45.5). A chain with the
    phosphorus atoms in it keeps its skeletal replacement name (P-51.4).
    """
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches
    from .formatting import enclose_name_unit, prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks, preferred_prefix_presentation
    from .senior_inorganic_esters import _arm

    if ' ' in name or _PHOSPHA_CHAIN.search(name) or name and 'phosph' not in name or not _supported(mol, Chem):
        return ''
    rows = {row[2]: row for row in _matches(mol, _DIESTER_ANION)}
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)
    if len(rows) < 2 or charged != {row[4] for row in rows.values()} or len(rows) != sum(
            a.GetAtomicNum() == 15 for a in mol.GetAtoms()):
        return ''
    names = []
    for row in rows.values():
        arms = [_arm(mol, Chem, row[0], row[1]), _arm(mol, Chem, row[6], row[5])]
        if not all(arms):
            continue
        arms = [preferred_prefix_presentation(arm) for arm in arms]
        arms.sort(key=prefix_alphabetization_key)
        text = ('di' + arms[0] if arms[0].isalpha() else 'bis' + enclose_name_unit(arms[0])) \
            if arms[0] == arms[1] else ' '.join(arms)
        names.append((prefix_alphabetization_key(arms[0]), prefix_alphabetization_key(arms[1]), text))
    return normalize_enclosing_marks(min(names)[2] + ' phosphate') if names else ''


def anionic_phosphate_name(mol, Chem, name):
    """An ionized phosphate, diphosphate or triphosphate ester as the parent anion, or ''.

    P-72.6: of several such groups one is the parent anion. The choice and the
    words are those of the hydrogen phosphates (P-65.6.3.3.4.2, P-67.1.3.2).
    """
    from .class_followups import _name
    from .senior_class_repairs import _same_labels

    if name.endswith(tuple(_ESTER_WORD.values())) and 'phosph' not in name.rpartition(' ')[0] or not _supported(mol, Chem):
        return ''
    if not any(a.GetAtomicNum() == 15 for a in mol.GetAtoms()):
        return ''
    rows = _phosphate_chains(mol)
    if not rows:
        return ''
    from .prefix_presentation import normalize_enclosing_marks
    if len(rows) > 1 and all(len(row[2]) == 1 for row in rows) and not any(
            a.GetFormalCharge() > 0 for a in mol.GetAtoms()):
        neutral = Chem.RWMol(mol)
        for atom in neutral.GetAtoms():
            atom.SetIntProp('_source', atom.GetIdx())
        for atom in neutral.GetAtoms():
            if atom.GetFormalCharge() < 0 and atom.GetNeighbors()[0].GetAtomicNum() == 15:
                atom.SetFormalCharge(0)
                atom.SetNoImplicit(False)
        related = neutral.GetMol()
        if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(neutral, related, Chem, set()):
            return ''
        text = _name(Chem.RWMol(related), Chem)
        if _HYDROGEN.search(text) and text.count('phosphonooxy') + (4 if ' tetrakis(' in text else 3 if (
                ' tris(' in text) else 2 if ' bis(' in text else 1) >= len(rows):
            new = _HYDROGEN.sub(r' \g<open>\g<word>', text).replace('phosphonooxy', 'phosphonatooxy')
            return new if new != name else ''
        return ''
    longest = max(len(row[2]) for row in rows)
    senior = [row for row in rows if len(row[2]) == longest]
    if len(senior) != 1 or longest not in _ESTER_WORD:
        return ''
    organyl = _ion_arm(mol, Chem, *senior[0][:2])
    return normalize_enclosing_marks(f'{organyl} {_ESTER_WORD[longest]}') if organyl else ''


def guanidinium_name(mol, Chem, name):
    """The N-substituted guanidinium ion that ``name`` writes as an 'a' chain or a prefix, or ''.

    P-73.7 (a), (c) and (d): with one cationic centre in every possible parent
    the ion of the imidamide class is senior to aminium ions and to nitrogen
    rings; P-41: a neutral acid beside it is a prefix.
    """
    from itertools import permutations

    from .class_followups import _matches, _side
    from .formatting import format_prefixes, prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks

    if name.endswith('guanidinium') or not _supported(mol, Chem):
        return ''
    rows = {row[0]: row for row in _matches(mol, _GUANIDINIUM)}
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(rows) != 1 or len(charged) > 2 or any(a.GetFormalCharge() != 1 for a in charged):
        return ''
    (centre, *nitrogens), = rows.values()
    arms = []
    for nitrogen in nitrogens:
        roots = [n for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetIdx() != centre]
        if any(n.GetAtomicNum() != 6 or centre in _side(mol, n.GetIdx(), nitrogen) for n in roots):
            return ''
        arms.append([_ion_arm(mol, Chem, n.GetIdx(), nitrogen) for n in roots])
    if not any(arms) or not all(text for row in arms for text in row):
        return ''
    # P-66.4.1.2.1: N, N′ and N″ by the lowest locants, then for the prefix cited first (P-14.4).
    marks, choices = ('N', 'N′', 'N′′'), []
    for order in permutations(arms):
        cited = sorted(((text, k) for k, row in enumerate(order) for text in row),
                       key=lambda pair: (prefix_alphabetization_key(pair[0]), pair[1]))
        choices.append((sorted(k for _text, k in cited), [k for _text, k in cited], cited))
    best = min(choices, key=lambda row: row[:2])[2]
    return normalize_enclosing_marks(
        format_prefixes([(marks[k], text) for text, k in best], hierarchical_enclosures=True) + 'guanidinium')
