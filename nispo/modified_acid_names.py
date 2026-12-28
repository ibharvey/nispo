"""P-65.1.3 to P-65.1.5 and P-66: carbon acids modified by functional replacement.

A carbon acid keeps its parent, numbering and prefixes when its characteristic
group is modified by functional replacement. The parent is therefore taken
from the carboxylic acid or amide with the same skeleton, named by the
ordinary route, and only its suffix is rewritten: carboxylic acid becomes
carboperoxoic acid, carboxamide becomes carboximidothioic acid, and so on.
Groups on a second nitrogen, which no ordinary amide can carry, are cited
beside the other prefixes of that name.

The construction is declined when the molecule holds a class that P-41 puts
before the modified group, or when the ordinary name does not end in the one
suffix that is rewritten.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from itertools import combinations

from .constants import MULT, ROOTS
from .formatting import (
    elides_terminal_e,
    enclose_name_unit,
    format_prefixes,
)
from .naming_methods import MethodDecision

RULE = 'P-65.1.3/P-65.1.4/P-65.1.5/P-66.4'
_CHALCOGEN = {8: '', 16: 'thio', 34: 'seleno', 52: 'telluro'}
_SYMBOL = {8: 'O', 16: 'S', 34: 'Se', 52: 'Te'}


def order(mol, a, b):
    bond = mol.GetBondBetweenAtoms(a, b)
    return bond.GetBondTypeAsDouble() if bond is not None else 0


@dataclass(slots=True)
class Site:
    """One carbon with a doubly and a singly bonded characteristic ligand."""
    center: int
    parent: int | None                 # carbon or ring nitrogen of the skeleton
    double: str                        # O, S, Se, Te, N (imido) or NN (hydrazono)
    single: str                        # OH, SH, OO..., N (amide), NN (hydrazide), OR
    atoms: set = field(default_factory=set)
    double_atom: int = -1
    single_atoms: tuple = ()
    arms: list = field(default_factory=list)      # (locant, root, blocked)
    ester: tuple | None = None                    # (chalcogen, organyl root)
    ylidene: list = field(default_factory=list)


def _others(mol, atom, blocked):
    return [n for n in atom.GetNeighbors() if n.GetIdx() != blocked and n.GetAtomicNum() > 1]


def _nitrogen_ligand(mol, site, nitrogen, slot):
    """Read an imido, hydrazono, amide or hydrazide nitrogen; False declines."""
    if nitrogen.IsInRing() or nitrogen.GetFormalCharge() or nitrogen.GetTotalValence() != 3:
        return None
    site.atoms.add(nitrogen.GetIdx())
    beta, arms = [], []
    for other in _others(mol, nitrogen, site.center):
        bond = order(mol, nitrogen.GetIdx(), other.GetIdx())
        if (other.GetAtomicNum() == 7 and not other.IsInRing() and bond == 1
                and not other.GetFormalCharge() and other.GetTotalValence() == 3):
            beta.append(other)
        elif bond == 1:
            arms.append((slot, other.GetIdx(), nitrogen.GetIdx()))
        else:
            return None
    if len(beta) > 1:
        return None
    if not beta:
        site.arms += arms
        return 'N'
    site.atoms.add(beta[0].GetIdx())
    site.arms += arms
    for other in _others(mol, beta[0], nitrogen.GetIdx()):
        bond = order(mol, beta[0].GetIdx(), other.GetIdx())
        if bond == 1 or bond == 2 and other.GetAtomicNum() == 6:
            site.arms.append((slot + 'β', other.GetIdx(), beta[0].GetIdx()))
        else:
            return None
    return 'NN'


def read_site(mol, carbon):
    """Classify one acyclic acid carbon, or return None."""
    if (carbon.GetAtomicNum() != 6 or carbon.IsInRing() or carbon.GetFormalCharge()
            or carbon.GetNumRadicalElectrons() or carbon.GetIsotope()
            or carbon.GetDegree() not in {2, 3}):
        return None
    center, double, single, parent = carbon.GetIdx(), None, None, None
    for neighbor in carbon.GetNeighbors():
        bond, number = order(mol, center, neighbor.GetIdx()), neighbor.GetAtomicNum()
        if bond == 2:
            if number not in {7, 8, 16, 34, 52} or double is not None:
                return None
            double = neighbor
        elif bond != 1:
            return None
        elif number == 6 or number == 7 and neighbor.IsInRing():
            if parent is not None:
                return None
            parent = neighbor
        elif number in {7, 8, 16, 34, 52}:
            if single is not None:
                return None
            single = neighbor
        else:
            return None
    if double is None or single is None:
        return None
    site = Site(center, None if parent is None else parent.GetIdx(), '', '', {center})
    site.double_atom = double.GetIdx()
    if double.GetAtomicNum() == 7:
        kind = _nitrogen_ligand(mol, site, double, 'D')
        if kind is None:
            return None
        site.double = kind
    else:
        if double.GetDegree() != 1 or double.GetFormalCharge():
            return None
        site.atoms.add(double.GetIdx())
        site.double = _SYMBOL[double.GetAtomicNum()]
    if single.IsInRing() or single.GetFormalCharge() or single.GetIsotope():
        return None
    site.atoms.add(single.GetIdx())
    site.single_atoms = (single.GetIdx(),)
    if single.GetAtomicNum() == 7:
        kind = _nitrogen_ligand(mol, site, single, 'S')
        if kind is None:
            return None
        site.single = kind
        return site
    if single.GetTotalValence() != 2:
        return None
    first = _SYMBOL[single.GetAtomicNum()]
    others = _others(mol, single, center)
    if others and others[0].GetAtomicNum() in _SYMBOL and not others[0].IsInRing():
        second = others[0]
        if second.GetFormalCharge() or second.GetTotalValence() != 2:
            return None
        site.atoms.add(second.GetIdx())
        site.single_atoms += (second.GetIdx(),)
        first += _SYMBOL[second.GetAtomicNum()]
        others = _others(mol, second, single.GetIdx())
    if others:
        if others[0].GetAtomicNum() != 6 or acyl_like(mol, others[0], site.single_atoms[-1]):
            return None
        site.ester = (site.single_atoms[-1], others[0].GetIdx())
    site.single = first
    return site


def acyl_like(mol, atom, link):
    return any(b.GetBondTypeAsDouble() >= 2 and b.GetOtherAtomIdx(atom.GetIdx()) != link
               and b.GetOtherAtom(atom).GetAtomicNum() != 6 and not b.GetIsAromatic()
               for b in atom.GetBonds())


# ---------------------------------------------------------------- suffixes

def _affix(double):
    return {'N': 'imid', 'NN': 'hydrazon'}.get(double, '')


def acid_suffix(double, single):
    """(suffix after a chain stem, suffix after a ring, italic acid locant)."""
    if single in {'N', 'NN'}:
        return None
    if double in {'O', 'S', 'Se', 'Te'}:
        if len(single) > 1 and single[1:] and single != 'Se' and single != 'Te':
            if single == 'OO':
                middle = 'peroxo' + _CHALCOGEN[{'O': 8, 'S': 16, 'Se': 34, 'Te': 52}[double]]
                tag = '' if double == 'O' else 'OO'
                return middle + 'ic', 'carbo' + middle + 'ic', tag
            if double == 'O' and single in {'OS', 'SO', 'OSe', 'SeO', 'OTe', 'TeO'}:
                word = {'S': 'thio', 'Se': 'seleno', 'Te': 'telluro'}[single.replace('O', '')]
                return f'({word}peroxoic)', f'carbo({word}peroxoic)', single
            return None
        if double == single != 'O':
            word = {'S': 'thio', 'Se': 'seleno', 'Te': 'telluro'}[double]
            return f'(di{word}ic)', f'carbodi{word}ic', ''
        if 'O' in {double, single}:
            word = {'S': 'thio', 'Se': 'seleno', 'Te': 'telluro'}[(double + single).replace('O', '')]
            return word + 'ic', 'carbo' + word + 'ic', single
        return None
    head = _affix(double)
    if single == 'O':
        return head + 'ic', 'carbo' + head.replace('imid', 'ximid') + 'ic', ''
    if single in {'S', 'Se', 'Te'}:
        middle = head + 'o' + {'S': 'thio', 'Se': 'seleno', 'Te': 'telluro'}[single]
    elif single == 'OO':
        middle = head + 'operoxo'
    else:
        return None
    return middle + 'ic', 'carbo' + middle.replace('imid', 'ximid', 1) + 'ic', ''


def nitrogen_suffix(double, single):
    """Suffixes of amides, amidines, hydrazides and their analogues."""
    head = {'O': '', 'S': 'thio', 'Se': 'seleno', 'Te': 'telluro', 'N': 'imid', 'NN': 'hydrazon'}[double]
    if single == 'N':
        chain = head + 'amide'
    elif single == 'NN':
        chain = head + ('o' if head in {'', 'imid', 'hydrazon'} else '') + 'hydrazide'
    else:
        return None
    if head == 'imid':
        return chain, 'carbox' + chain
    if not head and single == 'N':
        return chain, 'carboxamide'
    return chain, 'carbo' + (chain[1:] if chain.startswith('ohydrazide') else chain)


_STEMS = tuple(sorted((root + 'an' for root in ROOTS.values()), key=len, reverse=True))


def replace_ending(name, count, chain, ring):
    """Rewrite the acid or amide suffix of an ordinary name."""
    retained = {'formic acid': 'methan', 'acetic acid': 'ethan', 'formamide': 'methan',
                'acetamide': 'ethan'}
    if count == 1:
        for ending, stem in retained.items():
            if name.endswith(ending) and not name.endswith('oxamide'):
                return name[:-len(ending)] + join_e(stem, chain)
        for ending in ('benzoic acid', 'benzamide'):
            if name.endswith(ending):
                head = name[:-len(ending)]
                located = re.search(r'(?:^|[^\w])\d', re.sub(r'\([^()]*\)|\[[^\[\]]*\]', '', head))
                return head + ('benzene-1-' if located else 'benzene') + ring
        for ending in ('carboxylic acid', 'carboxamide'):
            if name.endswith(ending):
                return name[:-len(ending)] + ring
        match = re.search(r'(an|en|yn)(?:oic acid|amide)$', name)
        if match:
            return name[:match.start()] + join_e(match.group(1), chain)
        return ''
    if count == 2 and name in {'oxalic acid', 'oxamide'}:
        name = 'ethanedioic acid'
    multiplier = MULT.get(count, '')
    for ending in (multiplier + 'carboxylic acid', multiplier + 'carboxamide'):
        if name.endswith(ending):
            if ring.startswith('carbo('):
                return ''
            return name[:-len(ending)] + multiplier + ring
    for ending in (multiplier + 'oic acid', multiplier + 'amide'):
        if name.endswith('e' + ending):
            if chain.startswith('('):
                return name[:-len(ending)] + 'bis' + chain if count == 2 else ''
            if re.fullmatch(r'(?:thio|seleno|telluro)ic', chain):
                # 'dithioic' is one group with two sulfur atoms, not two groups.
                return f'{name[:-len(ending)]}bis({chain})' if count == 2 else ''
            return name[:-len(ending)] + multiplier + chain
    return ''


def join_e(stem, suffix):
    return stem + ('' if elides_terminal_e(suffix) else 'e') + suffix


# ------------------------------------------------- merging of N prefixes

_PLAIN_PREFIX = sorted(
    {'fluoro', 'chloro', 'bromo', 'iodo', 'hydroxy', 'oxo', 'amino', 'imino', 'nitro', 'nitroso', 'cyano',
     'sulfanyl', 'selanyl', 'sulfanylidene', 'selanylidene', 'methylidene', 'ethylidene', 'phenyl', 'benzyl', 'benzylidene', 'phenoxy', 'formyl',
     'acetyl', 'benzoyl', 'acetamido', 'benzamido', 'carbamoyl', 'sulfamoyl', 'silyl', 'hydrazinyl', 'hydrazinylidene', 'azido',
     'azaniumyl', 'azaniumylidene', 'oxido', 'carboxylato', 'sulfonato', 'phosphonato',
     'isocyanato', 'isocyano', 'thiocyanato', 'isothiocyanato', 'diazo', 'sulfido', 'sulfo', 'carboxy', 'methoxy', 'ethoxy', 'propoxy', 'butoxy',
     *(root + 'yl' for root in ROOTS.values()), *('cyclo' + root + end for root in ROOTS.values() for end in ('yl', 'ylidene'))},
    key=len, reverse=True)
_LOCANTS = re.compile(r"((?:\d+(?:[a-z]|\^\d+)?'*|[NOSP]['′]*(?:\^\d+)?)(?:,(?:\d+(?:[a-z]|\^\d+)?'*|[NOSP]['′]*(?:\^\d+)?))*)-")
_MULTIPLIERS = {word: n for n, word in MULT.items() if 2 <= n <= 12} | {
    'bis': 2, 'tris': 3, 'tetrakis': 4, 'pentakis': 5}
_HETERO_STEM = re.compile(r'(?:oxa|thia|selena|tellura|aza|phospha|arsa|sila|germa|stanna|bora)(?!nyl|midoyl)'
                          r'|(?:ox|thi|az)(?:on|ec)an(?!yl)'
                          r'|(?:ox|thi)(?:ol|in|ep|oc)|az(?:ol|in|et|ep|oc)')
_CLOSING = {'(': ')', '[': ']', '{': '}'}


def _enclosed_end(text, start):
    stack = []
    for i in range(start, len(text)):
        if text[i] in _CLOSING:
            stack.append(_CLOSING[text[i]])
        elif text[i] in ')]}':
            if not stack or stack.pop() != text[i]:
                return -1
            if not stack:
                return i + 1
    return -1


def split_prefixes(name):
    """([(locant, prefix)], parent) for a substitutive name, or None."""
    rows, at = [], 0
    while True:
        match = _LOCANTS.match(name, at)
        if match is None:
            return rows, name[at:]
        locants, i, count = match.group(1).split(','), match.end(), 1
        if len(locants) > 1:
            word = next((w for w in sorted(_MULTIPLIERS, key=len, reverse=True)
                         if name.startswith(w, i) and _MULTIPLIERS[w] == len(locants)), None)
            if word is None:
                return rows, name[at:]
            count, i = len(locants), i + len(word)
        if i < len(name) and name[i] in _CLOSING:
            end = _enclosed_end(name, i)
            if end < 0:
                return None
            unit = name[i + 1:end - 1]
        else:
            unit = next((p for p in _PLAIN_PREFIX if name.startswith(p, i)), None)
            if unit is None:
                # Hydro prefixes stay with the parent they are detached from (P-31.2),
                # and the heteroatoms belong to the name of a ring (P-22.2.2.1, P-31.1.4.2.4).
                return (rows, name[at:]) if count == 1 or name.startswith('hydro', i) or _HETERO_STEM.match(
                    name, i) else None
            end = i + len(unit)
        rows += [(loc, unit) for loc in locants]
        at = end + 1 if name.startswith('-', end) else end


def merge_prefixes(name, extra):
    """Cite ``extra`` (locant, prefix) rows among the prefixes of ``name``."""
    if not extra:
        return name
    stereo = re.match(r'\((?:\d*[RSEZrs],?)+\)-', name)
    head = stereo.group(0) if stereo else ''
    split = split_prefixes(name[len(head):])
    if split is None:
        return ''
    rows, parent = split
    text = format_prefixes([*rows, *extra], hierarchical_enclosures=True)
    joiner = '-' if parent[:1].isdigit() or parent[:1] in '([' and parent[1:2].isdigit() else ''
    return head + text + joiner + parent


# ---------------------------------------------------------- related acids

def _copy_with_acid(mol, Chem, sites, *, amide=False):
    """The skeleton with every site turned into COOH (or C(O)NRR')."""
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .branch_rules import collect_subtree
    copy, removed = Chem.RWMol(mol), set()
    mark_origins(copy)
    for site in sites:
        keep_nitrogen = amide and site.arms
        for atom in site.atoms - {site.center}:
            removed.add(atom)
        for _slot, root, blocked in site.arms:
            branch = set(collect_subtree(mol, root, blocked))
            if site.center in branch:
                return None
            if not amide:
                removed |= branch
        if site.ester:
            branch = set(collect_subtree(mol, site.ester[1], site.ester[0]))
            if site.center in branch:
                return None
            removed |= branch
        oxo = copy.AddAtom(Chem.Atom(8))
        copy.AddBond(site.center, oxo, Chem.BondType.DOUBLE)
        if keep_nitrogen or amide:
            nitrogen = copy.AddAtom(Chem.Atom(7))
            copy.AddBond(site.center, nitrogen, Chem.BondType.SINGLE)
            for _slot, root, _blocked in site.arms:
                copy.AddBond(nitrogen, root, Chem.BondType.SINGLE)
        else:
            copy.AddBond(site.center, copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
        centre = copy.GetAtomWithIdx(site.center)
        centre.SetNoImplicit(False)
        centre.SetNumExplicitHs(0)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    out = copy.GetMol()
    if Chem.SanitizeMol(out, catchErrors=True):
        return None
    return with_original_descriptors(mol, out, Chem)


def related_name(mol, Chem, sites):
    from .centre_operations import _engine_name
    copy = _copy_with_acid(mol, Chem, sites)
    return _engine_name(copy) if copy is not None else ''


def arm_text(mol, Chem, root, blocked):
    from .branch_rules import branch_prefix, collect_subtree
    from .component_mapping import mapped_general_branch
    text, owned = mapped_general_branch(mol, Chem, root, blocked)
    if not text or frozenset(owned) != frozenset(collect_subtree(mol, root, blocked)):
        text = branch_prefix(mol, root, blocked)
    # P-29.6.1: unsubstituted tert-butyl is the preferred prefix.
    return (text or '').replace('(1,1-dimethylethyl)', 'tert-butyl')




def _unmodelled(mol):
    return any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery()
               for a in mol.GetAtoms())


def _nitro_only(mol):
    from .acid_class_seniority import _nitro_charges
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()}
    return not charged or charged <= _nitro_charges(mol)


def _rank(site):
    """P-41 class: 0 acid, 1 ester, 2 amide, 3 hydrazide, 4 amidine and analogues."""
    if site.single not in {'N', 'NN'}:
        return 1 if site.ester else 0
    if site.single == 'N':
        return 2 if site.double in _SYMBOL.values() else 4
    return 3 if site.double in _SYMBOL.values() else 5




def _seniority(site):
    """Rank within one class: oxygen before peroxy, thio, imido, hydrazono (P-42.1)."""
    double = ('O', 'S', 'Se', 'Te', 'N', 'NN').index(site.double)
    peroxy = len(site.single) > 1 and site.single not in {'Se', 'Te', 'NN'}
    # Oxygen is preferred first in the peroxy link, then in the double bond.
    return (_rank(site), double >= 4, not peroxy if double < 4 and site.single != 'O' else peroxy,
            sum(x in site.single for x in ('S', 'Se', 'Te')) if peroxy else 0, double, site.single)


def _competes(mol, sites, owned, rank):
    """Another group of an equal or senior P-41 class lies outside ``owned``."""
    for atom in mol.GetAtoms():
        number, idx = atom.GetAtomicNum(), atom.GetIdx()
        if idx in owned or number not in {6, 7, 15, 16, 33, 34, 51, 52, 5}:
            continue
        polar = [n for n in atom.GetNeighbors() if n.GetAtomicNum() in {7, 8, 16, 34, 52}
                 and n.GetIdx() not in owned]
        multiple = [n for n in polar if order(mol, idx, n.GetIdx()) >= 2 and not
                    mol.GetBondBetweenAtoms(idx, n.GetIdx()).GetIsAromatic()]
        singles = [n for n in polar if order(mol, idx, n.GetIdx()) == 1 and not n.GetIsAromatic()]
        if number == 6:
            if atom.IsInRing():  # P-41: lactones and lactams are named as heterocycles
                singles = [n for n in singles if not mol.GetBondBetweenAtoms(idx, n.GetIdx()).IsInRing()]
            if not multiple or atom.IsInRing() and not singles:
                continue
            if any(order(mol, idx, n.GetIdx()) == 3 for n in multiple):
                continue
            halide = any(n.GetAtomicNum() in {9, 17, 35, 53} for n in atom.GetNeighbors())
            for n in singles:
                if n.GetAtomicNum() != 7 and (n.GetTotalNumHs() or rank >= 1):
                    return True
                if n.GetAtomicNum() == 7 and rank >= 2:
                    return True
            if halide and rank >= 2:
                return True
        elif number in {5, 15, 33, 51}:
            if singles or multiple:
                return True
        elif number in {16, 34, 52} and multiple:
            if any(n.GetAtomicNum() != 7 and n.GetTotalNumHs() for n in singles):
                return True
            if singles and rank >= 1 and any(n.GetAtomicNum() != 7 for n in singles):
                return True
            if singles and rank >= 2:
                return True
    return False


_HYDROXY_ARMS = {8: 'hydroxy', 16: 'sulfanyl', 34: 'selanyl', 52: 'tellanyl'}


def _arm_name(mol, Chem, root, blocked):
    atom = mol.GetAtomWithIdx(root)
    if atom.GetDegree() == 1 and atom.GetAtomicNum() in _HYDROXY_ARMS:
        return _HYDROXY_ARMS[atom.GetAtomicNum()] if atom.GetTotalNumHs() == 1 else ''
    return arm_text(mol, Chem, root, blocked)


def _arm_locants(site):
    """P-66.4.1.4/P-66.4.2/P-66.4.3: letter locants of the nitrogen atoms."""
    if site.single == 'NN' and site.double == 'NN':
        return {'S': 'N', 'Sβ': 'N′', 'Dβ': 'N′′'}
    if site.single == 'NN':
        return {'S': 'N', 'Sβ': 'N′', 'D': 'N′′'}
    if site.single == 'N':
        return {'S': 'N', 'D': 'N′', 'Dβ': 'N′'}
    return {'D': 'N', 'Dβ': 'N′'}


def thioic_prefix_decision(mol, Chem):
    """P-65.1.5.3: hydroxy and sulfanylidene prefixes beside a carboxylic acid.

    The chain is numbered with an imidic acid in place of the thioic O-acid;
    both leave the parent and the hydroxy prefix unchanged.
    """
    from .centre_operations import _engine_name
    sites = [s for s in (read_site(mol, a) for a in mol.GetAtoms()) if s is not None]
    acids = {s.center for s in sites if s.single == 'O' == s.double and not s.ester}
    thioic = [s for s in sites if s.double in {'S', 'Se', 'Te'} and s.single in {'O', 'S', 'Se', 'Te'}
              and (s.single == 'O' and not s.ester or s.parent in acids)]
    if len(thioic) != 1 or not acids or _unmodelled(mol):
        return None
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(thioic[0].double_atom).SetAtomicNum(7)
    copy = copy.GetMol()
    if Chem.SanitizeMol(copy, catchErrors=True):
        return None
    name = _engine_name(Chem.Mol(copy.ToBinary()))
    word = {'S': 'sulfanylidene', 'Se': 'selanylidene', 'Te': 'tellanylidene'}[thioic[0].double]
    if name.count('imino') != 1:
        return None
    acetic = re.fullmatch(r'(hydroxy|sulfanyl|selanyl|tellanyl|\(.+\))\(?imino\)?acetic acid', name)
    if acetic:
        name = f'{acetic[1]}({word})acetic acid'
    else:
        split = split_prefixes(name)
        if split is None or 'imino' not in [text for _loc, text in split[0]]:
            return None
        rows = [(loc, word if text == 'imino' else text) for loc, text in split[0]]
        name = format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset(s.center for s in sites if s.double == 'O'), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def modified_acid_anion(mol, Chem):
    """P-65.6.2.1: the anion of a thioic or dithioic acid."""
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 1 or charged[0].GetFormalCharge() != -1 or charged[0].GetAtomicNum() not in {8, 16, 34, 52}:
        return None
    end = charged[0]
    if end.GetDegree() != 1 or end.GetNeighbors()[0].GetAtomicNum() != 6 or not any(
            b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(end.GetNeighbors()[0]).GetAtomicNum() in {8, 16, 34, 52}
            for b in end.GetNeighbors()[0].GetBonds()):
        return None
    copy = Chem.RWMol(mol)
    neutral = copy.GetAtomWithIdx(end.GetIdx())
    neutral.SetFormalCharge(0)
    neutral.SetNoImplicit(False)
    copy = copy.GetMol()
    if Chem.SanitizeMol(copy, catchErrors=True):
        return None
    decision = modified_acid_decision(Chem.Mol(copy.ToBinary()), Chem)
    if decision is None or decision.principal_centers != {end.GetNeighbors()[0].GetIdx()}:
        return None
    match = re.fullmatch(r'(.+)ic(\)?) (?:[A-Z][a-z]?(?:[A-Z][a-z]?)?-)?acid', decision.name)
    if match is None:
        return None
    from dataclasses import replace
    return replace(decision, name=match[1] + 'ate' + (match[2] or ''))


def _oxamic_as_acetic(mol, Chem, sites, located):
    """amino(oxo)acetic acid: oxamic acid (P-65.1.6.1) has no imidic or thioic form."""
    from .centre_operations import _engine_name
    from .configuration_presentation import _omit_acetic_prefix_locants

    copy = _copy_with_acid(mol, Chem, sites)
    rows = copy.GetSubstructMatches(Chem.MolFromSmarts('[OX2H1][CX3]=O')) if copy is not None else ()
    if len(rows) != 1:
        return ''
    ester = Chem.RWMol(copy)
    ester.AddBond(rows[0][0], ester.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
    ester.GetAtomWithIdx(rows[0][0]).SetNumExplicitHs(0)
    ester = ester.GetMol()
    if Chem.SanitizeMol(ester, catchErrors=True):
        return ''
    name = _engine_name(ester)
    if not re.match('methyl .*acetate$', name):
        return ''
    # The raw name has the locant 2, which is needed beside those of N only.
    return (name if located else _omit_acetic_prefix_locants(name))[len('methyl '):-len('ate')] + 'ic acid'


def _with_alpha_locants(name):
    """P-14.3.4.6: a substituted acetic acid with the locant 2, for a suffix that needs N locants."""
    from .senior_class_repairs import _unlocanted

    split = _unlocanted(re.sub(r'^amino(?=\(|acetic)', '(amino)', name))
    if split is None or not split[0] or split[1] != 'acetic acid':
        return name
    return format_prefixes([('2', text) for _locant, text in split[0]], hierarchical_enclosures=True) + split[1]


def _imidic_descriptor(mol, Chem, site):
    """E or Z of the C=N bond of an imidic or hydrazonic group, '' without configuration, None if unknown."""
    if site.double not in {'N', 'NN'} or not mol.GetBondBetweenAtoms(site.center, site.double_atom).GetStereo():
        return ''
    from .stereochemistry import assigned_bond_stereochemistry
    return next((d for a, b, d in assigned_bond_stereochemistry(mol, Chem)
                 if {a, b} == {site.center, site.double_atom}), None)


def _with_descriptor(name, label):
    """P-91.3, P-93.4.2.1: the descriptor in front of the name, or '' beside others that need its locant."""
    if not re.match(r'\((?:\d*[RSEZrs],?)+\)-', name):
        # The locant 1 stands beside the other locants of the chain.
        numbered = re.search(r'\d', re.sub(r'\([^()]*\)|\[[^\[\]]*\]', '', re.sub(r'\([^()]*\)', '', name)))
        located = numbered and re.search(r'(?:an|en|yn)e?(?:imid|hydrazon)[a-z]*ic$', name)
        return f"({'1' if located else ''}{label})-{name}"
    chain = re.search(r'(?:an|en|yn)e?(?:imid|hydrazon)[a-z]*ic$', name)
    if chain is None:
        return ''
    head, rest = name[1:].split(')-', 1)
    rows = [*head.split(','), '1' + label]
    return f"({','.join(sorted(rows, key=lambda row: int(re.match(r'[0-9]*', row)[0] or 0)))})-{rest}"


def configured_imidic_ester(mol, Chem):
    """The imidic or hydrazonic ester or acid when double bonds are configured, else None."""
    from .component_mapping import _general_branch_stereo_is_cited
    from .branch_rules import collect_subtree

    if _unmodelled(mol) and not _nitro_only(mol):
        return None
    sites = [s for s in (read_site(mol, a) for a in mol.GetAtoms()) if s is not None]
    if not sites:
        return None
    first = min(sites, key=_seniority)
    if first.double not in {'N', 'NN'} or first.single in {'N', 'NN'}:
        return None
    for root, blocked in [(r, b) for _slot, r, b in first.arms] + ([first.ester[::-1]] if first.ester else []):
        atoms = frozenset(collect_subtree(mol, root, blocked))
        if not _general_branch_stereo_is_cited(mol, Chem, atoms, _arm_name(mol, Chem, root, blocked)):
            return None
    return modified_acid_decision(mol, Chem)


def modified_acid_decision(mol, Chem):
    """Name ``mol`` on a modified carbon acid, ester, amide or hydrazide."""
    if mol.GetNumHeavyAtoms() > 100 or mol.GetStereoGroups():
        return None
    if _unmodelled(mol) and not _nitro_only(mol):
        return None
    sites = [s for s in (read_site(mol, a) for a in mol.GetAtoms()) if s is not None]
    if not sites:
        return None
    rank = min(map(_seniority, sites))
    senior = [s for s in sites if _seniority(s) == rank]
    if len(senior) > 1 and any(a.atoms & b.atoms for a, b in combinations(senior, 2)):
        senior = senior[:1]  # one group is a substituent on the other's nitrogen
    first = senior[0]
    if first.parent is None and not mol.GetAtomWithIdx(first.center).GetTotalNumHs():
        return None  # carbonic acid family
    arms_of = {root for s in senior for _slot, root, _b in s.arms}
    # An ordinary ester is named here only beside a junior chalcogen ester.
    ordinary_ester = (first.double == first.single == 'O' and first.ester is not None and len(senior) == 1
                      and any(s.ester and 'S' in s.double + s.single for s in sites if s is not first))
    if first.double == 'O' and first.single in {'O', 'N', 'NN'} and not ordinary_ester:
        return None
    if first.double in {'S', 'Se', 'Te'} and first.single in {'N', 'NN'}:
        return None
    if any(mol.GetAtomWithIdx(root).GetAtomicNum() in {9, 17, 35, 53} for root in arms_of):
        return None  # N-halogen amides have their own route
    if first.double == 'N' and first.single == 'N' and any(
            mol.GetAtomWithIdx(root).GetAtomicNum() == 6 and any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(mol.GetAtomWithIdx(root)).GetAtomicNum() == 8
                for b in mol.GetAtomWithIdx(root).GetBonds()) for root in arms_of):
        return None  # P-41: the amide of the acyl group is senior to the imidamide
    from .polyol_ester_words import acylated_oximes, junior_esters, partial_ester_atoms
    ranked = set().union(*(s.atoms for s in sites)) | (partial_ester_atoms(mol) if rank[0] <= 1 else set())
    if first.ester and first.double in {'N', 'NN'}:
        # P-42.1 before P-42.2: an imidic ester is senior to a carbamate, and O-acyl oximes are pseudoketones.
        ranked |= junior_esters(mol) | acylated_oximes(mol)
    if _competes(mol, senior, ranked, rank[0]) or len(Chem.GetMolFrags(mol)) != 1:
        return None
    if len(senior) > 1 and (arms_of or first.ester):
        return None
    if first.single in {'N', 'NN'}:
        suffix = nitrogen_suffix(first.double, first.single)
        tag = ''
    elif ordinary_ester:
        suffix, tag = None, ''
    else:
        found = acid_suffix(first.double, first.single)
        if found is None:
            return None
        suffix, tag = found[:2], found[2]
    ordinary = related_name(mol, Chem, senior)
    if (first.single in {'N', 'NN'} and not arms_of and len(senior) == 1
            and ordinary.endswith('acetic acid') and ordinary != 'acetic acid'):
        # The nitrogen of the suffix needs locants, so C-2 is cited too.
        from .centre_operations import _engine_name
        copy = _copy_with_acid(mol, Chem, senior, amide=True)
        ordinary = _engine_name(copy) if copy is not None else ''
    if first.single not in {'N', 'NN'} and ordinary.endswith('oxamic acid'):
        ordinary = _oxamic_as_acetic(mol, Chem, senior, bool(arms_of))
    if (first.single not in {'N', 'NN'} and first.double in {'N', 'NN'} and arms_of
            and ordinary.endswith('acetic acid') and ordinary != 'acetic acid'):
        ordinary = _with_alpha_locants(ordinary)
    if not ordinary or ' ' in ordinary.removesuffix(' acid'):
        return None
    if ordinary.count('carboxy') > ordinary.count('carboxylic acid'):
        return None
    name = ordinary.removesuffix(' acid') if suffix is None else replace_ending(ordinary, len(senior), *suffix)
    if not name:
        return None
    locants, extra = _arm_locants(first), []
    for slot, root, blocked in first.arms:
        text = _arm_name(mol, Chem, root, blocked)
        if not text:
            return None
        extra.append((locants[slot], text))
    name = merge_prefixes(name, extra)
    if not name:
        return None
    label = _imidic_descriptor(mol, Chem, first)
    if label is None or label and (len(senior) > 1 or not (name := _with_descriptor(name, label))):
        return None
    if first.single not in {'N', 'NN'}:
        if first.ester:
            organyl = arm_text(mol, Chem, first.ester[1], first.ester[0])
            if not organyl or ' ' in organyl:
                return None
            head = tag + '-' if tag else ''
            if head:
                from .heteroatom_prefixes import enclosed
                organyl = organyl if organyl == 'tert-butyl' else enclosed(organyl)     # OO-(cyanomethyl), S-(propan-2-yl)
            name = head + organyl + ' ' + re.sub(r'ic(\)?)$', r'ate\1', name)
        else:
            name += (' ' + tag + '-acid') if tag else ' acid'
            # P-65.1.5.3: the multiplied unit is the complete suffix.
            name = re.sub(r'bis\((\w+ic)\) ((?:[A-Z][a-z]?-)?acid)$', r'bis(\1 \2)', name)
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class' if first.ester else 'substitutive',
                          frozenset(s.center for s in senior), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
