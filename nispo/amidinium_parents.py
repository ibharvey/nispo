"""Amidinium ions as parents (P-73.1.2.1, P-73.7).

The cation takes the name of its imidamide with the suffix 'imidamidium' or
'carboximidamidium'; every acid, ester, amide or junior cation is a prefix.
"""
from __future__ import annotations

import re

_CATION = '[CX3;!R;H1,$(C[#6])](=[NX3+;!R;!$(N~[!#6])])[NX3+0;!R;!$(N~[!#6])]'
# Neutral groups that name a class senior to imidamides (P-41), from their central atom.
_SENIOR = ('[CX3](=[OX1])[OX2,F,Cl,Br,I,SX2]', '[CX3](=[OX1])[NX3]', '[SX4](=[OX1])(=[OX1])[OX2,NX3]',
           '[PX4](=[OX1])([OX2,NX3])[OX2,NX3]')


def amidinium_name(mol, Chem, name):
    """The imidamidium name of an ion that ``name`` writes as a chain or a prefix, or ''."""
    from itertools import product

    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    if (not re.search('ium|azonia', name) or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetFormalCharge() < 0 or a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    rows = {row[0]: row for row in _matches(mol, _CATION)}
    if not rows or len(rows) > 2:
        return ''
    ends = {row[1] for row in rows.values()}
    cuts = _prefix_cuts(mol, Chem, set(rows), {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - ends)
    if cuts is None:
        return ''
    choices = []
    for flips in product((False, True), repeat=len(rows)):
        # P-73.1.2.1: of the two resonance forms the one with the lower letter locants, N,N and not N′,N′.
        neutral = _neutral(mol, Chem, rows.values(), flips)
        if neutral is None:
            continue
        text = _cut_name(neutral, Chem, cuts)
        words = _ium(text, len(rows)) if text else ''
        if words:
            choices.append((words.count('′'), len(words), words))
    return normalize_enclosing_marks(min(choices)[2]) if choices else ''


def _ium(text, count):
    """The cation of the imidamide ``text`` with ``count`` principal groups, or ''."""
    if count == 1:
        return re.sub('imidamide$', 'imidamidium', text) if re.search(
            r'(?<!di)(?:imidamide)$', text) else ''
    if re.search(r'di(?:carbox)?imidamide$', text):
        return re.sub(r'di((?:carbox)?)imidamide$', r'bis(\1imidamidium)', text)
    # A multiplicative name has one group in each parent (P-15.3).
    return re.sub(r'imidamide\)$', 'imidamidium)', text) if re.search(r'di\([^()]*(?<!di)imidamide\)$', text) else ''


def _neutral(mol, Chem, rows, flips):
    copy = Chem.RWMol(mol)
    for (carbon, cation, amine), flip in zip(rows, flips):
        charged, other = copy.GetAtomWithIdx(cation), copy.GetAtomWithIdx(amine)
        charged.SetFormalCharge(0)
        if flip:
            if not other.GetTotalNumHs():
                return None
            copy.GetBondBetweenAtoms(carbon, cation).SetBondType(Chem.BondType.SINGLE)
            copy.GetBondBetweenAtoms(carbon, amine).SetBondType(Chem.BondType.DOUBLE)
        elif not charged.GetTotalNumHs():
            return None
        for atom in (charged, other):
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
        for i in (cation, amine):
            bond = copy.GetBondBetweenAtoms(carbon, i)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
    neutral = copy.GetMol()
    return None if Chem.SanitizeMol(neutral, catchErrors=True) else neutral


def _prefix_cuts(mol, Chem, centres, charged):
    """[(host, root)] of the branches that hold a senior neutral class or another cation, or None."""
    from .branch_rules import collect_subtree
    from .class_followups import _matches

    groups = {row[0] for query in _SENIOR for row in _matches(mol, query)} | charged
    cuts = {}
    for group in groups:
        found = set()
        for centre in centres:
            path = Chem.GetShortestPath(mol, group, centre)
            pair = next(((host, root) for root, host in zip(path, path[1:])
                         if mol.GetAtomWithIdx(host).GetAtomicNum() == 6 and host not in groups
                         and mol.GetBondBetweenAtoms(root, host).GetBondTypeAsDouble() == 1
                         and not mol.GetBondBetweenAtoms(root, host).IsInRing()), None)
            found.add(None if pair is None or pair[0] == centre else pair)
        if len(found) != 1 or None in found:
            return None
        host, root = found.pop()
        cuts[host, root] = set(collect_subtree(mol, root, host))
        if cuts[host, root] & centres:
            return None
    return [cut for cut in cuts if not any(cut[0] in other for key, other in cuts.items() if key != cut)]


def _cut_name(mol, Chem, cuts):
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _name
    from .senior_inorganic_esters import _arm

    if not cuts:
        return _name(Chem.RWMol(mol), Chem)
    rows = [(host, root, _arm(mol, Chem, root, host)) for host, root in cuts]
    return exchanged_name(mol, Chem, rows) if all(text for *_bond, text in rows) else ''
