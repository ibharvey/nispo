"""Nitro- and hydroxyguanidines: the parent, or an arm of a senior class (P-41, P-66.4.1.2.1)."""
from __future__ import annotations

import re
from itertools import product

_ARM = '[#6][NX3;!R][CX3;!R](=[NX2][NX3+](=[OX1])[OX1-])[#7]'
# A plain hydride with every group as a prefix, or a descriptor without the locant of its atom.
_LOST = re.compile(r'(?:[a-z](?:an|en|yn)e|benzene)$|^\([RS]\)-\d')


def nitroguanidine_arm_name(mol, Chem, name):
    """P-41: the name of the acid, amide or other class that ``name`` cites as a prefix beside the arm, or ''.

    The arm is a prefix in every such name, so a halogen can hold its place.
    """
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    if 'nitrocarbamimidoyl' not in name or not _LOST.search(name) or mol.GetNumHeavyAtoms() > 100:
        return ''
    sides = {}
    for host, root, centre, *_rest in sorted(_matches(mol, _ARM)):
        sides.setdefault(centre, []).append((host, root))
    if not 1 <= len(sides) <= 2:
        return ''
    for chosen in product(*sides.values()):      # the senior group lies on one side of each guanidine
        cuts = [(host, root, _arm(mol, Chem, root, host)) for host, root in chosen]
        text = exchanged_name(mol, Chem, cuts) if all(text for *_bond, text in cuts) else ''
        if text and not _LOST.search(text):
            return normalize_enclosing_marks(text)
    return ''


_LIGANDS = (('[NX3+](=[OX1])[OX1-]', 'nitro'), ('[OX2H1]', 'hydroxy'))
_GUANIDINE = '[CX3;!R](=[NX2;!R]{})([NX3;!R;+0])[NX3;!R;+0]'
_NUMBERED = re.compile(r'\d-(?:nitro|hydroxy)guanidine$')


def guanidine_parent_name(mol, Chem, name):
    """P-66.4.1.2.1.1: an N″-nitro or N″-hydroxy guanidine that is the senior class, with the locants N, N′ and N″.

    A cyano group on that nitrogen atom is a prefix in the same way and holds its place.
    """
    from .class_followups import _matches, _name
    from .modified_acid_names import split_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .anion_parent_repairs import _swapped
    from .senior_class_repairs import _HEAD, _same_labels

    if name.endswith('guanidine') and not _NUMBERED.search(name) or mol.GetNumHeavyAtoms() > 100:
        return ''
    found = [(row, word) for query, word in _LIGANDS for row in _matches(mol, _GUANIDINE.format(query))]
    if len(found) != 1 or _matches(mol, '[CX2]#[NX1]'):
        return ''
    row, word = found[0]
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source, ligand = Chem.Mol(copy), row[2]
    atom = copy.GetAtomWithIdx(ligand)
    atom.SetAtomicNum(6)
    atom.SetFormalCharge(0)
    atom.SetNoImplicit(False)
    end = copy.AddAtom(Chem.Atom(7))
    copy.GetAtomWithIdx(end).SetIntProp('_source', -1)
    copy.AddBond(ligand, end, Chem.BondType.TRIPLE)
    for i in sorted((i for i in row[3:] if word == 'nitro' and mol.GetAtomWithIdx(i).GetAtomicNum() == 8), reverse=True):
        copy.RemoveAtom(i)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(source, related, Chem, {-1}):
        return ''
    text = _name(Chem.RWMol(related), Chem)
    if not text.endswith('guanidine') or text.count('cyano') != 1 or ' ' in text:
        return ''
    head = _HEAD.match(text)
    split = split_prefixes(text[head.end():] if head else text)
    if split is None or split[1] != 'guanidine':
        return ''
    text = _swapped(text, {'cyano': word})
    return normalize_enclosing_marks(text) if text else ''
