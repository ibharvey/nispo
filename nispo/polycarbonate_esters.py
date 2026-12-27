"""Esters of dicarbonic and tricarbonic acid (P-65.6.3.3.7.2, P-65.2.3).

The chain RO-CO-O-CO-OR' is an ester of a polycarbonic acid (P-41, class 9). It
is no substituent of one of its organyl groups.
"""
from __future__ import annotations

from .constants import MULT

_ORGANYL = '[#6;!$([CX3;!R]=[O,S,N])]'
_LINK = '[CX3;!R](=[OX1])[OX2;!R]'


def polycarbonate_name(mol, Chem, name):
    """The functional class name of a di- or tricarbonate with one or two organyl groups, or ''."""
    from .class_followups import _matches
    from .senior_inorganic_esters import _ACID_CENTRES, _arm
    from .polyester_names import _organyl_words
    from .prefix_presentation import normalize_enclosing_marks

    if name.endswith('carbonate') or not _matches(mol, _LINK + _LINK) or mol.GetNumHeavyAtoms() > 160 or (
            mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1) or any(
                a.GetFormalCharge() and not any(n.GetFormalCharge() for n in a.GetNeighbors())
                or a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    for count in (3, 2):
        for end in (_ORGANYL, '[H]'):
            query = f'{_ORGANYL}[OX2;!R]' + _LINK * count + end if end != '[H]' else (
                f'{_ORGANYL}[OX2;!R]' + _LINK * (count - 1) + '[CX3;!R](=[OX1])[OX2H1]')
            row = next(iter(_matches(mol, query)), None)
            if row is None:
                continue
            chain = {i for i in row[1:] if mol.GetAtomWithIdx(i).GetAtomicNum() == 6} - (
                {row[-1]} if end != '[H]' else set())
            if {m[0] for text in _ACID_CENTRES for m in _matches(mol, text)} != chain:
                return ''
            arms = [_arm(mol, Chem, row[0], row[1])] + ([_arm(mol, Chem, row[-1], row[-2])] if end != '[H]' else [])
            words = _organyl_words(arms) if all(arms) else None
            if not words:
                return ''
            return normalize_enclosing_marks(
                ' '.join([*words, *(['hydrogen'] if end == '[H]' else []), MULT[count] + 'carbonate']))
    return ''
