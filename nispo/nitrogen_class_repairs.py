"""P-41, classes 17 and 19 to 21: pseudoketones (P-64.3.2), imines, hydrazines, diazenes and hydroxylamines beside prefix-only groups.

A nitro, nitroso, azido or isocyano group stopped the writers of these classes,
and the compound was named on its ring or chain. The groups are exchanged for a
halogen, the related compound is named, and they take the place of the marker.
"""
from __future__ import annotations

import re

_UNIT = ('[$([#6;+0]=[NX2;+0;!R]),$([NX3;+0;!R][NX3,NX2;+0;!R]),$([NX2;+0;!R]=[NX2;+0;!R]),'
         '$([CX3;+0;!R](=[OX1])([#6])[NX3;+0;R])]')
_ROOTS = ('[#6][$([NX3+](=[OX1])[OX1-])]', '[#6][$([OX2;!R][NX3+](=[OX1])[OX1-])]', '[#6][$([NX2]=[OX1])]',
          '[#6][$([NX2]=[NX2+]=[NX1-])]', '[#6][$([NX2+]#[CX1-])]', '[#6][$([NX2]=[CX2]=[O,S,Se;X1])]',
          '[#6][$([OX2,SX2][CX2]#[NX1])]')
_SENIOR_ENDING = re.compile(r'(?:imine|amine|aniline|hydrazine|hydrazide|diazene|amide|one)$')
_AMINOOXY = '[NX3;H2;+0][OX2;!R][#6;!$([#6]=[!#6])]'


def nitrogen_class_name(mol, Chem, name):
    """The name on the nitrogen class that ``name`` cites as a prefix, or ''."""
    from .class_followups import _matches
    from .principal_class_gate import HYDRIDE, name_suffix_class

    if ' ' in name and not name.endswith(' isocyanide') or mol.GetNumHeavyAtoms() > 70 or (
            _SENIOR_ENDING.search(name)) or name_suffix_class(name) not in {None, (HYDRIDE, 0)}:
        return ''
    if len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups() or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    from .prefix_only_groups import prefix_only_atoms

    spared = prefix_only_atoms(mol)
    if any(a.GetFormalCharge() and a.GetIdx() not in spared for a in mol.GetAtoms()):
        return ''
    return _beside_prefixes(mol, Chem, name) if any(row[0] not in spared for row in _matches(mol, _UNIT)) else (
        _hydroxylamine(mol, Chem))


def _beside_prefixes(mol, Chem, name):
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _exchanged_name

    cuts = [row[:2] for query in _ROOTS for row in _matches(mol, query)]
    if not cuts:
        return ''
    # The marker has another place in the alphabet than its group: silyl comes after a methyl group.
    more = not _matches(mol, '[Si]')
    names = {normalize_enclosing_marks(_exchanged_name(mol, Chem, cuts, [], silyl)) for silyl in (False, True)[:1 + more]}
    names = sorted((new for new in names if _SENIOR_ENDING.search(new)), key=_cited)
    return names[0] if names and names[0] != name else ''


def _cited(name):
    """P-14.4: the locants in the order of citation."""
    return [int(place) for place in re.findall(r'\d+', name)], name


def _hydroxylamine(mol, Chem):
    """P-68.3.1.1.1.2: H2N-O-R is an O-substituted hydroxylamine where no nitrogen ring is present (P-41, class 21)."""
    from .class_followups import _matches
    from .formatting import _prefix_needs_parentheses
    from .modified_acid_names import arm_text

    rows = _matches(mol, _AMINOOXY)
    if len(rows) != 1 or any(a.IsInRing() and a.GetAtomicNum() == 7 for a in mol.GetAtoms()):
        return ''
    _nitrogen, oxygen, root = rows[0]
    text = arm_text(mol, Chem, root, oxygen)
    if not text or ' ' in text:
        return ''
    return f"O-{f'({text})' if _prefix_needs_parentheses(text) else text}hydroxylamine"
