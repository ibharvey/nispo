"""Carboxylic acids that bear sulfoamino and sulfooxy groups.

P-41, class 7: a carboxylic acid is senior to sulfamic and sulfuric acid, so
its group is the suffix and -NH-SO2-OH and -O-SO2-OH are the prefixes
sulfoamino and sulfooxy (P-65.3.2.3, P-67.1.4.4.2). A halogen stands in their place while the
acid is named, and the drawing keeps the descriptors of the compound.
"""
from __future__ import annotations

_GROUPS = (('[#6][NX3;H1;!R][SX4](=[OX1])(=[OX1])[OX2H1]', 'sulfoamino'), ('[#6][OX2;!R][SX4](=[OX1])(=[OX1])[OX2H1]', 'sulfooxy'))
_ACID = '[#6][CX3](=[OX1])[OX2H1]'
_SENIOR = ('[P,B,As,Se,Te,Si]', '[#6][SX4](=O)(=O)[OX2H1,OX1-]')


def acid_with_sulfo_groups_name(mol, Chem, name):
    """The name on the carboxylic acid that ``name`` cites as a prefix, or ''."""
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .class_followups import _free_markers, _matches, _name, _side
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _swap

    if name.endswith('acid') or 'carboxy' not in name or 'sulfo' not in name or not _matches(mol, _ACID) or any(
            _matches(mol, query) for query in _SENIOR) or any(
                a.GetFormalCharge() and not any(n.GetFormalCharge() for n in a.GetNeighbors())
                or a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ''
    copy, removed, words = Chem.RWMol(mol), set(), {}
    mark_origins(copy)
    for (smarts, text), marker in zip(_GROUPS, _free_markers(mol)):
        for host, root, *_rest in _matches(mol, smarts):
            atom = copy.GetAtomWithIdx(root)
            atom.SetAtomicNum(marker[0])
            atom.SetNumExplicitHs(0)
            atom.ClearProp('_nispoOriginalAtom')
            removed |= _side(mol, root, host) - {root}
            words[marker[1]] = text, 1
    for i in sorted(removed, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if not words or Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    acid = with_original_descriptors(mol, acid, Chem)
    text = _name(Chem.RWMol(acid), Chem) if acid is not None else ''
    if not text.endswith('acid') or ' ' in text.removesuffix(' acid'):
        return ''
    new = normalize_enclosing_marks(_swap(text, words))
    return '' if any(word in new for word in words) else new
