"""Anions of imidic, hydroximic and chalcogen-replaced imidic acids as the parent (P-41, P-65.1.3, P-72.2.2.2.1.1).

R-C(=N-OH)-S(-) is an N-hydroxy...imidothioate: 'ic acid' of the free acid becomes 'ate'. A general name cited
the anionic atom as oxido or sulfido, or the ion as the anion of an alcohol.
"""
from __future__ import annotations

import re

_ANION = '[CX3;!R](=[NX2;!R])[$([OX1-]),$([SX1-]),$([SeX1-]),$([TeX1-])]'
_ACID_END = re.compile(r'(?<=imid)(ic|o(?:thio|seleno|telluro)ic) acid$')
_SULFATE = '[NX2][OX2][SX4](=[OX1])(=[OX1])[$([OX1-]),$([OX2H1])]'


def imidate_anion_name(mol, Chem, name):
    """The name on the one imidate anion that ``name`` does not have as its ending, or ''."""
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _same_labels

    if re.search(r'imid(?:o[a-z]+)?ate$', name) or mol.GetStereoGroups() or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    rows = _matches(mol, _ANION)
    if len(rows) != 1:
        return ''
    carbon, nitrogen, anion = rows[0]
    cuts = [(row[0], row[1], 'sulfonatooxy' if mol.GetAtomWithIdx(row[-1]).GetFormalCharge() else 'sulfooxy')
            for row in _matches(mol, _SULFATE) if row[0] == nitrogen]
    beside = {n.GetIdx() for _host, root, _text in cuts for sulfur in mol.GetAtomWithIdx(root).GetNeighbors()
              for n in sulfur.GetNeighbors()}
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - {anion} - beside - _nitro_charges(mol):
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    copy.GetAtomWithIdx(anion).SetFormalCharge(0)
    copy.GetAtomWithIdx(anion).SetNoImplicit(False)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True) or not _same_labels(source, acid, Chem, set()):
        return ''
    text = exchanged_name(acid, Chem, cuts)
    new = _ACID_END.sub(lambda found: found[1][:-2] + 'ate', text)
    return normalize_enclosing_marks(new) if new != text else ''
