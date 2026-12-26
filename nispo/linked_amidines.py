"""P-66.4.1.1, P-41 and P-51.3: two equal amidine groups on one linking group.

An amidine is an amide in the order of classes, before nitriles, ketones and
hydroxy compounds, so R-C(=NH)-NH-X-NH-C(=NH)-R is the multiplied imidamide:
N,N''-(2-hydroxypropane-1,3-diyl)diethanimidamide.
"""
from __future__ import annotations

import re

from .formatting import enclose_name_unit
from .modified_acid_names import _competes, _nitro_only, order
from .naming_methods import MethodDecision

_PLAIN = re.compile(r'[a-z]+(?:-\d+)?-?carboximidamide')


def _amidine(mol, carbon):
    """(nitrogen that carries the link, its atom in the link, imino nitrogen) of R-C(=NH)-NH-X, or None."""
    if carbon.GetAtomicNum() != 6 or carbon.IsInRing() or carbon.GetDegree() != 3 or carbon.GetFormalCharge():
        return None
    around = {n.GetIdx(): n for n in carbon.GetNeighbors()}
    imino = [i for i, n in around.items() if n.GetAtomicNum() == 7 and n.GetDegree() == 1
             and order(mol, carbon.GetIdx(), i) == 2 and not n.GetFormalCharge()]
    amino = [i for i, n in around.items() if n.GetAtomicNum() == 7 and n.GetDegree() == 2 and not n.IsInRing()
             and order(mol, carbon.GetIdx(), i) == 1 and not n.GetFormalCharge()]
    if len(imino) != 1 or len(amino) != 1 or not any(n.GetAtomicNum() == 6 for n in around.values()):
        return None
    beyond = next(n for n in around[amino[0]].GetNeighbors() if n.GetIdx() != carbon.GetIdx())
    return (amino[0], beyond.GetIdx(), imino[0]) if beyond.GetAtomicNum() == 6 else None


def linked_amidine_decision(mol, Chem):
    """The multiplied name of a molecule with two such groups, or None."""
    from .branch_rules import collect_subtree
    from .centre_operations import _engine_name
    from .configured_linkers import diyl_linker

    units = {a.GetIdx(): row for a in mol.GetAtoms() if (row := _amidine(mol, a)) is not None}
    if (len(units) != 2 or mol.GetNumHeavyAtoms() > 80 or not _nitro_only(mol) or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1 or any(a.GetIsotope() for a in mol.GetAtoms())
            or _competes(mol, (), {i for carbon, row in units.items() for i in (carbon, row[0], row[2])}, 2)):
        return None
    words = set()
    for nitrogen, onward, _imino in units.values():
        part = set(collect_subtree(mol, nitrogen, onward))
        if onward in part or any(mol.GetAtomWithIdx(i).GetChiralTag() for i in part) or any(
                int(b.GetStereo()) > 1 and b.GetBeginAtomIdx() in part for b in mol.GetBonds()):
            return None
        unit = Chem.RWMol(mol)
        unit.GetAtomWithIdx(nitrogen).SetNoImplicit(False)
        for idx in sorted({a.GetIdx() for a in mol.GetAtoms()} - part, reverse=True):
            unit.RemoveAtom(idx)
        unit = unit.GetMol()
        if Chem.SanitizeMol(unit, catchErrors=True):
            return None
        words.add(_engine_name(unit))
    word = words.pop()
    if words or not word.endswith('imidamide') or ' ' in word:
        return None
    linker = diyl_linker(mol, Chem, [row[:2] for row in units.values()])
    if not linker:
        return None
    tail = ('di' + word if word.isalpha() and not word.endswith('carboximidamide')
            else 'di' + enclose_name_unit(word) if _PLAIN.fullmatch(word) else 'bis' + enclose_name_unit(word))
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(f'N,N′′-{enclose_name_unit(linker)}{tail}', 'multiplicative', frozenset(units), heavy,
                          'P-51.3/P-66.4.1.1', component_roles=(('source-functional-graph', heavy, ()),))
