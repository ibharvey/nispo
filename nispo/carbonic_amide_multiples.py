"""P-66.1.6, P-66.4.1.2 and P-51.3: two linked ureas or guanidines, and condensed ones on ring nitrogen.

Two equal ureas, thioureas or guanidines on one linking group are named by
multiplication: N,N''-(butane-1,4-diyl)bis(N'-methylurea). A biuret or biguanide
that ends in a ring nitrogen atom is a carboxamide or carboximidamide of that ring
(P-66.1.1.1.1.3), and its other half is a carbamoyl or carbamimidoyl group.
"""
from __future__ import annotations

import re

from .configured_linkers import diyl_linker
from .formatting import enclose_name_unit, format_prefixes
from .modified_acid_names import _competes, _nitro_only, arm_text, order
from .naming_methods import MethodDecision

RULE = 'P-51.3/P-66.1.6.1/P-66.4.1.2'
_WORD = {8: 'urea', 16: 'thiourea', 7: 'guanidine'}
_ACYL = {8: 'carbamoyl', 7: 'carbamimidoyl'}


def _neutral(atom):
    return not (atom.GetFormalCharge() or atom.GetIsotope() or atom.GetNumRadicalElectrons())


def _unit(mol, carbon):
    """(element of the double bond, its atom, the two nitrogen atoms) of a carbonic diamide."""
    if carbon.GetAtomicNum() != 6 or carbon.IsInRing() or carbon.GetDegree() != 3 or not _neutral(carbon):
        return None
    double = [n for n in carbon.GetNeighbors() if order(mol, carbon.GetIdx(), n.GetIdx()) == 2]
    single = [n for n in carbon.GetNeighbors() if order(mol, carbon.GetIdx(), n.GetIdx()) == 1]
    if (len(double) != 1 or len(single) != 2 or double[0].GetAtomicNum() not in _WORD
            or double[0].GetDegree() > (2 if double[0].GetAtomicNum() == 7 else 1) or not _neutral(double[0])
            or any(n.GetAtomicNum() != 7 or not _neutral(n) or n.GetTotalValence() != 3 for n in single)):
        return None
    return double[0].GetAtomicNum(), double[0].GetIdx(), tuple(n.GetIdx() for n in single)


def _arms(mol, Chem, nitrogen, blocked):
    """Names of the groups on one acyclic nitrogen atom other than ``blocked``, or None."""
    atom, texts = mol.GetAtomWithIdx(nitrogen), []
    if atom.IsInRing():
        return None
    for ligand in atom.GetNeighbors():
        if ligand.GetIdx() in blocked:
            continue
        if ligand.GetAtomicNum() != 6 or order(mol, nitrogen, ligand.GetIdx()) != 1:
            return None
        text = arm_text(mol, Chem, ligand.GetIdx(), nitrogen)
        if not text or ' ' in text:
            return None
        texts.append(text)
    return texts


def carbonic_amide_multiple_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 80 or not _nitro_only(mol) or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1 or any(a.GetIsotope() for a in mol.GetAtoms())):
        return None
    units = {a.GetIdx(): row for a in mol.GetAtoms() if (row := _unit(mol, a)) is not None}
    if len(units) != 2:
        return None
    (first, left), (second, right) = units.items()
    if left[0] != right[0]:
        return None
    owned = {first, second, left[1], right[1], *left[2], *right[2]}
    if _competes(mol, (), owned, 2):
        return None
    shared = set(left[2]) & set(right[2])
    path = Chem.GetShortestPath(mol, first, second)
    if any(mol.GetAtomWithIdx(row[1]).GetDegree() > 1 and row[1] not in path for row in units.values()):
        return None     # an imino nitrogen atom has a substituent beside the linking group
    name = (_on_ring_nitrogen(mol, Chem, units, min(shared)) if len(shared) == 1
            else _multiplied(mol, Chem, units) if not shared else '')
    if not name:
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive' if shared else 'multiplicative', frozenset(units), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _multiplied(mol, Chem, units):
    configured = any(a.GetChiralTag() for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())
    first, second = units
    path = Chem.GetShortestPath(mol, first, second)
    cuts, words, imino = [], set(), {path[1] == units[first][1], path[-2] == units[second][1]}
    if len(imino) != 1:
        return ''
    for carbon, link, onward in ((first, path[1], path[2]), (second, path[-2], path[-3])):
        if link not in {*units[carbon][2], units[carbon][1]} or mol.GetAtomWithIdx(onward).GetAtomicNum() != 6 or order(
                mol, link, onward) != 1:
            return ''
        arms = [_arms(mol, Chem, n, {carbon, onward}) for n in units[carbon][2]]
        if None in arms:
            return ''
        if imino == {True}:     # P-66.4.1.2.1.3: the amino nitrogen atoms are N and N′, the imino one N′′
            arms.sort(key=lambda texts: (not texts, sorted(texts)))
        elif units[carbon][2][0] != link:
            arms.reverse()
        rows = [(locant, text) for locant, texts in zip(('N', 'N′'), arms) for text in texts]
        words.add(format_prefixes(rows, hierarchical_enclosures=True) if rows else '')
        cuts.append((link, onward))
    if len(words) != 1:
        return ''
    linker = _linker(mol, Chem, cuts) if not configured else _configured_linker(mol, Chem, cuts)
    if not linker and not configured:
        linker = _enclosed(diyl_linker(mol, Chem, cuts))
    if not linker:
        return ''
    kind, prefixes = units[first][0], words.pop()
    locants = 'N′′,N′′′′′' if imino == {True} else 'N,N′′′' if kind == 7 else 'N,N′′'
    # The mark-free di- would read as a dithio group before thiourea.
    unit = _WORD[kind] if not prefixes else prefixes + _WORD[kind]
    tail = ('di' + unit if not prefixes and kind != 16
            else 'bis' + enclose_name_unit(unit))
    return f'{locants}-{linker}{tail}'


def _enclosed(text):
    return enclose_name_unit(text) if text else ''


def _configured_linker(mol, Chem, cuts):
    """The linking group with its descriptors; '' when a unit has a configuration of its own."""
    from .branch_rules import collect_subtree

    outer = {i for link, onward in cuts for i in collect_subtree(mol, link, onward)}
    if any(mol.GetAtomWithIdx(i).GetChiralTag() for i in outer) or any(
            int(b.GetStereo()) > 1 and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & outer for b in mol.GetBonds()):
        return ''
    from .multiplicative_units import joining_unit

    return _enclosed(diyl_linker(mol, Chem, cuts) or joining_unit(mol, Chem, cuts, class_name=False))


def _linker(mol, Chem, cuts):
    """The linking group as it is cited in the name of the plain diurea."""
    from .branch_rules import collect_subtree
    from .centre_operations import _engine_name

    copy, removed = Chem.RWMol(mol), set()
    for link, onward in cuts:
        branch = collect_subtree(mol, link, onward)
        if onward in branch or removed & set(branch):
            return ''
        removed.update(branch)
        near, centre, far, oxygen = (copy.AddAtom(Chem.Atom(z)) for z in (7, 6, 7, 8))
        copy.AddBond(onward, near, Chem.BondType.SINGLE)
        copy.AddBond(near, centre, Chem.BondType.SINGLE)
        copy.AddBond(centre, far, Chem.BondType.SINGLE)
        copy.AddBond(centre, oxygen, Chem.BondType.DOUBLE)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return ''
    found = re.fullmatch(r'N,N′′-(.+)diurea', _engine_name(plain))
    return found.group(1) if found else ''


def _on_ring_nitrogen(mol, Chem, units, bridge):
    from .branch_rules import collect_subtree
    from .class_followups import _bond, _name, exchange

    ring = [c for c, row in units.items() if any(mol.GetAtomWithIdx(n).IsInRing() for n in row[2] if n != bridge)]
    if len(ring) != 1 or mol.GetAtomWithIdx(bridge).GetDegree() != 2:
        return ''
    far = next(c for c in units if c != ring[0])
    kind, _atom, nitrogens = units[far]
    if kind not in _ACYL:
        return ''
    arms = _arms(mol, Chem, next(n for n in nitrogens if n != bridge), {far})
    if arms is None:
        return ''
    # P-65.2.1.5: carbamoyl has one substitutable nitrogen atom, carbamimidoyl two.
    text = format_prefixes([('N', arm) for arm in arms], omit_locants=kind == 8,
                           hierarchical_enclosures=True) + _ACYL[kind]
    # The other half is cited in place of a (bromomethyl) group on the amide nitrogen atom.
    if any(a.GetAtomicNum() == 35 for a in mol.GetAtoms()):
        return ''
    copy = Chem.RWMol(mol)
    _bond(copy, _bond(copy, bridge, 6, Chem.BondType.SINGLE), 35, Chem.BondType.SINGLE)
    name = _name(copy, Chem, collect_subtree(mol, far, bridge))
    name = exchange(name, {'bromomethyl': text}) if name else ''
    return name if name.endswith('carboxamide' if kind == 8 else 'carboximidamide') else ''
