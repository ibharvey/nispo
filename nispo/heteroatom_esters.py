"""Esters whose acid or organyl component holds a rarer element (P-65.6.3).

Silyl, germyl, stannyl and ring boranyl groups count as organyl components.
One acid with its organyl groups gives 'trimethylstannyl acetate'; one
polyvalent group with equal acids gives 'dimethylstannanediyl diacetate'.
"""
from __future__ import annotations

import re

from .bluebook_ionic_acid_methods import _out, _plain
from .configuration_census import configuration_cited
from .formatting import _is_composite_substituent_name, enclose_name_unit
from .heteroatom_hydrides import ACID, SULFINIC, _ALLOWED, _all_groups, _order
from .heteroatom_multiplicative import _BIS, _Declined, _linker
from .heteroatom_prefixes import branch_prefix
from .noncarbon_acids import Declined, ester_words, is_acid_centre, is_acyl_carbon
from .polyester_names import _SIMPLE_ANION, _multiplied_anion

RULE = 'P-65.6.3.3'
_LINKS = {8: 'O', 16: 'S', 34: 'Se'}


@configuration_cited
def ester_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED, configured=True, limit=160):
        return None
    links = _ester_links(mol)
    if not links:
        return None
    if any(g.rank[0] <= SULFINIC and g.rank[0] >= ACID for g in _all_groups(mol)) or _free_acid(mol):
        return None
    try:
        name = _name(mol, Chem, links)
    except (Declined, _Declined, KeyError, IndexError):
        return None
    return _out(mol, name, [links[0][0]], RULE, 'functional-class') if name else None


def _acyl(mol, atom, blocked):
    """1 for a carbon acid group, 2 for a sulfonic or sulfinic one."""
    if atom.GetAtomicNum() == 6:
        return 1 if is_acyl_carbon(mol, atom, blocked) and not any(
            b.GetBondTypeAsDouble() == 3 for b in atom.GetBonds()) else 0
    if atom.GetAtomicNum() in (16, 34) and not atom.IsInRing():
        near = [n for n in atom.GetNeighbors() if n.GetIdx() != blocked]
        if any(_order(mol, atom.GetIdx(), n.GetIdx()) == 2 for n in near) and any(
                n.GetAtomicNum() == 6 for n in near):
            return 2
    return 0


def _ester_links(mol):
    """[(acyl atom, chalcogen, organyl atom, kind)], or None when not separable."""
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in _LINKS or atom.IsInRing() or atom.GetDegree() != 2:
            continue
        a, b = atom.GetNeighbors()
        x = atom.GetIdx()
        if any(bond.GetBondTypeAsDouble() != 1 for bond in atom.GetBonds()):
            continue
        kinds = _acyl(mol, a, x), _acyl(mol, b, x)
        if not any(kinds):
            continue
        if all(kinds):
            return None             # an anhydride
        acyl, organyl = (a, b) if kinds[0] else (b, a)
        number = organyl.GetAtomicNum()
        if number != 6 and any(n.GetAtomicNum() == 8 and any(
                k.GetAtomicNum() == 8 for k in n.GetNeighbors()) for n in organyl.GetNeighbors()):
            return None             # silyl_peroxy_ester_methods
        if number not in (6, 14, 32, 50, 82) and not (
                number in (5, 15, 33, 51) and organyl.IsInRing()
                or number in (33, 51, 83) and not _acidic(mol, organyl, x)):
            return None
        if number != 6 and not organyl.IsInRing() and number in (33, 51) and is_acid_centre(
                mol, organyl, x):
            return None
        out.append((acyl.GetIdx(), x, organyl.GetIdx(), max(kinds)))
    if len({kind for *_, kind in out}) > 1:
        return None
    return out


def _acidic(mol, atom, blocked):
    return atom.GetAtomicNum() != 83 and any(
        n.GetAtomicNum() in (7, 8, 16, 34) for n in atom.GetNeighbors() if n.GetIdx() != blocked)


def _free_acid(mol):
    """An OH or SH group of carbonic acid and its analogues, or of a noncarbon acid without ester groups (P-67.1.3.2)."""
    from .polyol_ester_words import partial_ester_atoms

    esters = partial_ester_atoms(mol)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() in (8, 16, 34) and atom.GetDegree() == 1 and atom.GetTotalNumHs():
            host = atom.GetNeighbors()[0]
            if host.GetIdx() in esters:
                continue
            if host.GetAtomicNum() in (5, 7, 15, 33, 51) or host.GetAtomicNum() in (16, 34, 52) and any(
                    b.GetBondTypeAsDouble() == 2 for b in host.GetBonds()):
                return True
            if host.GetAtomicNum() == 6 and host.GetDegree() == 3 and all(
                    n.GetAtomicNum() in (7, 8, 16, 34) for n in host.GetNeighbors()):
                return True
    return False


def _acid_name(mol, Chem, atoms, chalcogens):
    from .centre_operations import _engine_name
    from .analogue_configuration import mark_origins, with_original_descriptors
    keep = atoms | chalcogens
    part = Chem.RWMol(mol)
    mark_origins(part)
    for i in chalcogens:
        part.GetAtomWithIdx(i).SetNoImplicit(False)
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        part.RemoveAtom(i)
    unit = part.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        raise Declined
    unit = with_original_descriptors(mol, unit, Chem)
    if unit is None:
        raise Declined
    name = _engine_name(unit)
    match = re.fullmatch(r'(.*)ic (?:([A-Z][a-z]?)-)?acid', name)
    if not match or ' ' in match.group(1):
        raise Declined
    if len(chalcogens) > 1 and re.search(r'carboxy(?!l)', match.group(1)):
        raise Declined              # an acid group outside the suffix keeps its own ester
    return match.group(1) + 'ate', match.group(2)


def _name(mol, Chem, links):
    acids, organyls = {}, {}
    cut = {frozenset((x, r)) for _, x, r, _ in links}
    for a, x, r, _ in links:
        acids.setdefault(_side(mol, x, cut), []).append((x, r))
        organyls.setdefault(_side(mol, r, cut), []).append((x, r))
    if len(acids) == 1:
        (atoms, bonds), = acids.items()
        if len(organyls) != len(bonds):
            return None             # a cyclic diester
        word, locant = _acid_name(mol, Chem, atoms, {x for x, _ in bonds})
        elements = {mol.GetAtomWithIdx(x).GetAtomicNum() for x, _ in bonds}
        if locant or elements != {8}:
            if len(bonds) != 1:
                return None
        rows = []
        for x, r in bonds:
            row = branch_prefix(mol, Chem, r, x)
            if row is None:
                return None
            mark = _LINKS[mol.GetAtomWithIdx(x).GetAtomicNum()] if locant else ''
            text = row[0]
            if mark and (not text.isalpha() or _is_composite_substituent_name(text)):
                text = text if text.startswith('(') else enclose_name_unit(text)
            rows.append((mark, text))
        if len({text for _, text in rows}) > 1 and not locant:
            from .mixed_ester_names import group_locants
            places = group_locants(mol, Chem, atoms, [x for x, _ in bonds])
            if places is None:
                return None
            if places:
                return ' '.join([*ester_words([(places[x], text) for (x, _), (_, text) in zip(bonds, rows)],
                                              False), word])
        return ' '.join([*ester_words(rows, not locant), word])
    if len(organyls) != 1 or any(len(bonds) != 1 for bonds in acids.values()):
        return None
    words = {_acid_name(mol, Chem, atoms, {bonds[0][0]}) for atoms, bonds in acids.items()}
    (atoms, bonds), = organyls.items()
    if len(words) != 1:
        return None
    (word, locant), = words
    if locant or any(mol.GetAtomWithIdx(x).GetAtomicNum() != 8 for x, _ in bonds):
        return None
    from .replacement_substituent_chains import holds_replacement_chain
    if holds_replacement_chain(mol, bonds[0][1], atoms):
        return None                 # polyol_ester_words has the 'a' chain (P-51.4.1)
    text, _ = _linker(mol, Chem, set(atoms), bonds, True)
    count = len(bonds)
    if word in _SIMPLE_ANION:
        return f'{text} {_multiplied_anion(word, count)}'
    return f'{text} {_BIS[count]}{enclose_name_unit(word)}'


def _side(mol, start, cut):
    """Atoms joined to ``start`` without crossing an ester bond."""
    seen, stack = {start}, [start]
    while stack:
        atom = mol.GetAtomWithIdx(stack.pop())
        for n in atom.GetNeighbors():
            i = n.GetIdx()
            if i not in seen and frozenset((atom.GetIdx(), i)) not in cut and n.GetAtomicNum() > 1:
                seen.add(i)
                stack.append(i)
    return frozenset(seen)
