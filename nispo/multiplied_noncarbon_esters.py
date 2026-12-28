"""Esters of two or more like phosphorus or arsenic acids on one linking group.

P-65.6.3.3.4.1 and P-67.1.3.2: like acids are multiplied, the monovalent organyl
groups come first and the group that joins the acids stands next to the anion:
O,O,O',O'-tetraethyl S,S'-methylene bis(phosphorodithioate). A group on the
central atoms themselves is a prefix of the multiplied anion (P-51.3.1):
tetraethyl methylenebis(phosphonate).
"""
from __future__ import annotations

from .formatting import _is_composite_substituent_name, enclose_name_unit, multiply_component
from .formatting import prefix_alphabetization_key
from .naming_methods import MethodDecision
from .noncarbon_acids import (
    _HYDROGEN, _cites_configuration, _nitrogen_rows, _plain, ACID, ESTER, Declined, acid_word, branch,
    organic_rank, read_centre, substituent_text,
)

RULE = 'P-65.6.3.3.4.1/P-67.1.3.2'
BIS = {2: 'bis', 3: 'tris', 4: 'tetrakis', 5: 'pentakis', 6: 'hexakis'}
_SYMBOL = {15: 'P', 33: 'As'}


def joint_of(mol, centre, others):
    """The one ligand of ``centre`` that leads to the other centres, as (ligand, linking atom, root), or None."""
    from .branch_rules import collect_subtree

    found = []
    for ligand in centre.ligands:
        for root, host in ligand.cuts:
            reached = others & set(collect_subtree(mol, root, host))
            if reached:
                found.append((ligand, host, root, reached))
    if len(found) != 1 or found[0][3] != others or found[0][0].kind not in ('ester', 'substituent'):
        return None
    return found[0][:3]


def linker_text(mol, Chem, joints):
    """The multivalent group that joins the centres; it takes no part of them."""
    from .branch_rules import collect_subtree
    from .centre_operations import _engine_name
    from .heteroatom_multiplicative import _Declined, _linker
    from .multiplicative_units import joining_unit
    from .polyester_names import EsterSite
    from .polyol_ester_words import _multivalent_text, _organyl_acid

    unit = _organyl_acid(mol, Chem, [EsterSite(-1, link, root) for _ligand, link, root in joints])
    if unit is not None:
        text, _locants = _multivalent_text(_engine_name(unit), len(joints))
        if text:
            return text
    cuts = [(link, root) for _ligand, link, root in joints]
    scope = set(range(mol.GetNumAtoms())).difference(*(collect_subtree(mol, link, root) for link, root in cuts))
    if any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in scope):
        text = joining_unit(mol, Chem, cuts)            # with the configuration of its segments
        if text:
            return text
    roots = [root for _link, root in cuts]
    path = set(roots).union(*(Chem.GetShortestPath(mol, a, b) for a in roots for b in roots if a < b))
    # P-51.4: up to three heterounits, such as O-P-O, do not make an 'a' chain.
    few = sum(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in path) < 4
    for hydrides in (True, False) if few else (True,):
        try:
            return _linker(mol, Chem, scope, cuts, hydrides)[0]
        except _Declined:
            continue
    return joining_unit(mol, Chem, cuts) if len(cuts) == 2 else ''


def _anion(mol, Chem, centre, joint, used):
    """The anion word of one acid; a group that joins the centres is left to the multiplied name."""
    number = mol.GetAtomWithIdx(centre.atom).GetAtomicNum()
    texts = [branch(mol, Chem, *row.cuts[0], used) for row in centre.of('substituent') if row is not joint]
    nitrogen, _full = _nitrogen_rows(mol, Chem, centre, used)
    if joint.kind == 'substituent' and (texts or nitrogen or centre.of('amide', 'imido', 'hydrazide', 'hydrazono')):
        raise Declined                          # P and N locants of two kinds
    words = [row.word for row in centre.of('oxo', 'imido', 'hydrazono', 'nitrido', 'acid', 'ester', 'halide', 'amide',
                                           'hydrazide') if row.word]
    prefix = substituent_text(texts, nitrogen, _SYMBOL[number], False, bool(centre.of('imido', 'amide')))
    word = acid_word(number, centre, words, True)
    if not word:
        raise Declined
    return prefix + word


def organyl_words(rows, uniform):
    """Words of the monovalent groups from (centre, chalcogen, text)."""
    grouped = {}
    for place, chalcogen, text in rows:
        grouped.setdefault(text, []).append((chalcogen, place))
    out = []
    for text, places in sorted(grouped.items(), key=lambda row: prefix_alphabetization_key(row[0])):
        word = multiply_component(text, len(places),
                                  nature='compound' if _is_composite_substituent_name(text) else None)
        if not word:
            raise Declined
        out.append(word if uniform else ','.join(c + "'" * k for c, k in sorted(places)) + '-' + word)
    return out


def _name(mol, Chem, centres):
    from .heteroatom_prefixes import enclosed
    from .multiplicative_units import before_the_anion

    atoms = {centre.atom for centre in centres}
    joints = [joint_of(mol, centre, atoms - {centre.atom}) for centre in centres]
    if None in joints or len({(row[0].kind, row[0].chalcogens) for row in joints}) != 1:
        return ''
    used, rows, anions = set(atoms), [], set()
    for k, (centre, (joint, _link, _root)) in enumerate(zip(centres, joints)):
        for ligand in centre.ligands:
            used |= ligand.atoms
        rows += [(k, row.chalcogens[0], branch(mol, Chem, *row.cuts[0], used))
                 for row in centre.of('ester') if row is not joint]
        anions.add((_anion(mol, Chem, centre, joint, used), len(centre.of('acid'))))
    units = {tuple(sorted(row[1:] for row in rows if row[0] == k)) for k in range(len(centres))}
    if len(anions) != 1 or len(units) != 1:
        return ''                               # unlike acids, or groups whose places the name would not show
    (anion, acids), = anions
    elements = {c for centre in centres for row in centre.of('oxo', 'acid', 'ester') for c in row.chalcogens}
    uniform, joint = len(elements) < 2, joints[0][0]
    if acids and not uniform:
        return ''
    text = linker_text(mol, Chem, joints)
    if not text:
        return ''
    words = organyl_words(rows, uniform)
    places = ','.join((joint.chalcogens[0] if joint.kind == 'ester' else _SYMBOL[
        mol.GetAtomWithIdx(centres[0].atom).GetAtomicNum()]) + "'" * k for k in range(len(centres)))
    unit = ' '.join([*_HYDROGEN[acids], anion])
    if joint.kind == 'ester':
        text = before_the_anion(text)
        words.append(text if uniform else f'{places}-{text if text.isalpha() else enclosed(text)}')
        words.append(BIS[len(centres)] + enclose_name_unit(unit))
    else:
        linker = ('' if uniform else places + '-') + (text if text == 'methylene' else enclose_name_unit(text))
        if acids:
            words.append(_HYDROGEN[acids * len(centres)][0])
        words.append(linker + BIS[len(centres)] + enclose_name_unit(anion))
    return ' '.join(words)


def multiplied_noncarbon_ester_decision(mol, Chem):
    """The ester of all noncarbon acids of the molecule when these are alike, or None."""
    from .prefix_presentation import normalize_enclosing_marks

    if sum(a.GetAtomicNum() in _SYMBOL for a in mol.GetAtoms()) < 2 or not _plain(mol):
        return None
    centres = [read_centre(mol, atom) for atom in mol.GetAtoms() if atom.GetAtomicNum() in _SYMBOL]
    if None in centres or not 2 <= len(centres) <= 6 or not all(c.of('ester') for c in centres) or any(
            c.of('anion', 'anhydride', 'nitrido') or c.hydrogens for c in centres):
        return None
    if len({mol.GetAtomWithIdx(c.atom).GetAtomicNum() for c in centres}) != 1:
        return None
    rank = ACID if any(c.of('acid') for c in centres) else ESTER
    owned = set().union(*({c.atom}.union(*(row.atoms for row in c.ligands)) for c in centres))
    if organic_rank(mol, owned) <= rank:
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned:
        from .acid_class_seniority import _nitro_charges
        if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned - _nitro_charges(mol):
            return None
    try:
        name = _name(mol, Chem, centres)
    except (Declined, KeyError, IndexError):
        return None
    name = normalize_enclosing_marks(name)
    if not name or not _cites_configuration(mol, Chem, name):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(c.atom for c in centres), heavy, RULE,
                          component_roles=(('source-noncarbon-acid', heavy, ()),))
