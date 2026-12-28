"""Esters that a general route cites as prefixes: one carboxylic ester, and two like diesters of one diol.

P-41 (class 9): an ester ranks before the heterocycles, pseudoketones, hydroxy
compounds and ethers beside it, also where these are the larger part of the
molecule (P-65.6.3.3.1). P-65.6.3.3.4.1: two like diesters of phosphoric or
another dibasic acid on one central group have a multiplicative name with the
unlike organyl groups in front, 'methyl ethyl X-diyl bis(hydrogen phosphate)'.
"""
from __future__ import annotations

import re

_ESTER = '[#6;!$([CX3;!R]=[O,S,N]);!$([#6]#N)][OX2;!R][CX3;!R](=[OX1])[#6,#1]'
_FORMATE = '[#6;!$([CX3;!R]=[O,S,N]);!$([#6]#N)][OX2;!R][CX3H1;!R]=[OX1]'
# A phosphorus acid whose centre is a ring atom has no acid suffix; its groups are prefixes or oxo groups.
_RING_CENTRE = '[P,S,As,B,Si;R]'
_DIESTERS = (
    ('[#6][OX2;!R][PX4;!R](=[OX1])([OX2H1])[OX2;!R][#6]', 5, 'bis(hydrogen phosphate)'),
    ('[#6][OX2;!R][PX4;!R](=[OX1])([OX1-])[OX2;!R][#6]', 5, 'bis(phosphate)'),
    ('[#6][OX2;!R][SX4;!R](=[OX1])(=[OX1])[OX2;!R][#6]', 5, 'bis(sulfate)'),
    ('[#6][OX2;!R][CX3;!R](=[OX1])[OX2;!R][#6]', 4, 'bis(carbonate)'),
)


def cited_ester_name(mol, Chem, name):
    """The functional class name of the esters that ``name`` cites as prefixes, or ''."""
    if ' ' in name or not any(a.GetAtomicNum() == 8 for a in mol.GetAtoms()):
        return ''
    if mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    return _carboxylic(mol, Chem)


def _centres(mol):
    from .class_followups import _matches
    from .senior_inorganic_esters import _ACID_CENTRES

    ring = {row[0] for row in _matches(mol, _RING_CENTRE)}
    return {row[0] for query in _ACID_CENTRES for row in _matches(mol, query)} - ring


def _carboxylic(mol, Chem):
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _ester_words, _matches, _name, _side
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _same_labels
    from .senior_inorganic_esters import _arm

    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol):
        return ''
    rows = {row[2]: row for query in (_ESTER, _FORMATE) for row in _matches(mol, query)}
    if len(rows) != 1 or _centres(mol) != set(rows):
        return ''
    root, link = next(iter(rows.values()))[:2]
    organyl = _arm(mol, Chem, root, link)
    if not organyl:
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source, gone = Chem.Mol(copy), _side(mol, root, link)
    copy.GetAtomWithIdx(link).SetNoImplicit(False)
    acid = Chem.RWMol(copy)
    for idx in sorted(gone, reverse=True):
        acid.RemoveAtom(idx)
    related = acid.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(source, related, Chem, set()):
        return ''
    return normalize_enclosing_marks(_ester_words(_name(copy, Chem, gone), organyl))


def central_diester_name(mol, Chem, name):
    """P-65.6.3.3.4.1: two like diesters on one diol with a symmetrical place in it, or ''."""
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches
    from .formatting import enclose_name_unit, prefix_alphabetization_key
    from .noncarbon_acids import ESTER, organic_rank
    from .prefix_presentation import normalize_enclosing_marks, preferred_prefix_presentation
    from .senior_inorganic_esters import _arm

    if re.search(r'\b(?:bis|di)[(a-z ]*(?:phosphate\)|sulfate|carbonate)$', name) or not any(
            a.GetAtomicNum() in {6, 15, 16} and a.GetDegree() > 2 and sum(
                n.GetAtomicNum() == 8 for n in a.GetNeighbors()) > 2 for a in mol.GetAtoms()):
        return ''
    if mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return ''
    for query, far, words in _DIESTERS:
        rows = {row[2]: row for row in _matches(mol, query)}
        if len(rows) != 2:
            continue
        others = {row[0] for q in _SENIOR for row in _matches(mol, q)} - set(rows)
        charges = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)
        if others or charges - {i for row in rows.values() for i in row}:
            return ''
        if words == 'bis(carbonate)' and _centres(mol) != set(rows):
            return ''
        if words != 'bis(phosphate)' and organic_rank(mol, {i for row in rows.values() for i in row}) <= ESTER:
            return ''                       # P-67.1.3.2, P-42: the esters of carbon and sulfonic acids are senior
        first, second = rows.values()
        ends = [_ends(mol, row, far, other) for row, other in ((first, second), (second, first))]
        if not all(ends):
            return ''
        arms = [preferred_prefix_presentation(_arm(mol, Chem, *end[0])) for end in ends]
        link = _central(mol, Chem, [end[1] for end in ends], arms[0] == arms[1]) if all(arms) else ''
        if not link:
            return ''
        arms.sort(key=prefix_alphabetization_key)
        lead = ' '.join(arms) if arms[0] != arms[1] else (
            'di' + arms[0] if arms[0].isalpha() else 'bis' + enclose_name_unit(arms[0]))
        return normalize_enclosing_marks(f'{lead} {link} {words}')
    return ''


# Acids and anhydrides that are senior to a diester, and other esters of the same acids.
_SENIOR = ('[P,As,Sb;!R](=[O,S,N])[O,S,N]', '[SX4](=[OX1])(=[OX1])[O,N,#6]', '[CX3](=[OX1])[OX2H1,OX1-]', '[B,Si,Ge][O,S]')


def _ends(mol, row, far, other):
    """((organyl atom, oxygen), (atom of the central group, oxygen, acid centre)) of one diester, or None."""
    from .class_followups import _side

    sides = [(row[0], row[1]), (row[far + 1], row[far])]
    inner = [side for side in sides if other[2] in _side(mol, *side)]
    if len(inner) != 1 or any(row[2] in _side(mol, *side) for side in sides):
        return None
    outer = next(side for side in sides if side != inner[0])
    return outer, (*inner[0], row[2])


def _central(mol, Chem, ends, equal_arms=False):
    """The bivalent prefix of the central group where its two places are equal, or ''."""
    from .class_followups import _side
    from .modified_acid_prefixes import _named
    from .polyester_names import EsterSite
    from .polyol_ester_words import _multivalent_text, _organyl_acid, with_lost_centres

    unit = _organyl_acid(mol, Chem, [EsterSite(centre, oxygen, root) for root, oxygen, centre in ends])
    if unit is None or ends[1][2] not in _side(mol, ends[0][0], ends[0][1]):
        return ''
    ranks = Chem.CanonicalRankAtoms(unit, breakTies=False, includeChirality=False)
    acids = [a.GetIdx() for a in unit.GetAtoms() if a.GetAtomicNum() == 16 and a.GetDegree() == 4
             and sum(n.GetAtomicNum() == 8 for n in a.GetNeighbors()) == 3]
    if len(acids) != 2 or ranks[acids[0]] != ranks[acids[1]]:
        return ''
    if any(int(a.GetChiralTag()) for a in unit.GetAtoms()):
        # In a meso unit the two places are mirror images: a name without locants would not tell the arms apart.
        ranks = Chem.CanonicalRankAtoms(unit, breakTies=False, includeChirality=True)
        if ranks[acids[0]] != ranks[acids[1]] and not equal_arms:
            return ''
    name = _named(Chem.MolToSmiles(unit))
    prefix, locants = _multivalent_text(name, 2)
    # P-91.3, P-93.1.1: a centre that only the unlike arms make has its descriptor in the central group.
    return with_lost_centres(mol, Chem, unit, name, prefix, [end[0] for end in ends], locants) if prefix else ''


def phane_arm_name(mol, Chem, name):
    """P-46.1.2: the longest chain bears a prefix that holds a phane, also where no writer maps the phane, or ''."""
    from .branch_rules import collect_subtree
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _exchanged_name

    if not re.search(r'phane-[\d,^]+-[a-z]*yl|phane-[\d^]+-(?:carbox|sulfon)amido', name) or ' ' in name.removesuffix(' acid'):
        return ''
    if mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetFormalCharge() for a in mol.GetAtoms()):
        return ''
    cuts = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondTypeAsDouble() != 1:
            continue
        for host, end in ((bond.GetBeginAtom(), bond.GetEndAtom()), (bond.GetEndAtom(), bond.GetBeginAtom())):
            if host.GetAtomicNum() == 6 and end.GetAtomicNum() == 7 and not host.IsInRing():
                branch = set(collect_subtree(mol, end.GetIdx(), host.GetIdx()))
                if sum(any(i in ring for i in branch) for ring in mol.GetRingInfo().AtomRings()) >= 4:
                    cuts.append((len(branch), host.GetIdx(), end.GetIdx()))
    if len(cuts) != 1:
        return ''
    new = normalize_enclosing_marks(_exchanged_name(mol, Chem, [cuts[0][1:]], []))
    return new if 'phane' in new and new.rpartition('-')[2] == name.rpartition('-')[2] and new != name else ''
