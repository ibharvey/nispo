"""Two or more like carbonic or carbamic esters on one linking group.

P-65.6.3.3.3.1 and P-65.6.3.3.4.1: the anion is multiplied behind the group that
joins the acids, and the other organyl groups come first: dimethyl
ethane-1,2-diyl bis(carbonate), S,S'-(propane-1,3-diyl) dicarbamothioate.
'Dicarbonate' is the anion of dicarbonic acid (P-65.2.3), so 'bis' is used there.
Carbonic acids (class 7b) rank before the acids of phosphorus and sulfur.
"""
from __future__ import annotations

from .constants import MULT
from .formatting import enclose_name_unit, format_prefixes
from .naming_methods import MethodDecision
from .noncarbon_acids import Declined, Ligand, order

RULE = 'P-65.6.3.3.3.1/P-65.6.3.3.4.1'
_SYMBOLS = {8: 'O', 16: 'S'}


def _centre(mol, atom):
    """The ester and amide ligands of an acyclic carbonic acid carbon atom, or None."""
    from .noncarbon_acids import Centre

    if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3 or atom.GetFormalCharge():
        return None
    out = Centre(atom.GetIdx())
    for near in atom.GetNeighbors():
        idx, number = near.GetIdx(), near.GetAtomicNum()
        rest = [n for n in near.GetNeighbors() if n.GetIdx() != atom.GetIdx()]
        double = order(mol, idx, atom.GetIdx()) == 2
        if near.GetFormalCharge() or near.IsInRing() or number not in (7, 8, 16):
            return None
        if double and number != 7 and not rest:
            out.ligands.append(Ligand('oxo', '', frozenset({idx}), (_SYMBOLS[number],), (), True))
        elif double and not rest and near.GetTotalNumHs() == 1:
            out.ligands.append(Ligand('imido', '', frozenset({idx}), (), (), True))
        elif double or any(order(mol, idx, n.GetIdx()) != 1 for n in rest):
            return None
        elif number == 7:
            out.ligands.append(Ligand('amide', '', frozenset({idx}), (), tuple((n.GetIdx(), idx) for n in rest)))
        elif len(rest) == 1 and rest[0].GetAtomicNum() == 6 and not any(
                order(mol, rest[0].GetIdx(), n.GetIdx()) == 2 and n.GetAtomicNum() != 6
                for n in rest[0].GetNeighbors()):
            out.ligands.append(Ligand('ester', '', frozenset({idx}), (_SYMBOLS[number],), ((rest[0].GetIdx(), idx),)))
        else:
            return None
    amide = out.of('amide')
    if len(out.of('oxo', 'imido')) != 1 or len(amide) > 1:
        return None
    if out.of('imido') and not (amide and not amide[0].cuts):
        return None                     # carbamimidic acid with two kinds of nitrogen locants
    return out


def _anion(mol, Chem, centre):
    """(prefixes, anion) of one carbonic or carbamic acid."""
    from .senior_inorganic_esters import _arm

    sulfur = sum(row.chalcogens == ('S',) for row in centre.of('oxo', 'ester'))
    amide = centre.of('amide')
    ending = ('o' + MULT.get(sulfur, '') if sulfur > 1 else 'o' if sulfur else '') + ('thioate' if sulfur else 'ate')
    if not amide:
        return '', 'carbon' + ending
    arms = [_arm(mol, Chem, root, host) for root, host in amide[0].cuts]
    if not all(arms):
        raise Declined
    prefix = format_prefixes([('', text) for text in arms], omit_locants=True, hierarchical_enclosures=True,
                             separate_unlocanted=True) if arms else ''
    return prefix, ('carbamimid' if centre.of('imido') else 'carbam') + ending


def _name(mol, Chem, centres):
    from .heteroatom_prefixes import enclosed
    from .multiplicative_units import before_the_anion
    from .multiplied_noncarbon_esters import BIS, joint_of, linker_text, organyl_words
    from .senior_inorganic_esters import _arm

    atoms = {centre.atom for centre in centres}
    joints = [joint_of(mol, centre, atoms - {centre.atom}) for centre in centres]
    if None in joints or any(row[0].kind != 'ester' for row in joints) or len(
            {row[0].chalcogens for row in joints}) != 1:
        return ''
    rows = [(k, row.chalcogens[0], _arm(mol, Chem, *row.cuts[0]))
            for k, (centre, joint) in enumerate(zip(centres, joints)) for row in centre.of('ester') if row is not joint[0]]
    anions = {_anion(mol, Chem, centre) for centre in centres}
    units = {tuple(sorted(row[1:] for row in rows if row[0] == k)) for k in range(len(centres))}
    if len(anions) != 1 or len(units) != 1 or not all(text for *_place, text in rows):
        return ''
    text = before_the_anion(linker_text(mol, Chem, joints))
    if not text:
        return ''
    (prefix, anion), = anions
    uniform = len({c for row in centres[0].of('oxo', 'ester') for c in row.chalcogens}) == 1
    words, count = organyl_words(rows, uniform), len(centres)
    if not uniform:
        places = ','.join(joints[0][0].chalcogens[0] + "'" * k for k in range(count))
        text = f'{places}-{text if text.isalpha() else enclosed(text)}'
    simple = not prefix and anion.startswith('carbam')
    words += [text, MULT[count] + anion if simple else BIS[count] + enclose_name_unit(prefix + anion)]
    return ' '.join(words)


def multiplied_carbonic_ester_decision(mol, Chem):
    """The ester of all carbonic acids of the molecule when these are alike, or None."""
    from .modified_acid_names import _competes, _nitro_only
    from .noncarbon_acids import _cites_configuration
    from .polyol_ester_words import junior_esters
    from .prefix_presentation import normalize_enclosing_marks

    if (mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()) or not _nitro_only(mol)):
        return None
    centres = [c for c in (_centre(mol, atom) for atom in mol.GetAtoms()) if c is not None and c.of('ester')]
    if not 2 <= len(centres) <= 6:
        return None
    owned = {c.atom for c in centres} | {i for c in centres for row in c.ligands for i in row.atoms}
    junior = junior_esters(mol)
    if any(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in junior - owned) or _competes(
            mol, (), owned | junior, 1):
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
                          component_roles=(('source-functional-graph', heavy, ()),))


def multiplied_linked_ester_decision(mol, Chem):
    """Like carboxylic esters joined through a phosphorus or silicon unit, as in (R)P(O)(O-CH2-O-CO-R')2."""
    from .branch_rules import collect_subtree
    from .modified_acid_names import _competes, _nitro_only
    from .multiplied_noncarbon_esters import linker_text
    from .noncarbon_acids import _cites_configuration
    from .polyester_names import _multiplied_anion, ester_sites
    from .polyol_ester_words import _acid_smiles, _anion as acid_of, junior_esters
    from .prefix_presentation import normalize_enclosing_marks

    if (mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()) or not _nitro_only(mol)):
        return None
    sites = ester_sites(mol)
    if not sites or not 2 <= len(sites) <= 4 or len({_acid_smiles(mol, Chem, s) for s in sites}) != 1:
        return None
    acids = [set(collect_subtree(mol, s.acyl, s.oxygen)) for s in sites]
    if any(s.root in acid for s in sites for acid in acids):
        return None
    owned = {i for s in sites for i in (s.acyl, s.oxygen)} | {
        n.GetIdx() for s in sites for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 8}
    if _competes(mol, (), owned | junior_esters(mol), 1):
        return None
    path = set().union(*(Chem.GetShortestPath(mol, sites[0].root, s.root) for s in sites[1:]))
    if not any(mol.GetAtomWithIdx(i).GetAtomicNum() in (14, 15, 33) for i in path):
        return None                     # carbon chains and ethers have their own writers
    anion, text = acid_of(mol, Chem, sites[0]), linker_text(mol, Chem, [(None, s.oxygen, s.root) for s in sites])
    end = _multiplied_anion(anion, len(sites)) if anion and text else ''
    name = normalize_enclosing_marks(f'{text} {end}') if end else ''
    if not name or not _cites_configuration(mol, Chem, name):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(s.acyl for s in sites), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
