"""Esters of two like carbamic or imidic acids that are joined through nitrogen.

P-51.3.1 and P-65.6.3.3.2.2.1: identical acids on a symmetrical multivalent
group are multiplied, and every organyl group is cited in front of the name:
butyl methyl N,N'-sulfanediylbis(N-methylcarbamate). A carbamic acid is a
carbonic acid (class 7b) and ranks after the imidic acids, which are suffix
acids (class 7a, P-42.1); that ester is senior where both are present.
"""
from __future__ import annotations

from dataclasses import dataclass

from .formatting import enclose_name_unit, format_prefixes
from .naming_methods import MethodDecision

RULE = 'P-51.3.1/P-65.6.3.3.2.2.1'
_ORGANYL = '[#6;!$([#6]=[O,S,Se,N])]'
_CARBAMATE = f'[NX3;!R;+0][CX3;!R](=[OX1])[OX2;!R]{_ORGANYL}'
_IMIDATE = f'[NX2;!R;+0]=[CX3;!R;$([CX3][#6])]([OX2,SX2;!R]{_ORGANYL})'


@dataclass(frozen=True, slots=True)
class _Unit:
    nitrogen: int
    carbon: int
    chalcogen: int
    root: int
    onward: int            # first atom of the joining group
    arms: tuple            # other groups on nitrogen


def _units(mol, Chem):
    """(the two units, 'carbamate' or 'imidate'), or (None, '')."""
    from .branch_rules import collect_subtree
    from .class_followups import _matches

    rows, kind = [(n, c, o, r) for n, c, o, r in _matches(mol, _IMIDATE)], 'imidate'
    if not rows:
        rows, kind = [(n, c, o, r) for n, c, _x, o, r in _matches(mol, _CARBAMATE)], 'carbamate'
    if len(rows) != 2 or len({row[1] for row in rows}) != 2:
        return None, ''
    units = []
    for row, other in zip(rows, rows[::-1]):
        ligands = [n.GetIdx() for n in mol.GetAtomWithIdx(row[0]).GetNeighbors() if n.GetIdx() != row[1]]
        ways = [i for i in ligands if other[0] in collect_subtree(mol, i, row[0])]
        if len(ways) != 1 or ways[0] == other[0]:
            return None, ''
        units.append(_Unit(*row, ways[0], tuple(i for i in ligands if i != ways[0])))
    return units, kind


def _linker(mol, Chem, units):
    """The multivalent group between the two nitrogen atoms."""
    from .carbonic_amide_multiples import _linker as urea_linker
    from .multiplicative_units import joining_unit

    first, last = (u.onward for u in units)
    cuts = [(u.nitrogen, u.onward) for u in units]
    if first != last:
        text = joining_unit(mol, Chem, cuts)
    else:
        atom = mol.GetAtomWithIdx(first)
        plain = atom.GetDegree() == 2
        text = ({16: 'sulfanediyl', 34: 'selanediyl', 6: 'methylene'}.get(atom.GetAtomicNum(), '') if plain
                and atom.GetTotalValence() - atom.GetTotalNumHs() == 2 else '')
    if text:
        return text if text.isalpha() else enclose_name_unit(text)
    return urea_linker(mol, Chem, cuts) if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in (first, last)) else ''


def _acid(mol, Chem, unit):
    """The name of the anion of one imidic acid without its N substituent, and its atoms."""
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .branch_rules import collect_subtree
    from .polyol_ester_words import acid_anion

    gone = set(collect_subtree(mol, unit.onward, unit.nitrogen)) | set(collect_subtree(mol, unit.root, unit.chalcogen))
    if unit.carbon in gone:
        return ''
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    for i in (unit.nitrogen, unit.chalcogen):
        copy.GetAtomWithIdx(i).SetNoImplicit(False)
    copy.GetBondBetweenAtoms(unit.nitrogen, unit.carbon).SetStereo(Chem.BondStereo.STEREONONE)
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    acid = with_original_descriptors(mol, acid, Chem)
    return acid_anion(Chem.MolToSmiles(acid)) if acid is not None else ''


def _symmetrical(mol, Chem, units):
    """Whether the two nitrogen atoms are equivalent when the organyl groups are left out."""
    from .branch_rules import collect_subtree

    copy = Chem.RWMol(mol)
    for unit in units:
        copy.GetAtomWithIdx(unit.nitrogen).SetIntProp('_unit', 1)
        copy.GetAtomWithIdx(unit.chalcogen).SetNoImplicit(False)
    for i in sorted({i for u in units for i in collect_subtree(mol, u.root, u.chalcogen)}, reverse=True):
        copy.RemoveAtom(i)
    if Chem.SanitizeMol(copy, catchErrors=True):
        return False
    ranks = list(Chem.CanonicalRankAtoms(copy, breakTies=False))
    return len({ranks[a.GetIdx()] for a in copy.GetAtoms() if a.HasProp('_unit')}) == 1


def _configured(mol, units):
    """Configuration outside the organyl groups and the C=N bonds of the units."""
    from .branch_rules import collect_subtree

    free = {i for u in units for i in collect_subtree(mol, u.root, u.chalcogen)}
    double = {frozenset((u.nitrogen, u.carbon)) for u in units}
    return any(int(a.GetChiralTag()) for a in mol.GetAtoms() if a.GetIdx() not in free) or any(
        int(b.GetStereo()) > 1 for b in mol.GetBonds() if b.GetBeginAtomIdx() not in free
        and frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) not in double)


def _descriptors(mol, Chem, units):
    """(1E,1'E)- of two C=N bonds of like configuration, '' without any, or None."""
    from .stereochemistry import assigned_bond_stereochemistry

    found = {frozenset((a, b)): d for a, b, d in assigned_bond_stereochemistry(mol, Chem)}
    labels = [found.get(frozenset((u.nitrogen, u.carbon)), '') for u in units]
    if labels == ['', '']:
        return ''
    return f"(1{labels[0]},1'{labels[1]})-" if labels[0] == labels[1] else None


def multiplied_ester_decision(mol, Chem):
    """Diesters of two like acids joined through their nitrogen atoms."""
    from .modified_acid_names import _competes, _nitro_only
    from .polyester_names import _organyl_words
    from .polyol_ester_words import acylated_oximes, junior_esters
    from .senior_inorganic_esters import _arm

    if (mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()) or not _nitro_only(mol)):
        return None
    units, kind = _units(mol, Chem)
    if units is None or _configured(mol, units):
        return None
    owned = {i for u in units for i in (u.nitrogen, u.carbon, u.chalcogen)} | {
        n.GetIdx() for u in units for n in mol.GetAtomWithIdx(u.carbon).GetNeighbors() if n.GetAtomicNum() == 8}
    if kind == 'imidate':
        owned |= junior_esters(mol) | acylated_oximes(mol)
    if _competes(mol, (), owned, 1):
        return None
    linker = _linker(mol, Chem, units)
    organyls = [_arm(mol, Chem, u.root, u.chalcogen) for u in units]
    if not linker or not all(organyls) or len(set(organyls)) > 1 and not _symmetrical(mol, Chem, units):
        return None
    head = ''
    if kind == 'carbamate':
        arms = {tuple(sorted(_arm(mol, Chem, i, u.nitrogen) for i in u.arms)) for u in units}
        if len(arms) != 1 or not all(texts := arms.pop()):
            return None
        prefix = format_prefixes([('N', text) for text in texts], hierarchical_enclosures=True) if texts else ''
        tail = f'bis({prefix}carbamate)' if prefix else 'dicarbamate'
    else:
        head, acids = _descriptors(mol, Chem, units), {_acid(mol, Chem, u) for u in units}
        if head is None or len(acids) != 1 or not (acid := acids.pop()):
            return None
        tail = f"{'di' if acid.isalpha() else 'bis'}({acid})"
    words = _organyl_words(organyls)
    if not words:
        return None
    from .prefix_presentation import normalize_enclosing_marks
    name = normalize_enclosing_marks(' '.join([*words, f"{head}N,N'-{linker}{tail}"]))
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(u.carbon for u in units), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
