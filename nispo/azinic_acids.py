"""aci-Nitro compounds: azinic acids, their anions and esters, and the prefixes of these groups (P-61.5.3, P-67.1.6).

A group =N(O)OH on carbon is azinic acid with a ylidene prefix. The class ranks
after the suffix acids and before anhydrides, esters and all junior classes
(P-41, 7c); beside a senior class it is the prefix hydroxy(oxo)-lambda5-azanylidene.
"""
from __future__ import annotations

import re

from rdkit.Chem import BondStereo

_ANION, _ACID, _ESTER = 4, 7, 9        # P-41
_SENIOR_ANION = '[OX1-,SX1-][$(C([#6])=[O,S,Se]),$([S,P,As,Se]=[O,S,Se])]'
_SENIOR_ACID = '[OX2H1,SX2H1][C,S;$(*=[O,S,Se,N])]'
_SENIOR_ESTER = '[#6][CX3](=[OX1])[OX2;!R][#6]'
_ANHYDRIDE = '[CX3](=[OX1])[OX2][CX3](=[OX1])'


def _sites(mol):
    """[(class, nitrogen, carbon, oxide, oxygen)] of the acyclic groups C=N(+)(O-)O-, -OH and -OR."""
    rows = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 7 or atom.GetFormalCharge() != 1 or atom.GetDegree() != 3 or atom.IsInRing():
            continue
        carbon = [b.GetOtherAtom(atom) for b in atom.GetBonds() if b.GetBondTypeAsDouble() == 2]
        oxygen = [b.GetOtherAtom(atom) for b in atom.GetBonds() if b.GetBondTypeAsDouble() == 1]
        if len(carbon) != 1 or carbon[0].GetAtomicNum() != 6 or carbon[0].GetFormalCharge() or any(
                n.GetAtomicNum() != 8 for n in oxygen):
            continue
        oxygen.sort(key=lambda n: (n.GetFormalCharge(), n.GetIdx()))
        if oxygen[0].GetFormalCharge() != -1:
            continue
        other = oxygen[1]
        kind = (_ANION if other.GetFormalCharge() == -1 else _ACID if other.GetDegree() == 1 else
                _ESTER if all(n.GetAtomicNum() in (6, 7) for n in other.GetNeighbors()) else None)
        if kind is not None:
            rows.append((kind, atom.GetIdx(), carbon[0].GetIdx(), oxygen[0].GetIdx(), other.GetIdx()))
    return rows


def _best_class(mol, sites):
    """The class of P-41 of the groups beside ``sites``: 4 to 9, or 10 for every junior class; None if unknown."""
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches

    own = {i for _kind, nitrogen, _carbon, *oxygen in sites for i in (nitrogen, *oxygen)}
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge() and a.GetIdx() not in own | _nitro_charges(mol)]
    negative = {a.GetIdx() for a in charged if a.GetFormalCharge() < 0}
    if negative:
        known = {atoms[0] for atoms in _matches(mol, _SENIOR_ANION)}
        return _ANION if negative <= known else None
    if charged:
        return 6
    if any(atoms[0] not in own for atoms in _matches(mol, _SENIOR_ACID)):
        return _ACID
    if _matches(mol, _ANHYDRIDE):
        return 8
    return _ESTER if _matches(mol, _SENIOR_ESTER) else 10


def _prefix(mol, Chem, site):
    """P-67.1.4.1.1.6: the prefix of the group, or ''."""
    from .branch_rules import collect_subtree
    from .formatting import format_prefixes
    from .senior_inorganic_esters import _arm

    kind, nitrogen, _carbon, _oxide, oxygen = site
    if kind != _ESTER:
        word = 'hydroxy' if kind == _ACID else 'oxido'
        return f'{word}(oxo)-lambda5-azanylidene', {oxygen}
    text = _arm(mol, Chem, oxygen, nitrogen)
    rows = [('', text), ('', 'oxo')]
    return (format_prefixes(rows, omit_locants=True, separate_unlocanted=True) + '-lambda5-azanylidene' if text else '',
            set(collect_subtree(mol, oxygen, nitrogen)))


def _configured(mol, sites):
    """The sites whose C=N bond has a specified configuration."""
    return [site for site in sites if mol.GetBondBetweenAtoms(site[1], site[2]).GetStereo() not in (
        BondStereo.STEREONONE, BondStereo.STEREOANY)]


def _with_descriptor(name, prefix, label):
    """P-93.4.2.1: ``name`` with E or Z at the locant of its one ``prefix``, or ''."""
    unit = f'[{prefix}]'
    if name.count(unit) != 1:
        return ''
    at, depth, start = name.index(unit), 0, 0
    for i in range(at - 1, -1, -1):
        depth += (name[i] in ')]}') - (name[i] in '([{')
        if depth < 0:
            start = i + 1
            break
    before, rest = name[start:at], name[at + len(unit):]
    locant = re.search(r'(\d+)-$', before)
    if locant is None:
        if before or not re.match(r'acet(?:ic acid|am)', rest):
            return ''
        before = '2-'       # P-31.1.4.2.4: a locant that a descriptor needs is cited
    descriptor = (locant[1] if locant else '2') + label
    stereo = re.match(r'\(((?:\d+[RSrsEZ],?)+)\)-', before)
    if stereo:
        rows = sorted([*stereo[1].split(','), descriptor], key=lambda row: int(row[:-1]))
        before = f'({",".join(rows)})-' + before[stereo.end():]
    else:
        before = f'({descriptor})-' + before
    return name[:start] + before + unit + rest


def _on_senior_class(mol, Chem, sites):
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _exchanged_name
    from .stereochemistry import _indexed_bond_stereochemistry

    configured, label = _configured(mol, sites), ''
    if configured:
        if len(sites) != 1:
            return ''
        double = {sites[0][1], sites[0][2]}
        label = next((e for a, b, e in _indexed_bond_stereochemistry(mol, Chem) if {a, b} == double), '')
        if not label:
            return ''
        mol = Chem.Mol(mol)
        mol.GetBondBetweenAtoms(*double).SetStereo(BondStereo.STEREONONE)
    rows = []
    for site in sites:
        text, members = _prefix(mol, Chem, site)
        if not text:
            return ''
        rows.append((site[1], (site[3], *sorted(members)), text))
    text = _exchanged_name(mol, Chem, [], rows)
    if text and label:
        text = _with_descriptor(normalize_enclosing_marks(text), rows[0][2], label)
    return normalize_enclosing_marks(text) if text else ''


def _bare_linker(mol, Chem, sites):
    """P-51.3.1: the '...diylidene' between two azinic groups that are all of the molecule beside it, or ''."""
    from .constants import ROOTS

    inside = {i for _kind, *row in sites for i in row if i not in {site[2] for site in sites}}
    chain, previous = [sites[0][2]], None
    while True:
        onward = [n.GetIdx() for n in mol.GetAtomWithIdx(chain[-1]).GetNeighbors()
                  if n.GetIdx() not in inside and n.GetIdx() != previous]
        if len(onward) != 1:
            break
        previous = chain[-1]
        if onward[0] in chain:
            return ''
        chain.append(onward[0])
    if chain[-1] != sites[1][2] or len(chain) + len(inside) != mol.GetNumAtoms() or len(chain) not in ROOTS or any(
            mol.GetAtomWithIdx(i).GetAtomicNum() != 6 or mol.GetAtomWithIdx(i).IsInRing() for i in chain) or any(
            mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() != 1 for a, b in zip(chain, chain[1:])):
        return ''
    return f'{ROOTS[len(chain)]}ane-1,{len(chain)}-diylidene' if len(chain) > 1 else ''


def _cation_arms(mol, Chem, site):
    """P-74.1.3: [(host, root, prefix)] of the cationic groups beside the anion of an azinic acid."""
    from .anion_parent_repairs import _Anion, _cation_cuts
    from .senior_inorganic_esters import _arm

    if sum(a.GetFormalCharge() > 0 for a in mol.GetAtoms()) < 2:
        return []
    found = _cation_cuts(_without_site(mol, Chem, site), Chem, [_Anion(0, 1, (site[2], site[1]), '')])
    if found is None or found[1]:
        return [(None, None, '')]
    return [(host, root, _arm(mol, Chem, root, host)) for host, root in found[0]]


def _without_site(mol, Chem, site):
    """The molecule with the azinic group written without its own charges."""
    copy = Chem.Mol(mol)
    for i in site[1:]:
        copy.GetAtomWithIdx(i).SetFormalCharge(0)
    return copy


def _as_parent(mol, Chem, sites):
    """P-67.1.6: azinic acid, azinate or the ester with its ylidene prefix, or ''."""
    from .branch_rules import collect_subtree
    from .formatting import _prefix_needs_parentheses, enclose_name_unit
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_frames import branch_prefix
    from .senior_inorganic_esters import _arm

    kind = sites[0][0]
    cations = _cation_arms(mol, Chem, sites[0]) if kind == _ANION and len(sites) == 1 else []
    if cations:
        from .anion_parent_repairs import exchanged_name

        return normalize_enclosing_marks(exchanged_name(mol, Chem, cations)) if all(row[2] for row in cations) else ''
    if len(sites) == 2:
        link = _bare_linker(mol, Chem, sites) if kind != _ESTER else ''
        return f'{link}bis({"azinate" if kind == _ANION else "azinic acid"})' if link else ''
    _kind, nitrogen, carbon, _oxide, oxygen = sites[0]
    members = set(collect_subtree(mol, carbon, nitrogen))
    if nitrogen in members:
        return ''
    text, atoms = branch_prefix(mol, Chem, carbon, nitrogen)
    if not text or set(atoms) != members or not text.endswith('ylidene') or ' ' in text:
        return ''
    unit = enclose_name_unit(text) if _prefix_needs_parentheses(text) else text
    if kind != _ESTER:
        return normalize_enclosing_marks(unit + ('azinate' if kind == _ANION else 'azinic acid'))
    root = next(n.GetIdx() for n in mol.GetAtomWithIdx(oxygen).GetNeighbors() if n.GetIdx() != nitrogen)
    organyl = _arm(mol, Chem, root, oxygen)
    if not organyl or not organyl.rstrip(')]}').endswith('yl') or ' ' in organyl:
        return ''
    return normalize_enclosing_marks(f'{organyl} {unit}azinate')


def azinic_name(mol, Chem, name):
    """The name of an aci-nitro compound when ``name`` does not cite the group as P-67.1.6 does, or ''."""
    if 'azinic acid' in name or 'azinate' in name or '(oxo)-lambda5-azanylidene' in name:
        return ''
    sites = _sites(mol)
    if (not sites or mol.GetNumHeavyAtoms() > 120 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    beside, best = _best_class(mol, sites), min(site[0] for site in sites)
    if beside is None:
        return ''
    seniors = [site for site in sites if site[0] == best]
    if beside <= best:
        return _on_senior_class(mol, Chem, sites)
    if _configured(mol, sites):
        return ''
    return _as_parent(mol, Chem, seniors) if len(seniors) == len(sites) else ''
