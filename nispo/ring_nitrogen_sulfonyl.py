"""P-65.3, P-66.1.1 and P-66.3: sulfonyl groups on any ring nitrogen atom.

The ring and its substituents are read from the name of the sulfonic acid on the
same nitrogen atom, 1H-imidazole-1-sulfonic acid. Its amide, hydrazide and acyl
group follow: 1H-imidazole-1-sulfonamide, N-(1H-imidazole-1-sulfonyl)benzamide.
"""
from __future__ import annotations

import re

from .branch_rules import collect_subtree
from .modified_acid_names import _competes, _nitro_only, arm_text, merge_prefixes, order
from .naming_methods import MethodDecision

RULE = 'P-41/P-65.3.2.2.2/P-66.1.1.1.1.3/P-66.3'


def _site(mol):
    """(sulfur, oxygens, ring nitrogen, other ligand) of the only sulfonyl group on ring nitrogen."""
    found = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 16 or atom.IsInRing() or atom.GetDegree() != 4 or atom.GetTotalValence() != 6:
            continue
        oxo = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1
               and order(mol, atom.GetIdx(), n.GetIdx()) == 2]
        rest = [n for n in atom.GetNeighbors() if n not in oxo and n.GetIdx() not in {o.GetIdx() for o in oxo}]
        hosts = [n for n in rest if n.GetAtomicNum() == 7 and n.IsInRing()]
        if len(oxo) == 2 and len(rest) == 2 and hosts:
            other = next(n for n in rest if n.GetIdx() != hosts[0].GetIdx())
            found.append((atom.GetIdx(), {o.GetIdx() for o in oxo}, hosts[0].GetIdx(), other))
    return found[0] if len(found) == 1 else None


def _ring_acid(mol, Chem, sulfur, other):
    """Name of the ring sulfonic acid without its ending, or ''."""
    from .class_followups import _name, _side

    copy = Chem.RWMol(mol)
    copy.AddBond(sulfur, copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    name = _name(copy, Chem, _side(mol, other, sulfur))
    found = re.fullmatch(r"(\S*-\d+[a-z]?['\u2032]*(?:\(\d+[a-z]?H\))?)-sulfonic acid", name)
    return found.group(1) if found else ''


def ring_nitrogen_sulfonyl_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 70 or not _nitro_only(mol) or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetIsotope() or int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    site = _site(mol)
    if site is None:
        return None
    sulfur, oxygens, host, other = site
    side = set(collect_subtree(mol, other.GetIdx(), sulfur))
    if host in side:
        return None
    amide = other.GetAtomicNum() == 7 and not other.IsInRing() and other.GetTotalValence() == 3
    everything = set(range(mol.GetNumAtoms()))
    # The sides are compared for groups of a class equal or senior to a sulfonamide (P-41).
    # Ureas and guanidines are junior to it: N-carbamoylbenzenesulfonamide (P-66.1.6.1.1.4).
    carbonic = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and a.GetDegree() == 3
                and sum(n.GetAtomicNum() == 7 and not n.IsInRing() and order(mol, a.GetIdx(), n.GetIdx()) == 1
                        for n in a.GetNeighbors()) == 2}
    ring_senior = _competes(mol, (), side | oxygens | carbonic | {sulfur}, 2)
    side_senior = _competes(mol, (), (everything - side) | carbonic, 2)
    if not amide:
        name = '' if ring_senior or side_senior else _hydride(mol, Chem, sulfur, host, other, side)
    elif ring_senior:
        name = '' if side_senior else _marked(mol, Chem, host, sulfur)
    else:
        ring = _ring_acid(mol, Chem, sulfur, other.GetIdx())
        if not ring:
            return None
        name = (_marked(mol, Chem, other.GetIdx(), sulfur, ring + '-sulfonyl') if side_senior
                else _suffix(mol, Chem, sulfur, other, ring))
    if not name:
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset({sulfur}), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _suffix(mol, Chem, sulfur, nitrogen, ring):
    ligands = [n for n in nitrogen.GetNeighbors() if n.GetIdx() != sulfur]
    if (len(ligands) == 1 and ligands[0].GetAtomicNum() == 7 and ligands[0].GetDegree() == 1
            and ligands[0].GetTotalNumHs() == 2):
        return ring + '-sulfonohydrazide'
    rows = []
    for ligand in ligands:
        if ligand.GetAtomicNum() != 6 or order(mol, nitrogen.GetIdx(), ligand.GetIdx()) != 1:
            return ''
        text = arm_text(mol, Chem, ligand.GetIdx(), nitrogen.GetIdx())
        if not text or ' ' in text:
            return ''
        rows.append(('N', text))
    return merge_prefixes(ring + '-sulfonamide', rows)


def _marked(mol, Chem, host, root, text=''):
    """The name of the rest of the molecule with the branch at ``root`` cited as ``text``."""
    from .class_followups import _bond, _name, _side, exchange

    text = text or arm_text(mol, Chem, root, host)
    if not text or ' ' in text or any(a.GetAtomicNum() == 35 for a in mol.GetAtoms()):
        return ''
    copy = Chem.RWMol(mol)
    _bond(copy, _bond(copy, host, 6, Chem.BondType.SINGLE), 35, Chem.BondType.SINGLE)
    name = _name(copy, Chem, _side(mol, root, host))
    return exchange(name, {'bromomethyl': text}) if name.count('bromomethyl') == 1 else ''


def _hydride(mol, Chem, sulfur, host, other, side):
    """P-44.1.2/P-44.2: without a suffix group the senior ring is the parent."""
    if other.GetAtomicNum() == 6:
        if all(mol.GetAtomWithIdx(i).GetAtomicNum() in {6, 9, 17, 53} for i in side):
            return _marked(mol, Chem, host, sulfur)
        senior = _senior_ring_alone(mol, (host, other.GetIdx()), sulfur)
        if senior is not None:
            return _marked(mol, Chem, senior, sulfur)
        core = {i for ring in mol.GetRingInfo().AtomRings() if host in ring for i in ring}
        if any(a.GetAtomicNum() not in {6, 9, 17, 53} for a in mol.GetAtoms()
               if a.GetIdx() not in side | core | {sulfur} and a.GetDegree() > 1 or a.GetAtomicNum() == 7
               and a.GetIdx() not in side | core):
            return ''
        # P-44.1.1: the suffix group stands on the other side.
        name = _marked(mol, Chem, other.GetIdx(), sulfur)
        return name if name.endswith(('aniline', 'amine', 'ol', 'one', 'nitrile')) and not name.endswith('ole') else ''
    rings = mol.GetRingInfo().AtomRings()
    own, far = ([r for r in rings if i in r] for i in (host, other.GetIdx()))
    if other.GetAtomicNum() != 7 or len(rings) != 2 or len(own) != 1 or len(far) != 1 or any(
            mol.GetAtomWithIdx(i).GetAtomicNum() not in {6, 9, 17, 53} for i in range(mol.GetNumAtoms())
            if i not in own[0] and i not in far[0] and i != sulfur and mol.GetAtomWithIdx(i).GetDegree() > 1):
        return ''
    if len(own[0]) == len(far[0]):
        return ''
    return _marked(mol, Chem, host if len(own[0]) > len(far[0]) else other.GetIdx(), sulfur)


def _senior_ring_alone(mol, sites, sulfur):
    """The site in the senior of two ring systems when no group is a suffix (P-44.2.1), or None."""
    from collections import Counter

    from .parent_selection import ring_seniority_key
    from .ring_parents import ring_components

    if any(a.GetAtomicNum() not in {6, 9, 17, 53} for a in mol.GetAtoms()
           if not a.IsInRing() and a.GetIdx() != sulfur and not any(n.GetIdx() == sulfur for n in a.GetNeighbors())):
        return None
    keys = {}
    for atoms, _units in ring_components(mol):
        counts = Counter(mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms)
        bonds = sum(b.IsInRing() and b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms for b in mol.GetBonds())
        keys[atoms] = ring_seniority_key(tuple(sorted(counts.items())), bonds - len(atoms) + 1)
    ranked = sorted((key, i) for i in sites for atoms, key in keys.items() if i in atoms)
    return ranked[0][1] if len(keys) == len(ranked) == 2 and ranked[0][0] < ranked[1][0] else None
