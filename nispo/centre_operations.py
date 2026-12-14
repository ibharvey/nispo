"""Suffix operations on closed-shell names for cations and N radicals (P-71.3, P-73.2).

Two bounded operations, each proven by naming a related neutral structure with
the full engine and then changing only the final operation term:

* P-73.2 "ylium" cations, formed by hydride loss: every charged atom is +1 and
  has one bond fewer than its standard neutral valence. The same graph with a
  radical centre in place of each cationic centre is named (``-yl``, ``-oxyl``,
  ``-aminyl``, ``-diyl``...) and ``ium`` is added to each ``yl`` ending.
* P-71.3.2 radicals on acyclic amine, amide and imine nitrogen: the hydrogen
  lost from the nitrogen is put back, the amine/amide/imine is named, and its
  suffix becomes aminyl, amidyl, iminyl (one hydrogen lost) or aminylidene,
  amidylidene (two lost). Several identical centres take bis(...) forms.

Anything else (mixed charges, radicals elsewhere, onium centres, rings at the
centre, names whose suffix doesn't match every centre) is declined.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

RULE_YLIUM = 'P-73.2.2/P-73.2.3'
RULE_N_RADICAL = 'P-71.3.2'

_NEUTRAL_VALENCE = {5: 3, 6: 4, 7: 3, 8: 2, 14: 4, 15: 3, 16: 2, 32: 4, 33: 3,
                    34: 2, 50: 4, 51: 3, 52: 2, 82: 4}
_MULT = {2: 'bis', 3: 'tris', 4: 'tetrakis'}
_COUNT = {2: 'di', 3: 'tri', 4: 'tetra'}


@dataclass(frozen=True)
class CentreName:
    name: str
    rule: str


def _engine_name(mol):
    """Name a related structure as a fresh molecule, free of the caller's
    cached properties, so it is named exactly as it would be on its own."""
    from rdkit import Chem
    from .api import _name_molecule
    try:
        fresh = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
        if fresh is None or fresh.GetNumAtoms() != mol.GetNumAtoms():
            return ''
        # The related structure is a separate naming task: it gets the same
        # final general-recovery step an outer call would give it.
        from .rule_engine import _GENERAL_DELIVERY_DEPTH
        token = _GENERAL_DELIVERY_DEPTH.set(0)
        try:
            return _name_molecule(fresh) or ''
        finally:
            _GENERAL_DELIVERY_DEPTH.reset(token)
    except Exception:
        return ''


def _plain(mol):
    if mol.GetNumAtoms() > 96 or mol.GetStereoGroups():
        return False
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1 or atom.GetIsotope() or int(atom.GetChiralTag()):
            return False
    return not any(int(b.GetStereo()) for b in mol.GetBonds())


def _ylium(mol, Chem):
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if not charged:
        return None
    centres = []
    for atom in charged:
        neutral = _NEUTRAL_VALENCE.get(atom.GetAtomicNum())
        if (atom.GetFormalCharge() != 1 or neutral is None
                or atom.GetTotalValence() != neutral - 1):
            return None
        centres.append(atom.GetIdx())
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()
           if a.GetIdx() not in centres):
        return None
    working = Chem.RWMol(mol)
    for idx in centres:
        atom = working.GetAtomWithIdx(idx)
        atom.SetFormalCharge(0)
        atom.SetNumRadicalElectrons(1)
        atom.SetNoImplicit(True)
    radical = working.GetMol()
    try:
        Chem.SanitizeMol(radical)
    except Exception:
        return None
    if any(radical.GetAtomWithIdx(i).GetNumRadicalElectrons() != 1 for i in centres):
        return None
    name = _engine_name(radical)
    if not name:
        return None
    if len(centres) == 1:
        if name == 'phenyl':
            # P-73.2.2.1: benzenylium; phenylium is not used.
            return CentreName('benzenylium', RULE_YLIUM)
        if not name.endswith('yl') or name.endswith('diyl') or name.endswith('triyl'):
            return None
        return CentreName(name + 'ium', RULE_YLIUM)
    count = _COUNT.get(len(centres))
    match = re.fullmatch(r'(.*-[\d,]+-)' + (count or '#') + r'yl', name)
    if not match or match.group(1).count(',') != len(centres) - 1:
        return None
    return CentreName(match.group(1) + _MULT[len(centres)] + '(ylium)', RULE_YLIUM)


def _n_class(mol, idx, Chem):
    atom = mol.GetAtomWithIdx(idx)
    bonds = list(atom.GetBonds())
    if any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds):
        if len(bonds) == 1 and bonds[0].GetOtherAtom(atom).GetAtomicNum() == 6:
            return 'imine'
        return None
    if any(b.GetBondType() != Chem.BondType.SINGLE for b in bonds):
        return None
    if any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
        return None
    for neighbour in atom.GetNeighbors():
        for bond in neighbour.GetBonds():
            other = bond.GetOtherAtom(neighbour)
            if bond.GetBondType() == Chem.BondType.DOUBLE and other.GetAtomicNum() != 6:
                if other.GetAtomicNum() == 8 and len(list(atom.GetNeighbors())) == 1:
                    return 'amide'
                return None
    return 'amine'


def _n_radical(mol, Chem):
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    radicals = [a for a in mol.GetAtoms() if a.GetNumRadicalElectrons()]
    if not radicals or any(a.GetAtomicNum() != 7 or a.IsInRing() for a in radicals):
        return None
    lost = {a.GetNumRadicalElectrons() for a in radicals}
    if len(lost) != 1:
        return None
    lost = lost.pop()
    working = Chem.RWMol(mol)
    for atom in radicals:
        a = working.GetAtomWithIdx(atom.GetIdx())
        a.SetNumRadicalElectrons(0)
        a.SetNumExplicitHs(atom.GetTotalNumHs() + lost)
        a.SetNoImplicit(True)
    capped = working.GetMol()
    try:
        Chem.SanitizeMol(capped)
    except Exception:
        return None
    kinds = {_n_class(capped, a.GetIdx(), Chem) for a in radicals}
    if len(kinds) != 1 or None in kinds:
        return None
    kind = kinds.pop()
    if kind == 'imine' and lost != 1:
        return None
    if lost == 2 and any(n.IsInRing() for a in radicals for n in a.GetNeighbors()):
        # Bounded to the acyclic hosts the source shows (butan-2-aminylidene);
        # ring-attached nitrenes keep the azanylidene prefix construction.
        return None
    centres = {a.GetIdx() for a in radicals}
    # Every nitrogen that the closed-shell suffix could cite must be a centre,
    # so the suffix count proves which atoms the operation applies to.
    for atom in capped.GetAtoms():
        if (atom.GetAtomicNum() == 7 and atom.GetIdx() not in centres
                and not atom.IsInRing() and _n_class(capped, atom.GetIdx(), Chem) == kind):
            return None
    name = _engine_name(capped)
    if not name:
        return None
    ending = {'amine': 'amin', 'amide': 'amid', 'imine': 'imin'}[kind]
    term = ending + ('ylidene' if lost == 2 else 'yl')
    k = len(centres)
    if k == 1:
        match = re.fullmatch(r'(.*[a-z\-])(?<!di)(?<!tri)(?<!tetra)' + ending + 'e', name)
        if not match or match.group(1).endswith(('di', 'tri', 'tetra')):
            return None
        return CentreName(match.group(1) + term, RULE_N_RADICAL)
    count = _COUNT.get(k)
    if count is None:
        return None
    match = re.fullmatch(r'(.*?)' + count + r'((?:carbox)?)' + ending + 'e', name)
    if not match or '(' in match.group(1)[-1:]:
        return None
    return CentreName(match.group(1) + _MULT[k] + '(' + match.group(2) + term + ')',
                      RULE_N_RADICAL)


_ACID_TO_ACYL = (
    ('carbothioic O-acid', 'carbothioyl'), ('carboselenoic O-acid', 'carboselenoyl'),
    ('carboximidic acid', 'carboximidoyl'), ('carboxylic acid', 'carbonyl'),
    ('thioic O-acid', 'thioyl'), ('selenoic O-acid', 'selenoyl'),
    ('imidic acid', 'imidoyl'), ('oic acid', 'oyl'),
    ('phosphinic acid', 'phosphinoyl'), ('phosphonic acid', 'phosphonoyl'),
    ('sulfonic acid', 'sulfonyl'), ('sulfinic acid', 'sulfinyl'),
)


def _acid_centre(mol, idx, Chem):
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetAtomicNum() not in (6, 15, 16) or atom.IsInRing():
        return False
    return any(b.GetBondType() == Chem.BondType.DOUBLE
               and b.GetOtherAtom(atom).GetAtomicNum() in (7, 8, 16, 34)
               for b in atom.GetBonds())


def _acyl_radical(mol, Chem):
    """P-71.3.3 / P-65.1.7: acyl radicals from the acid of the same name."""
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    radicals = [a for a in mol.GetAtoms() if a.GetNumRadicalElectrons()]
    if (not radicals or any(a.GetNumRadicalElectrons() != 1 or a.GetTotalNumHs()
                            or not _acid_centre(mol, a.GetIdx(), Chem) for a in radicals)):
        return None
    if len({a.GetAtomicNum() for a in radicals}) != 1:
        return None
    working = Chem.RWMol(mol)
    centres = [a.GetIdx() for a in radicals]
    for idx in centres:
        working.GetAtomWithIdx(idx).SetNumRadicalElectrons(0)
        oxygen = working.AddAtom(Chem.Atom(8))
        working.AddBond(idx, oxygen, Chem.BondType.SINGLE)
    capped = working.GetMol()
    try:
        Chem.SanitizeMol(capped)
    except Exception:
        return None
    element = radicals[0].GetAtomicNum()
    acids = [a.GetIdx() for a in capped.GetAtoms()
             if a.GetAtomicNum() == element and _acid_centre(capped, a.GetIdx(), Chem)
             and any(n.GetAtomicNum() == 8 and n.GetTotalNumHs() == 1 and n.GetDegree() == 1
                     for n in a.GetNeighbors())]
    if sorted(acids) != sorted(centres):
        return None
    name = _engine_name(capped)
    k = len(centres)
    for acid, acyl in _ACID_TO_ACYL:
        if not name.endswith(acid):
            continue
        stem = name[:-len(acid)]
        if k == 1:
            if stem.endswith(('di', 'tri', 'tetra')):
                return None
        else:
            count = _COUNT.get(k)
            if not count or not stem.endswith(count):
                return None
        return CentreName(stem + acyl, 'P-71.3.3/P-65.1.7')
    return None


def centre_operation_name(mol, Chem):
    """Return a :class:`CentreName` for a supported cation or N radical."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or not _plain(mol):
        return None
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return _ylium(mol, Chem)
    return _n_radical(mol, Chem) or _acyl_radical(mol, Chem)
