"""P-59.1.9 and P-61: atoms of groups that are cited only as prefixes.

Nitro, nitroso, nitrooxy, azido, diazo, isocyano, cyanato, isocyanato and sulfonyl
groups on carbon never give the suffix, so that a hydrazine or an imine beside
them stays the senior class.
"""
from __future__ import annotations

from functools import lru_cache

_GROUPS = (
    '[#6][$([NX3+](=[OX1])[OX1-])](=O)[O-]', '[#6][OX2;!R][NX3+](=[OX1])[OX1-]', '[#6][NX2]=[OX1]',
    '[#6][NX2]=[NX2+]=[NX1-]', '[#6]=[NX2+]=[NX1-]', '[#6][NX2+]#[CX1-]',
    '[#6][NX2]=[CX2]=[O,S,Se;X1]', '[#6][OX2,SX2][CX2]#[NX1]',
    '[#6][SX4;!R](=[OX1])(=[OX1])[#6]', '[#6][SX3;!R](=[OX1])[#6]',
)


@lru_cache(maxsize=1)
def _queries():
    from rdkit import Chem
    return tuple(Chem.MolFromSmarts(s) for s in _GROUPS)


def nitro_charge(atom):
    """An atom of a nitro group on carbon, whose formal charges are only spelling."""
    nitrogen = atom if atom.GetAtomicNum() == 7 else next(iter(atom.GetNeighbors()), None)
    if nitrogen is None or nitrogen.GetAtomicNum() != 7 or nitrogen.GetFormalCharge() != 1:
        return False
    around = sorted((n.GetAtomicNum(), n.GetFormalCharge(), n.GetDegree() == 1) for n in nitrogen.GetNeighbors())
    return len(around) == 3 and around[0][:2] == (6, 0) and around[1:] == [(8, -1, True), (8, 0, True)]


def diazo_atom(atom):
    """An atom of the group =N(+)=N(-) on carbon."""
    centre = atom if atom.GetFormalCharge() == 1 else next(iter(atom.GetNeighbors()), None)
    if centre is None or centre.GetAtomicNum() != 7 or centre.GetFormalCharge() != 1 or centre.GetDegree() != 2:
        return False
    around = sorted((n.GetAtomicNum(), n.GetFormalCharge(), centre.GetOwningMol().GetBondBetweenAtoms(
        n.GetIdx(), centre.GetIdx()).GetBondTypeAsDouble()) for n in centre.GetNeighbors())
    return around == [(6, 0, 2), (7, -1, 2)]


def azido_or_diazo_atom(atom):
    """An atom of an azido or diazo group on carbon, which are always prefixes (P-61.7, P-61.4)."""
    if atom.GetAtomicNum() != 7 or atom.IsInRing():
        return False
    if diazo_atom(atom):
        return True
    row = [atom, *atom.GetNeighbors()]
    centre = next((a for a in row if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1 and a.GetDegree() == 2), None)
    if centre is None:
        return False
    outer = next((n for n in centre.GetNeighbors() if n.GetFormalCharge() == -1 and n.GetDegree() == 1), None)
    inner = next((n for n in centre.GetNeighbors() if not n.GetFormalCharge() and n.GetDegree() == 2), None)
    return (outer is not None and inner is not None and outer.GetAtomicNum() == inner.GetAtomicNum() == 7
            and all(n.GetAtomicNum() == 6 for n in inner.GetNeighbors() if n.GetIdx() != centre.GetIdx()))


def prefix_only_atoms(mol):
    """Atoms of such groups, the carbon atoms that carry them left out."""
    found = set()
    for number, query in enumerate(_queries()):
        for row in mol.GetSubstructMatches(query):
            found.update(row[1:-1] if number > 7 else row[1:])
            if number > 7:
                found.update(n.GetIdx() for n in mol.GetAtomWithIdx(row[1]).GetNeighbors() if n.GetAtomicNum() == 8)
    return found


def hydrazine_unit_atoms(mol):
    """N of acyclic C=N-N, N-N and N=N units with ordinary organyl ligands, when a ring holds nitrogen.

    P-41, class 21, and P-44.1.2.2: the nitrogen ring is senior to hydrazine and diazene.
    """
    if not any(a.GetAtomicNum() == 7 and a.IsInRing() for a in mol.GetAtoms()):
        return set()
    from rdkit import Chem

    found = set()
    for bond in mol.GetBonds():
        ends = bond.GetBeginAtom(), bond.GetEndAtom()
        if bond.IsInRing() or any(a.GetAtomicNum() != 7 or a.IsInRing() or a.GetFormalCharge() for a in ends):
            continue
        near = [n for a in ends for n in a.GetNeighbors() if n.GetIdx() not in {e.GetIdx() for e in ends}]
        if all(n.GetAtomicNum() == 6 and not any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetAtomicNum() in (8, 16, 34, 52)
                or b.GetBondType() != Chem.BondType.AROMATIC and b.GetOtherAtom(n).GetAtomicNum() != 6
                and b.GetOtherAtom(n).GetIdx() not in {e.GetIdx() for e in ends} for b in n.GetBonds())
               for n in near):
            found |= {a.GetIdx() for a in ends}
    return found
