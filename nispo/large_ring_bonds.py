"""Large rings that are perceived as aromatic, written with the bonds of a phane (P-26.2.1, P-52.2.5.1).

All bonds between an amplificant and the rest of a phane are single bonds. A conjugated large ring
of 4n + 2 electrons can carry aromatic marks on them.
"""
from __future__ import annotations

_SMALL = 8


def with_phane_bonds(mol, components):
    """The same molecule with localized bonds in such large rings, or `mol`; atom indices are kept."""
    if not any(atom.GetIsAromatic() for atom in mol.GetAtoms()):
        return mol
    info = mol.GetRingInfo()
    loose = [bond for bond in mol.GetBonds()
             if bond.GetIsAromatic() and info.MinBondRingSize(bond.GetIdx()) > _SMALL]
    if not loose:
        return mol
    copy = _localized(mol, info, loose)
    if copy is None:
        return mol
    from .phane_frames import cyclic_phanes

    changed = {i for bond in loose for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())}
    if all(cyclic_phanes(copy, atoms) is not None for atoms, _ in components if changed & set(atoms)):
        return copy
    return mol


def _localized(mol, info, loose):
    from rdkit import Chem

    from .ring_frames import _matchings

    inside = {i for bond in mol.GetBonds() if bond.GetIsAromatic() and info.MinBondRingSize(bond.GetIdx()) <= _SMALL
              for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())}
    adjacency = {}
    for bond in loose:
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        for one, two in ((a, b), (b, a)):
            if one not in inside:
                adjacency.setdefault(one, set())
                if two not in inside:
                    adjacency[one].add(two)
    # Atoms of the chain that take part with a double bond; O, S and N-R have none.
    able = {i for i in adjacency if _has_double(mol.GetAtomWithIdx(i))}
    pairs = _matchings(frozenset(able), {i: adjacency[i] & able for i in able}, 2) if able else [()]
    if len(pairs) != 1:
        return None
    double = {frozenset(pair) for pair in pairs[0]}
    copy = Chem.RWMol(mol)
    for bond in loose:
        own = copy.GetBondWithIdx(bond.GetIdx())
        pair = frozenset((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        own.SetIsAromatic(False)
        own.SetBondType(Chem.BondType.DOUBLE if pair in double else Chem.BondType.SINGLE)
    for i in adjacency:
        copy.GetAtomWithIdx(i).SetIsAromatic(False)
    try:
        copy = copy.GetMol()
        copy.UpdatePropertyCache()
        Chem.Kekulize(Chem.Mol(copy))
    except ValueError:
        return None
    if any(a.GetTotalNumHs() != b.GetTotalNumHs() for a, b in zip(mol.GetAtoms(), copy.GetAtoms())):
        return None
    return copy


def _has_double(atom):
    from .ring_units import HETERO

    number = atom.GetAtomicNum()
    normal = 4 if number == 6 else HETERO.get(number, (0, 0))[1]
    return atom.GetDegree() + atom.GetTotalNumHs() < normal
