"""Entry point for names whose parent is a noncarbon acid or hydride.

One cheap look at the elements decides which of the P-67 and P-68 readers can
apply, so molecules of the common elements pay for a single atom loop.
"""
from __future__ import annotations

from collections import Counter

from .molecule_iteration import iter_atoms

_ACID_ONLY = frozenset({5, 14, 15, 33, 51})


def select(mol, Chem):
    numbers = Counter(a.GetAtomicNum() for a in iter_atoms(mol))
    if not numbers.keys() - {1, 6}:
        return None
    if numbers[7]:
        carbene = next((a for a in iter_atoms(mol) if a.GetAtomicNum() == 6
                        and a.GetNumRadicalElectrons() == 2 and a.GetDegree() == 1), None)
        if carbene is not None:
            from .carbene_imines import carbene_imine_decision
            decision = carbene_imine_decision(mol, Chem, carbene)
            if decision is not None:
                return decision
    if numbers[7] > 1 and numbers[8] > 1 and any(numbers[z] for z in (5, 14, 32)) and not (
            numbers.keys() - {1, 5, 6, 7, 8, 14, 32}):
        from .heteroatom_multiplicative import linked_oxyamine_decision
        decision = linked_oxyamine_decision(mol, Chem)
        if decision is not None:
            return decision
    if numbers[15] > 1 or numbers[33] > 1:
        from .multiplied_noncarbon_esters import multiplied_noncarbon_ester_decision
        decision = multiplied_noncarbon_ester_decision(mol, Chem)
        if decision is not None:
            return decision
    if numbers[6] >= 4 and numbers[8] + numbers[16] >= 6 and numbers.keys() - {1, 6, 7, 8, 9, 16, 17, 35, 53}:
        # P-41: carbonic esters before the esters of phosphorus and the 'a' chains.
        from .multiplied_carbonic_esters import multiplied_carbonic_ester_decision, multiplied_linked_ester_decision
        decision = multiplied_carbonic_ester_decision(mol, Chem) or multiplied_linked_ester_decision(mol, Chem)
        if decision is not None:
            return decision
    from .heterochain_parents import may_apply as may_be_chain
    if may_be_chain(mol):
        from .heterochain_parents import heterochain_decision
        decision = heterochain_decision(mol, Chem)
        if decision is not None:
            return decision
    from .heteroatom_multiplicative import may_apply as may_multiply
    if numbers[7] >= 5:
        from .carbonic_nitrogen_names import hydrazidine_decision
        decision = hydrazidine_decision(mol, Chem)
        if decision is not None:
            return decision
    if may_multiply(mol, numbers):
        from .heteroatom_multiplicative import multiplicative_decision
        decision = multiplicative_decision(mol, Chem)
        if decision is not None:
            return decision
    if numbers.keys() - {1, 6, 7, 8, 9, 16, 17, 35, 53} and numbers[8] + numbers[16] + numbers[34] > 1:
        from .heteroatom_esters import ester_decision
        decision = ester_decision(mol, Chem)
        if decision is not None:
            return decision
    if numbers[16] + numbers[34] + numbers[52] > 1:
        from .chalcogen_chain_ones import lambda_nitrile_decision, oxidized_chain_decision
        decision = oxidized_chain_decision(mol, Chem) or (
            lambda_nitrile_decision(mol, Chem) if numbers[7] else None)
        if decision is not None:
            return decision
    if _may_be_acid(mol, numbers):
        from .condensed_noncarbon_acids import condensed_acid_decision
        from .noncarbon_acids import noncarbon_acid_decision
        decision = condensed_acid_decision(mol, Chem) or noncarbon_acid_decision(mol, Chem)
        if decision is not None:
            return decision
    if (numbers.keys() - {1, 6, 7, 8, 9, 17, 35}) and mol.GetRingInfo().NumRings():
        from .heteroelement_rings import may_apply, may_be_senior, ring_parent_decision
        if may_apply(mol) or may_be_senior(mol):
            decision = ring_parent_decision(mol, Chem)
            if decision is not None:
                return decision
    if _may_be_hydride(mol, numbers):
        from .heteroatom_hydrides import hydrazine_decision, hydride_decision, hydride_suffix_decision
        decision = (hydride_suffix_decision(mol, Chem) or hydride_decision(mol, Chem)
                    or hydrazine_decision(mol, Chem))
        if decision is not None:
            return decision
    if numbers.keys() - {1, 6, 7, 8, 9, 16, 17, 35, 53} or (
                numbers[7] > 2 and numbers[8] > 1 and _nitrohydrazine(mol)) or (
                numbers[8] + numbers[16] > 0 and _may_be_hydride(mol, numbers) and _pseudoketone(mol)) or (
                numbers[16] and numbers[7] and _sulfuric_amide(mol)) or (
                numbers[7] > 1 and _hydrazone_beside_suffix(mol)):
        from .heteroatom_multiplicative import single_parent_decision
        return single_parent_decision(mol, Chem)
    return None


def _pseudoketone(mol):
    from .heteroatom_multiplicative import has_pseudoketone
    return has_pseudoketone(mol)


def _hydrazone_beside_suffix(mol):
    """C=N-N in a ketone, or N=N-C=N-N."""
    for atom in iter_atoms(mol):
        if atom.GetAtomicNum() == 6 and not atom.IsInRing():
            near = [b for b in atom.GetBonds() if b.GetOtherAtom(atom).GetAtomicNum() == 7 and any(
                n.GetAtomicNum() == 7 for n in b.GetOtherAtom(atom).GetNeighbors())]
            orders = sorted(b.GetBondTypeAsDouble() for b in near)
            if orders == [1, 2]:                # formazan-3-yl stays on a ring
                return any(n.GetAtomicNum() == 6 and not n.IsInRing() for n in atom.GetNeighbors())
            if orders == [2]:
                from .heteroatom_multiplicative import _ketones
                return bool(_ketones(mol))
    return False


def _sulfuric_amide(mol):
    """An acyclic sulfuric acid residue with at least one nitrogen atom."""
    for atom in iter_atoms(mol):
        if atom.GetAtomicNum() == 16 and atom.GetDegree() == 4 and not atom.IsInRing():
            near = sorted(n.GetAtomicNum() for n in atom.GetNeighbors())
            if near == [7, 8, 8, 8] or near == [7, 7, 8, 8]:
                return True
    return False


def _nitrohydrazine(mol):
    from .heteroatom_prefixes import is_nitro
    return any(a.GetAtomicNum() == 7 and is_nitro(mol, a) and any(
        n.GetAtomicNum() == 7 for n in a.GetNeighbors()) for a in iter_atoms(mol))


def _may_be_hydride(mol, numbers):
    """A metal or metalloid atom, or two noncarbon chain atoms in a row."""
    if any(numbers[z] for z in (5, 14, 15, 32, 33, 34, 50, 51, 52, 82, 83)):
        return True
    return any(b.GetBeginAtom().GetAtomicNum() in (7, 16) and b.GetEndAtom().GetAtomicNum() in (7, 8, 16)
               or b.GetBeginAtom().GetAtomicNum() == 8 and b.GetEndAtom().GetAtomicNum() == 16
               for b in mol.GetBonds() if not b.IsInRing())


def _may_be_acid(mol, numbers):
    """An acid centre bonded to at least two atoms that are not carbon."""
    if any(numbers[z] for z in _ACID_ONLY):
        return True
    for atom in iter_atoms(mol):
        number = atom.GetAtomicNum()
        if number in (16, 34, 52):
            if atom.GetDegree() > 2 and not any(
                    n.GetAtomicNum() == 6 for n in atom.GetNeighbors()):
                return True
        elif number in (9, 17, 35, 53, 7) and any(
                n.GetAtomicNum() in (8, 16, 34, 52) for n in atom.GetNeighbors()):
            return True
    return False
