"""Esters of the acids of linear phanes (P-52.2.5.3, P-65.6.3.3.1, P-65.6.3.3.4.4).

The phane is chosen in the whole ester: ester links between its rings stay in it as 'oxa' and 'oxo'
units, and only the ester groups outside its nodes are suffixes. These are cut, the free acid is named,
and the organyl groups are cited before it.
"""
from __future__ import annotations

import re


def phane_ester_name(mol, Chem, name):
    """The name of an ester on the linear phane that carries the most ester groups, or ''."""
    if mol.GetRingInfo().NumRings() < 4 or not name.endswith('ate') and 'sulf' not in name:
        return ''
    from .ring_parents import _most_on_a_chain, ring_components, ring_parent_name

    components = ring_components(mol)
    if len(components) < 4:
        return ''
    from .extended_inventory import selection_inventory

    inventory = selection_inventory(mol)
    groups = inventory.principal if inventory.supported else ()
    if not groups or {group.kind for group in groups} not in ({'ester'}, {'sulfur-oxoacid-ester'}) or any(
            group.ligand is None or group.owner is None or group.owner < 0 for group in groups):
        return ''
    from .phane_frames import linear_phanes

    def held(atoms):
        return [group for group in groups if group.owner in atoms and group.center not in atoms]

    phanes = linear_phanes(mol, [atoms for atoms, _ in components], lambda atoms: len(held(atoms)))
    if not phanes:
        return ''
    chosen = held(phanes[0].skeleton.atoms)
    # P-44.1.1: no other ring system and no chain has more of the ester groups.
    if len(chosen) < max(1, _most_on_a_chain(mol, groups), *(len(held(atoms)) for atoms, _ in components)):
        return ''
    from .polyester_names import EsterSite, _acid_molecule, _organyl_words, _organyls, _symmetric

    sites = []
    for group in chosen:
        root = next((n.GetIdx() for n in mol.GetAtomWithIdx(group.ligand).GetNeighbors()
                     if n.GetIdx() != group.center), None)
        if root is None or mol.GetAtomWithIdx(group.ligand).GetAtomicNum() != 8 or mol.GetAtomWithIdx(
                root).GetAtomicNum() != 6:
            return ''
        sites.append(EsterSite(group.center, group.ligand, root))
    acid, places = _acid_molecule(mol, Chem, sites, phanes[0].skeleton.atoms)
    if acid is None or len(places) != len(sites):
        return ''
    words = ring_parent_name(acid, Chem)
    if not re.search(r'phan(?:e|-[^ ]*[ey]ne)-[^ ]*-(?:di|tri|tetra|penta|hexa|hepta|octa|nona|deca)?'
                     r'(?:carboxyl|sulfon|sulfin)ic acid$', words):
        return ''
    texts = _organyls(mol, Chem, sites)
    if texts is None or len(set(texts)) > 1 and not _symmetric(acid, places, Chem):
        return ''
    organyls = _organyl_words(texts)
    return ' '.join([*organyls, words.removesuffix('ic acid') + 'ate']) if organyls else ''
