"""Alkylidene prefixes whose double bond to the parent chain is configured.

P-93.5.1.4: the parent cites E or Z at the locant of the chain atom, as in
(4Z)-4-ethylideneoctanoic acid. The prefix itself carries no descriptor for
that bond. Without this the chain choice of P-44.3.2 fell back to a shorter
chain that holds the double bond.
"""
from __future__ import annotations


def configured_ylidene(mol, Chem, root, blocked, atoms):
    """The prefix text and atoms, with the bond descriptor left to the parent."""
    from .component_mapping import _general_branch_stereo_is_cited, _record_branch_ring_atoms
    from .molecule_cache import mol_cache_dict
    from .parent_rules import _simple_or_branch_prefix

    label = shared_bond_label(mol, Chem, root, blocked)
    if not label or not _ordinary(mol, atoms):
        return '', frozenset()
    if any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in atoms) or any(
            bond.GetStereo() and {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()} <= atoms for bond in mol.GetBonds()):
        if mol.GetAtomWithIdx(root).IsInRing():
            return '', frozenset()      # that ring writer cites the shared bond itself
        from .branch.carbon import _terminal_locanted_acyclic_substituent_chain_prefix
        from .configured_parent_choice import without_configuration

        plain = _plain_prefix(mol, Chem, root, blocked)
        texts = (_terminal_locanted_acyclic_substituent_chain_prefix(mol, root, blocked, attachment_order=2),
                 _simple_or_branch_prefix(mol, root, blocked))
        text = next((text for text in texts if text and without_configuration(text) == plain
                     and _general_branch_stereo_is_cited(mol, Chem, atoms, text)), '')
    else:
        text = _plain_prefix(mol, Chem, root, blocked)
    if not text or not text.rstrip(')]}').endswith('ylidene'):
        return '', frozenset()
    mol_cache_dict(mol, 'exocyclic_parent_bond_stereo')[(root, blocked, text, atoms)] = label
    _record_branch_ring_atoms(mol, Chem, root, blocked, text, atoms,
                              (i for i in atoms if mol.GetAtomWithIdx(i).IsInRing()))
    return text, atoms


def _plain_prefix(mol, Chem, root, blocked):
    from .parent_rules import _simple_or_branch_prefix

    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return _simple_or_branch_prefix(flat, root, blocked)


def shared_bond_label(mol, Chem, root, blocked):
    """E or Z of a C=C bond between a chain atom and its acyclic or cyclic branch."""
    from .stereochemistry import _indexed_bond_stereochemistry

    ends = mol.GetAtomWithIdx(root), mol.GetAtomWithIdx(blocked)
    if any(atom.GetAtomicNum() != 6 for atom in ends) or ends[1].IsInRing():
        return ''
    return next((d for a, b, d in _indexed_bond_stereochemistry(mol, Chem)
                 if {a, b} == {root, blocked} and d in {'E', 'Z'}), '')


def _ordinary(mol, atoms):
    return not any(atom.GetIsotope() or atom.GetFormalCharge() or atom.GetNumRadicalElectrons()
                   for atom in map(mol.GetAtomWithIdx, atoms))


def shared_path_configuration(mol, Chem, path, prefixes):
    """The descriptors of a chain whose branches hold or share configured units.

    None unless every unit is on the chain, in the ylidene bond of a chain
    atom, or cited inside one of the prefixes. Seniority of the chain (P-44)
    comes before the question which units its own descriptors can cite.
    """
    from .component_mapping import _general_branch_stereo_is_cited
    from .stereochemistry import _indexed_bond_stereochemistry, assigned_atom_stereochemistry

    places = {idx: place for place, idx in enumerate(path, 1)}
    rows = [(places[idx], label) for idx, label in assigned_atom_stereochemistry(
        mol, Chem, atom_order='idx', include_pseudo=True) if idx in places]
    for a, b, label in _indexed_bond_stereochemistry(mol, Chem):
        if a in places and b in places:
            if abs(places[a] - places[b]) != 1:
                return None
            rows.append((min(places[a], places[b]), label))
        elif a in places or b in places:
            root, host = (b, a) if a in places else (a, b)
            if shared_bond_label(mol, Chem, root, host) != label:
                return None
            rows.append((places[host], label))
    outside = frozenset(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIdx() not in places)
    tagged = {atom.GetIdx() for atom in mol.GetAtoms() if int(atom.GetChiralTag())} & places.keys()
    if tagged - {idx for idx in tagged if any(place == places[idx] and label in 'RSrs' for place, label in rows)}:
        return None
    if not _general_branch_stereo_is_cited(mol, Chem, outside, ')('.join(text for _loc, text in prefixes)):
        return None
    return ','.join(f'{place}{label}' for place, label in sorted(rows))


def prefix_bond(mol, host, root):
    """Whether a branch on this bond can be a prefix: single, or an alkylidene C=C."""
    order = mol.GetBondBetweenAtoms(host, root).GetBondTypeAsDouble()
    return order == 1 or order == 2 and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in (host, root))


def ylidene_ownership(mol, Chem, mapping, prefixes, resolve):
    """Ownership rows of the alkylidene branches among ``prefixes``."""
    rows = []
    for host in mapping:
        for bond in mol.GetAtomWithIdx(host).GetBonds():
            root = bond.GetOtherAtomIdx(host)
            if root in mapping or bond.GetBondTypeAsDouble() != 2 or not prefix_bond(mol, host, root):
                continue
            text, owned = resolve(mol, Chem, root, host)
            if (mapping[host], text) in prefixes:
                rows.append((root, host, frozenset(owned), text))
    return tuple(rows)


def configured_component(mol, Chem, component, leaving, unowned):
    """Give the prefixes of a parent chosen on the constitution their descriptors.

    Every prefix is written again on the configured graph and must be the same
    apart from its descriptors. Ylidene bonds go to the parent. Return None if
    one of the branches has an isotope or a unit that no text cites.
    """
    from collections import Counter
    from dataclasses import replace

    from .component_mapping import _general_branch_stereo_is_cited, mapped_general_branch
    from .configured_parent_choice import without_configuration

    locants, rows, ownership, covered = dict(component.atom_locants), [], [], set(unowned)
    for host in component.atoms:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            root = neighbor.GetIdx()
            if root in component.atoms or root in covered or root == leaving or neighbor.GetAtomicNum() == 1:
                continue
            text, atoms = mapped_general_branch(mol, Chem, root, host)
            atoms = frozenset(atoms)
            if (not text or atoms & (component.atoms | covered)
                    or any(mol.GetAtomWithIdx(i).GetIsotope() for i in atoms)
                    or not _general_branch_stereo_is_cited(mol, Chem, atoms, text)):
                return None
            covered.update(atoms)
            rows.append((locants.get(host, ''), text))
            ownership.append((root, host, atoms, text))
    if (Counter((loc, without_configuration(text)) for loc, text in rows) != Counter(component.prefixes)
            or covered != set(component.embedded_atoms) | set(unowned)):
        return None
    return replace(component, prefixes=tuple(rows), prefix_branch_ownership=tuple(ownership))
