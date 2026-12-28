"""Alkylidene prefixes whose double bond to the parent chain is configured.

P-93.5.1.4: the parent cites E or Z at the locant of the chain atom, as in
(4Z)-4-ethylideneoctanoic acid. The prefix itself carries no descriptor for
that bond. Without this the chain choice of P-44.3.2 fell back to a shorter
chain that holds the double bond.
"""
from __future__ import annotations

import re

from .constants import MULT, ROOTS

# A descriptor right after a prefix belongs to a unit that lacks its enclosing marks.
_OPEN_UNIT = re.compile(r"[a-z)\]}]\((?:[0-9]+[a-z]?'*)?[RSrsEZ](?:,(?:[0-9]+[a-z]?'*)?[RSrsEZ])*\)-")


def configured_ylidene(mol, Chem, root, blocked, atoms):
    """The prefix text and atoms, with the bond descriptor left to the parent."""
    from .component_mapping import _general_branch_stereo_is_cited
    from .molecule_cache import mol_cache_dict
    from .parent_rules import _simple_or_branch_prefix

    label = shared_bond_label(mol, Chem, root, blocked)
    if not label or not _ordinary(mol, atoms):
        return '', frozenset()
    if any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in atoms) or any(
            bond.GetStereo() and {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()} <= atoms for bond in mol.GetBonds()):
        if mol.GetAtomWithIdx(root).IsInRing():
            text = _ring_ylidene(mol, Chem, root, blocked)
            if (not text.rstrip(')]}').endswith('ylidene')
                    or not _general_branch_stereo_is_cited(mol, Chem, atoms, text)):
                return '', frozenset()
            mol_cache_dict(mol, 'exocyclic_parent_bond_stereo')[(root, blocked, text, atoms)] = label
            _record_ring_atoms(mol, Chem, root, blocked, text, atoms)
            return text, atoms
        from .branch.carbon import _terminal_locanted_acyclic_substituent_chain_prefix
        from .configured_parent_choice import without_configuration

        plain = _plain_prefix(mol, Chem, root, blocked)
        texts = (_terminal_locanted_acyclic_substituent_chain_prefix(mol, root, blocked, attachment_order=2),
                 _simple_or_branch_prefix(mol, root, blocked))
        text = next((text for text in texts if text and without_configuration(text) == plain
                     and not _OPEN_UNIT.search(text)
                     and _general_branch_stereo_is_cited(mol, Chem, atoms, text)), '')
        text = text or _configured_chain(mol, Chem, root, blocked, atoms, plain)
    else:
        text = _plain_prefix(mol, Chem, root, blocked)
    if not text or not text.rstrip(')]}').endswith('ylidene'):
        return '', frozenset()
    mol_cache_dict(mol, 'exocyclic_parent_bond_stereo')[(root, blocked, text, atoms)] = label
    _record_ring_atoms(mol, Chem, root, blocked, text, atoms)
    return text, atoms


_STEMS = {1: 'meth', 2: 'eth', 3: 'prop', 4: 'but', 5: 'pent', 6: 'hex', 7: 'hept', 8: 'oct', 9: 'non', 10: 'dec'}
_LONGEST = 40


def _configured_chain(mol, Chem, root, blocked, atoms, plain):
    """An alkyl or alkylidene chain through ``root`` whose units and branches are configured, or ''.

    The parts come from the configured graph. The text counts only if it is the
    prefix of the constitution, so the choice of chain and locants is not made here.
    """
    from .branch_rules import collect_subtree
    from .component_mapping import _general_branch_stereo_is_cited, mapped_general_branch
    from .configured_parent_choice import without_configuration
    from .formatting import format_prefixes
    from .ring_parents import ring_branch_prefix
    from .stereochemistry import _indexed_bond_stereochemistry, assigned_atom_stereochemistry

    def order(i, j):
        return mol.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble()

    def paths(path):
        yield path
        for atom in mol.GetAtomWithIdx(path[-1]).GetNeighbors():
            i = atom.GetIdx()
            if (atom.GetAtomicNum() == 6 and not atom.IsInRing() and i != blocked and i not in path
                    and len(path) < _LONGEST and order(path[-1], i) in {1, 2, 3}):
                yield from paths((*path, i))

    if not plain or len(atoms) > 90:
        return ''
    centres = dict(assigned_atom_stereochemistry(mol, Chem, atom_order='idx', include_pseudo=True))
    bonds = {frozenset((a, b)): label for a, b, label in _indexed_bond_stereochemistry(mol, Chem)}
    wanted, single = _bare_enclosures(plain), order(root, blocked) == 1
    for path in _through(root, paths) if single else paths((root,)):
        if (_STEMS.get(len(path)) or ROOTS.get(len(path), ' ')) not in plain:
            continue
        place, rows, units = {i: n for n, i in enumerate(path, 1)}, [], []
        enes, ynes = ([n for n in range(1, len(path)) if order(path[n - 1], path[n]) == bond] for bond in (2, 3))
        stem, free = _STEMS.get(len(path)) or ROOTS[len(path)], place[root]
        ending = 'yl' if single else 'ylidene'
        if enes or ynes:
            stem += 'a' if len(enes or ynes) > 1 else ''
            stem += ''.join(f"-{','.join(map(str, places))}-{MULT[len(places)] if len(places) > 1 else ''}{word}"
                            for places, word in ((enes, 'en'), (ynes, 'yn')) if places) + f'-{free}-{ending}'
        else:
            stem += ending if free == 1 else f'an-{free}-{ending}'
        if not wanted.endswith(_bare_enclosures(stem)):
            continue                        # another chain than that of the constitution
        units += [(n, centres[i]) for i, n in place.items() if i in centres]
        for i, n in place.items():
            for atom in mol.GetAtomWithIdx(i).GetNeighbors():
                j = atom.GetIdx()
                label = bonds.get(frozenset((i, j)))
                if j == blocked or j in place:
                    if label and j in place and j > i:
                        units.append((min(n, place[j]), label))
                    continue
                if atom.GetAtomicNum() == 1:
                    continue
                if order(i, j) == 2 and atom.IsInRing():
                    text = _ring_ylidene(mol, Chem, j, i)
                else:
                    text, _owned = mapped_general_branch(mol, Chem, j, i)
                    if not text and atom.IsInRing():
                        text, _owned = ring_branch_prefix(mol, Chem, j, i)
                if not text:
                    break
                if label:
                    units.append((n, label))
                rows.append((str(n), text))
            else:
                continue
            break
        else:
            if len(path) == 1:
                rows = [('', text) for _loc, text in rows]
            prefixes = format_prefixes(rows, omit_locants=len(path) == 1, hierarchical_enclosures=True,
                                       separate_unlocanted=len(path) == 1)
            text = prefixes + stem
            if _bare_enclosures(without_configuration(text)) != wanted:
                continue
            if units:
                cited = ','.join(('' if len(path) == 1 else str(n)) + label for n, label in sorted(units))
                text = f'({cited})-{text}'
            if _general_branch_stereo_is_cited(mol, Chem, atoms, text):
                return text
    return ''


def _ring_ylidene(mol, Chem, root, blocked):
    """A ring on a chain atom; the chain cites the bond that joins them."""
    from .branch_rules import collect_subtree
    from .configured_parent_choice import without_configuration
    from .mapped_ring_parents import rooted_prefix
    from .parent_rules import _simple_or_branch_prefix

    text, _owned = rooted_prefix(mol, Chem, root, blocked, frozenset(collect_subtree(mol, root, blocked)),
                                 shared_bond_cited=True)
    if text:
        return text
    plain, copy = _plain_prefix(mol, Chem, root, blocked), Chem.Mol(mol)
    copy.GetBondBetweenAtoms(root, blocked).SetStereo(Chem.BondStereo.STEREONONE)
    for bond in copy.GetAtomWithIdx(blocked).GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)      # else the ring writer finds the descriptor again
    text = _simple_or_branch_prefix(copy, root, blocked)
    from .ring_frames import _without_junction
    from .ring_parents import ring_branch_prefix

    freed = _without_junction(mol, Chem, root, blocked)
    for found in (text, freed and ring_branch_prefix(freed, Chem, root, blocked, None)[0]):
        if found and _bare_enclosures(without_configuration(found)) == _bare_enclosures(plain):
            return found
    return plain


def _through(root, paths):
    """Every chain that holds ``root``, in both directions."""
    rays = list(paths((root,)))
    for one in rays:
        for two in rays:
            if not set(one[1:]) & set(two[1:]) and len(one) + len(two) - 1 <= _LONGEST:
                yield (*reversed(one), *two[1:])


def configured_chain_prefix(mol, Chem, root, blocked):
    """(prefix, atoms) of a configured alkyl or alkylidene branch that no other writer cites in full."""
    from .branch_rules import collect_subtree
    from .component_mapping import mapped_general_branch

    atoms, bond = frozenset(collect_subtree(mol, root, blocked)), mol.GetBondBetweenAtoms(root, blocked)
    atom = mol.GetAtomWithIdx(root)
    double = bond.GetBondTypeAsDouble() == 2 and not bond.GetStereo()
    if (blocked in atoms or bond.GetBondTypeAsDouble() != 1 and not double or atom.GetAtomicNum() != 6 or atom.IsInRing()
            or not _ordinary(mol, atoms) or not any(b.GetStereo() and b.GetBeginAtomIdx() in atoms
                                                   and b.GetEndAtomIdx() in atoms for b in mol.GetBonds())
            and not (double and any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in atoms))):
        return '', frozenset()
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    text = _configured_chain(mol, Chem, root, blocked, atoms, mapped_general_branch(flat, Chem, root, blocked)[0])
    if text:
        _record_ring_atoms(mol, Chem, root, blocked, text, atoms)
    return text, atoms if text else frozenset()


def configured_ylidene_chain(mol, Chem, root, blocked):
    """The configured alkylidene prefix through ``root`` without the bond to ``blocked``, or ''."""
    from .branch.hetero_atoms import _imine_carbon_ylidene
    from .branch_rules import collect_subtree

    atoms = frozenset(collect_subtree(mol, root, blocked))
    if blocked in atoms or not _ordinary(mol, atoms):
        return ''
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return _configured_chain(mol, Chem, root, blocked, atoms, _imine_carbon_ylidene(flat, root, blocked))


def _record_ring_atoms(mol, Chem, root, blocked, text, atoms):
    from .component_mapping import _record_branch_ring_atoms

    _record_branch_ring_atoms(mol, Chem, root, blocked, text, atoms,
                              (i for i in atoms if mol.GetAtomWithIdx(i).IsInRing()))


def _bare_enclosures(text):
    return re.sub('an-1-yl(?!idene)', 'yl', text).translate(str.maketrans('', '', '()[]{}')).replace('-1-ylidene', 'ylidene').replace('anylidene', 'ylidene')


def cited_in_unit(mol, Chem, name, located=()):
    """``name`` with E or Z before the one-carbon unit that has the only configured double bond, or ''.

    P-93.4.1: a descriptor stands directly before the unit to which it belongs, as in
    {[(E)-(oxan-3-ylidene)(phenyl)methyl]amino}. ``located`` holds the atoms of the parent.
    """
    from .modified_acid_names import _CLOSING, _enclosed_end
    from .stereochemistry import _indexed_bond_stereochemistry

    bonds = [row for row in _indexed_bond_stereochemistry(mol, Chem) if not {row[0], row[1]} & set(located)]
    if len(bonds) != 1:
        return ''
    *ends, label = bonds[0]
    found = {}
    for root in ends:
        atom = mol.GetAtomWithIdx(root)
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        for host in atom.GetNeighbors():
            if host.GetIdx() in ends:
                continue
            plain = _plain_prefix(mol, Chem, root, host.GetIdx())
            if not plain.endswith('methyl'):
                continue
            for at in (i for i, char in enumerate(name) if char in _CLOSING):
                end = _enclosed_end(name, at)
                if end > 0 and _bare_enclosures(name[at + 1:end - 1]) == _bare_enclosures(plain):
                    found[at + 1] = f'{name[:at + 1]}({label})-{name[at + 1:]}'
    # Nested marks round one unit give one text more; only the innermost is the unit itself.
    return found[max(found)] if found and len({name[:at].count(')') for at in found}) == 1 else ''


def _plain_prefix(mol, Chem, root, blocked):
    from .parent_rules import _simple_or_branch_prefix

    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return _simple_or_branch_prefix(flat, root, blocked)


def shared_bond_label(mol, Chem, root, blocked):
    """E or Z of a C=C bond between a chain atom and its acyclic or cyclic branch."""
    from .stereochemistry import _indexed_bond_stereochemistry

    ends = mol.GetAtomWithIdx(root), mol.GetAtomWithIdx(blocked)
    if any(atom.GetAtomicNum() != 6 for atom in ends) or all(atom.IsInRing() for atom in ends):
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
