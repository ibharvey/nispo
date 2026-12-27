"""Ring systems with 'ium' centres, in place of cationic 'a' prefixes (Blue Book P-73.4, P-73.6, P-74.1.2).

Neutral 'a' prefixes, or the name of a fused ring, with the ending 'ium' give the
preferred names; 'azonia', 'thionia' and 'phosphonia' do not. The centre is named
as its neutral hydride with one bond more, so the ring keeps every name and
numbering that it has without the charge.
"""
from __future__ import annotations

import re

CATIONIC_REPLACEMENT = re.compile(r'(?:az|ox|thi|selen|tellur|phosph|ars)onia(?!c)')
# Ions on ring names that are not preferred (P-23.7, P-25.2.1, P-31.1.4.2.4) or lost their form.
_JUNIOR_ION = re.compile(r'(?:quinuclidin|quinolizidin|indolizidin|pyrrolizidin|\d-benzaz(?:in|ol))-\d+-ium'
                         r'|aza(?:tricyclo\[3\.3\.1\.1).*-ium|(?:oxa|thia|aza)\d+,\d+-\(')
_CHALCOGENS = {8, 16, 34, 52}
# P-74.1.2: anionic suffixes on the ring that holds the cationic centre, read from their acids.
_ANIONIC = {'acid': ('carboxylic acid', 'carboxylate'), 'sulfonic-acid': ('sulfonic acid', 'sulfonate'),
            'sulfinic-acid': ('sulfinic acid', 'sulfinate')}


def onium_sites(mol, atoms=None):
    """[(atom, mark)] of the cationic ring atoms, or [] when one of them has no such name."""
    from .prefix_only_groups import nitro_charge
    from .ring_units import HETERO, RING_ION, RING_ONIUM

    info, sites = mol.GetRingInfo(), []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        if (atoms is not None and i not in atoms or atom.GetFormalCharge() <= 0 or not info.NumAtomRings(i)
                or nitro_charge(atom)):
            continue
        number = atom.GetAtomicNum()
        if (atom.GetFormalCharge() != 1 or number not in HETERO or number == 6 or atom.GetNumRadicalElectrons()
                or atom.GetTotalValence() != HETERO[number][1] + 1 or number in _CHALCOGENS and atom.GetDegree() < 3
                or any(n.GetFormalCharge() < 0 for n in atom.GetNeighbors())):
            return []
        # P-73.2.2.1.2: a centre held by ring bonds alone is a lambda hydride less H-, the 'ylium' ion.
        bare = not atom.GetTotalNumHs() and all(info.NumBondRings(bond.GetIdx()) for bond in atom.GetBonds())
        sites.append((i, RING_ION if bare else RING_ONIUM))
    return sites


def with_onium_marks(mol, Chem, atoms=None):
    """A copy whose cationic ring atoms are marked as centres that the parent name states, or None."""
    sites = onium_sites(mol, atoms)
    if not sites:
        return None
    copy = Chem.Mol(mol)
    for i, mark in sites:
        copy.GetAtomWithIdx(i).SetBoolProp(mark, True)
    return copy


def onium_ring_prefix(mol, Chem, root, host):
    """P-73.6: (prefix, atoms) such as 6,7-dihydro-5H-cyclopenta[b]pyridin-1-ium-1-yl, or ('', frozenset())."""
    from .branch_rules import collect_subtree
    from .ring_parents import ring_branch_prefix

    if not mol.GetAtomWithIdx(root).IsInRing():
        return '', frozenset()
    marked = with_onium_marks(mol, Chem, frozenset(collect_subtree(mol, root, host)))
    if marked is None:
        return '', frozenset()
    text, atoms = ring_branch_prefix(marked, Chem, root, host, None, last_resort=True)
    return ('', frozenset()) if CATIONIC_REPLACEMENT.search(text) else (text, atoms)


def _anionic_groups(mol, ring):
    """The acid groups of the anions on ``ring``, () without anions, or None when one is elsewhere."""
    from .functional_inventory import CharacteristicGroup
    from .prefix_only_groups import nitro_charge

    groups = []
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() >= 0 or nitro_charge(atom):
            continue
        if atom.GetAtomicNum() != 8 or atom.GetDegree() != 1:
            return None
        centre = atom.GetNeighbors()[0]
        oxygen = [n.GetIdx() for n in centre.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
        owner = [n.GetIdx() for n in centre.GetNeighbors() if n.GetIdx() not in oxygen]
        kind = {(6, 2): 'acid', (16, 3): 'sulfonic-acid', (16, 2): 'sulfinic-acid'}.get(
            (centre.GetAtomicNum(), len(oxygen)))
        if kind is None or len(owner) != 1 or owner[0] not in ring or centre.GetIdx() in ring:
            return None
        groups.append(CharacteristicGroup(kind, centre.GetIdx(), tuple(oxygen), owner[0]))
    return tuple(groups) if len({group.kind for group in groups}) < 2 else None


def onium_ring_name(mol, Chem, name):
    """The name on the ring system with the cationic centres when ``name`` spells one as an 'a' prefix, or ''.

    P-41 and P-73.7: a cation is senior to every neutral class, whose groups are prefixes. P-74.1.2: an
    anionic group on the same ring is its suffix.
    """
    from .ring_parents import ring_components, ring_parent_name

    if name and not CATIONIC_REPLACEMENT.search(name) and not _JUNIOR_ION.search(name):
        return ''
    sites = onium_sites(mol)
    if (not sites or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(atom.GetNumRadicalElectrons() or atom.GetIsotope() for atom in mol.GetAtoms())):
        return ''
    ring = next(atoms for atoms, _blocks in ring_components(mol) if sites[0][0] in atoms)
    groups = _anionic_groups(mol, ring)
    if groups is None or len({i for i, _mark in sites} & ring) != len(sites):
        return ''
    marked = with_onium_marks(mol, Chem)
    if groups:
        for atom in marked.GetAtoms():
            if atom.GetFormalCharge() < 0 and any(atom.GetIdx() in group.atoms for group in groups):
                atom.SetFormalCharge(0)
                atom.SetNoImplicit(False)
        marked.UpdatePropertyCache(strict=False)
    new = ring_parent_name(marked, Chem, None, last_resort=True, onium_groups=groups)
    if groups and new:
        acid, anion = _ANIONIC[groups[0].kind]
        new = new.removesuffix(acid) + anion if new.endswith(acid) else ''
    return '' if CATIONIC_REPLACEMENT.search(new) or new == name else new


def needs_onium_prefix(text):
    """Whether a prefix spells a cationic ring in a way that P-73.4 and P-73.6 do not prefer."""
    return 'onia' in text and CATIONIC_REPLACEMENT.search(text) is not None or (
        '-ium' in text and _JUNIOR_ION.search(text) is not None)
