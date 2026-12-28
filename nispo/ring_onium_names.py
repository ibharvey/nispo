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
_JUNIOR_ION = re.compile(r'(?:quinuclidin|indolin|quinolizidin|indolizidin|pyrrolizidin|\d-benzaz(?:in|ol))-\d+-ium'
                         r'|aza(?:tricyclo\[3\.3\.1\.1).*-ium|(?:oxa|thia|aza)\d+,\d+-\('
                         # P-74.1.2: the ring with the cation bears the aminide; P-16.7.1: 'e' is elided in a spiro name.
                         r"|ium-\d+'*-yl\)[a-z0-9-]*aminide$|e\]-\d+'*-ium"
                         # P-22.2.2.1.1 and P-31.1.4.3.4: 3,4-dihydropyridin-1-ium-1(2H)-yl for a small unsaturated ring.
                         r"|(?:oxa|thia|aza)cyclo(?:prop|but|pent|hex|hept|oct|non|dec)[a-z0-9,-]*-ium-\d+-yl"
                         r"|\(\d+H\)-ium-\d+-yl"
                         # P-101.1.3: without the charge these systems have fused names.
                         r"|^[^\[]*[a-z]-17-ium$|\(oxido\)\(oxo\)methane$|(?:chromenyl|flavyl|xanthyl(?!ium$))ium|pyrylium-\d+-yl|(?:[a-z]ato|oxido)(?:thio)?(?:pyr|xanth)ylium$"
                         # P-52.2.4.1: a fusion name, where the ring has one, ranks before the von Baeyer name.
                         r"|(?:tetra|penta|hexa|hepta|octa|nona|deca)cyclo\[.*-ium(?:-\d+[a-z]?-olate)?$")
_CHALCOGENS = {8, 16, 34, 52}
# P-74.1.2: anionic suffixes on the ring that holds the cationic centre, read from their acids.
_ANIONIC = {'acid': ('carboxylic acid', 'carboxylate'), 'sulfonic-acid': ('sulfonic acid', 'sulfonate'),
            'sulfinic-acid': ('sulfinic acid', 'sulfinate'), 'alcohol': ('-ol', '-olate'),
            'thiol': ('-thiol', '-thiolate'), 'amine': ('-amine', '-aminide')}
_DIRECT = {8: 'alcohol', 16: 'thiol', 7: 'amine'}      # P-72.2.2.2.2, P-72.2.2.2.3: such an anion on a ring atom


_RING_ION_PREFIX = re.compile(r"-(?:yl)?ium-\d+(?:\^\d+)?'*(?:-ylidene|-yl)(?!.*i(?:um|de|ne)$)")


# P-41 and P-74.1.1: an anion ranks before a ketone or alcohol, never '...-3-ide-2,4-dione'.
IDE_BEFORE_SUFFIX = re.compile(r'-ide-[\d,a-z]+-(?:di|tri|tetra)?(?:one|thione|imine|ol|amine)$')


# A ring with the ending 'ium' whose substituents include a ring of the same name, and the assembly of both.
_RING_ON_LIKE_RING = re.compile(r"(?P<stem>[a-z]{4,})(?:-\d+-ium|\])?-\d+-yl.*(?P=stem)-\d+-ium$")
_ASSEMBLY_ION = re.compile(r"\[[\d',:^]+-(?:bi|ter|quater|quinque|sexi)[a-z]+\]-[\d',^]+-(?:di|tri)?ium$")


def _lost_hydron(atom):
    """P-72.2.2.1: whether a ring atom is the neutral ring atom less a hydron."""
    return (atom.GetFormalCharge() == -1 and atom.IsInRing() and not atom.GetNumRadicalElectrons()
            and atom.GetTotalValence() == {6: 3, 7: 2, 15: 2}.get(atom.GetAtomicNum()))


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
                or atom.GetTotalValence() != HETERO[number][1] + 1
                or any(n.GetFormalCharge() < 0 and not _lost_hydron(n) for n in atom.GetNeighbors())):
            return []
        # P-73.2.2.1.2: a centre held by ring bonds alone is a lambda hydride less H-, the 'ylium' ion.
        bare = not atom.GetTotalNumHs() and all(info.NumBondRings(bond.GetIdx()) for bond in atom.GetBonds())
        sites.append((i, RING_ION if bare else RING_ONIUM))
    return sites


def with_onium_marks(mol, Chem, atoms=None):
    """A copy whose ionic ring atoms are marked as centres that the parent name states, or None."""
    from .ring_units import RING_IDE

    sites = onium_sites(mol, atoms)
    if not sites and not (atoms is not None and any(_lost_hydron(mol.GetAtomWithIdx(i)) for i in atoms)):
        return None
    copy = Chem.Mol(mol)
    for i, mark in sites:
        copy.GetAtomWithIdx(i).SetBoolProp(mark, True)
    for atom in copy.GetAtoms():
        if _lost_hydron(atom) and (atoms is None or atom.GetIdx() in atoms):
            atom.SetBoolProp(RING_IDE, True)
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


def _anionic_groups(mol, ring, elsewhere=None):
    """The acid groups of the anions on ``ring``, () without anions, or None when one is elsewhere.

    A list ``elsewhere`` collects the anionic atoms of the other groups instead."""
    from .functional_inventory import CharacteristicGroup
    from .prefix_only_groups import nitro_charge

    groups = []
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() >= 0 or nitro_charge(atom) or atom.GetIdx() in ring and _lost_hydron(atom):
            continue
        host = next((n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() in ring), None)
        if host is not None and atom.GetIdx() not in ring:
            if (atom.GetAtomicNum() not in _DIRECT or mol.GetAtomWithIdx(host).GetAtomicNum() != 6
                    or any(bond.GetBondTypeAsDouble() != 1 for bond in atom.GetBonds()) or any(
                        n.GetAtomicNum() != 6 or n.GetIdx() != host and any(
                            b.GetBondTypeAsDouble() > 1 and not b.GetIsAromatic() for b in n.GetBonds())
                        for n in atom.GetNeighbors())):
                if elsewhere is None:
                    return None
                elsewhere.append(atom.GetIdx())
                continue
            groups.append(CharacteristicGroup(_DIRECT[atom.GetAtomicNum()], host, (atom.GetIdx(),)))
            continue
        if atom.GetAtomicNum() != 8 or atom.GetDegree() != 1:
            if elsewhere is None:
                return None
            elsewhere.append(atom.GetIdx())
            continue
        centre = atom.GetNeighbors()[0]
        oxygen = [n.GetIdx() for n in centre.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
        owner = [n.GetIdx() for n in centre.GetNeighbors() if n.GetIdx() not in oxygen]
        kind = {(6, 2): 'acid', (16, 3): 'sulfonic-acid', (16, 2): 'sulfinic-acid'}.get(
            (centre.GetAtomicNum(), len(oxygen)))
        if kind is None or len(owner) != 1 or owner[0] not in ring or centre.GetIdx() in ring:
            if elsewhere is None:
                return None
            elsewhere.append(atom.GetIdx())
            continue
        groups.append(CharacteristicGroup(kind, centre.GetIdx(), tuple(oxygen), owner[0]))
    return tuple(groups) if len({group.kind for group in groups}) < 2 else None


def onium_ring_name(mol, Chem, name):
    """The name on the ring system with the cationic centres when ``name`` spells one as an 'a' prefix, or ''.

    P-41 and P-73.7: a cation is senior to every neutral class, whose groups are prefixes. P-74.1.2: an
    anionic group on the same ring is its suffix.
    """
    from .ring_parents import ring_components

    if name and 'ium' in name and not CATIONIC_REPLACEMENT.search(name) and not _JUNIOR_ION.search(name) and (
            not _RING_ION_PREFIX.search(name)):       # P-41: the ion is senior to the neutral parent
        return ''
    sites = onium_sites(mol)
    if (not sites or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(atom.GetNumRadicalElectrons() or atom.GetIsotope() for atom in mol.GetAtoms())):
        return ''
    ring = next(atoms for atoms, _blocks in ring_components(mol) if sites[0][0] in atoms)
    groups = _anionic_groups(mol, ring)
    if groups is None or len({i for i, _mark in sites} & ring) != len(sites):
        return ''
    new = _marked_name(with_onium_marks(mol, Chem), Chem, groups)
    new = re.sub(r'(?:(?<=[a-z)\]}])-)?1(?:λ4|lambda4)-(thio|seleno|telluro)?pyran-1-ylium', r'\1pyrylium', new)   # P-73.3.2
    new = re.sub(r'(?:(?<=[a-z)\]}])-)?10(?:λ4|lambda4)-(thio|seleno|telluro)?xanthen-10-ylium', r'\1xanthylium', new)
    return '' if CATIONIC_REPLACEMENT.search(new) or new == name else new


def cationic_assembly_name(mol, Chem, name):
    """P-28.2.1, P-73.5.1.3: the cation on two like rings joined by a single bond, such as ...[1,4'-bipiperidine]-1,1'-diium,
    when ``name`` cites one of them as a prefix of the other, or ''."""
    from .prefix_only_groups import nitro_charge

    if not _RING_ON_LIKE_RING.search(name) or any(atom.GetFormalCharge() < 0 and not any(
            nitro_charge(n) for n in atom.GetNeighbors()) for atom in mol.GetAtoms()):
        return ''
    sites = onium_sites(mol)
    if len(sites) != sum(atom.GetFormalCharge() > 0 and not nitro_charge(atom) for atom in mol.GetAtoms()):
        return ''
    new = _marked_name(with_onium_marks(mol, Chem), Chem, ())
    return new if _ASSEMBLY_ION.search(new) else ''


def hydron_loss_ring_name(mol, Chem, name):
    """P-72.2.2.1: the name on the one ring system that holds every anionic centre, such as ...-2-oxo-...-1-ide, or ''."""
    from .ring_parents import ring_components
    from .ring_parents import PREFIX_ION
    from .ring_units import RING_IDE

    lost = {atom.GetIdx() for atom in mol.GetAtoms() if _lost_hydron(atom)}
    if (not lost or name and 'ide' in name and not name.endswith('ate')
            and not IDE_BEFORE_SUFFIX.search(name) or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(atom.GetNumRadicalElectrons() or atom.GetIsotope() for atom in mol.GetAtoms())):
        return ''
    ring = next(atoms for atoms, _blocks in ring_components(mol) if lost & atoms)
    rest = []
    groups = _anionic_groups(mol, ring, rest)
    if groups is None or not lost <= ring or onium_sites(mol) or len(rest) > len(lost) + len(groups):
        return ''                       # P-72.7 (a) and (b): most centres, and then most 'ide' centres
    copy = Chem.Mol(mol)
    for i in lost:
        copy.GetAtomWithIdx(i).SetBoolProp(RING_IDE, True)
    for i in rest:
        copy.GetAtomWithIdx(i).SetBoolProp(PREFIX_ION, True)
    return _marked_name(copy, Chem, groups)


def _marked_name(marked, Chem, groups):
    """The name on the ring whose centres are marked, with the acids ``groups`` read as their anions."""
    from .ring_parents import ring_parent_name

    if groups:
        for atom in marked.GetAtoms():
            if atom.GetFormalCharge() < 0 and any(atom.GetIdx() in group.atoms for group in groups):
                atom.SetFormalCharge(0)
                atom.SetNoImplicit(False)
        marked.UpdatePropertyCache(strict=False)
    new = ring_parent_name(marked, Chem, None, last_resort=True, onium_groups=groups)
    if groups and new:
        acid, anion = _ANIONIC[groups[0].kind]
        if len(groups) > 1 and groups[0].kind in _DIRECT.values():      # P-72.2.2.2.2: '-bis(olate)'
            times = {2: ('di', 'bis'), 3: ('tri', 'tris'), 4: ('tetra', 'tetrakis')}.get(len(groups), ('', ''))
            acid, anion = f'-{times[0]}{acid[1:]}', f'-{times[1]}({anion[1:]})'
        new = new.removesuffix(acid) + anion if new.endswith(acid) else ''
    return new


def needs_onium_prefix(text):
    """Whether a prefix spells a cationic ring in a way that P-73.4 and P-73.6 do not prefer."""
    return 'onia' in text and CATIONIC_REPLACEMENT.search(text) is not None or (
        'ium' in text and _JUNIOR_ION.search(text) is not None)


_VON_BAEYER = re.compile(r'(?:tri|tetra|penta|hexa|hepta|octa)cyclo\[')


def fused_ring_with_cation(mol, Chem, root, host, text, atoms):
    """P-52.2.4.1: the prefix on a fused ring whose substituents hold the cation, for one with a von Baeyer name."""
    if not _VON_BAEYER.search(text) or not mol.GetAtomWithIdx(root).IsInRing():
        return text, atoms
    from .ring_parents import ring_branch_prefix

    new, owned = ring_branch_prefix(mol, Chem, root, host, None, last_resort=True)
    return (new, owned) if new and owned == atoms and not _VON_BAEYER.search(new) else (text, atoms)
