"""Cations of ring atoms in unbranched phanes (P-52.2.5.1 (2), P-73.1.2, P-73.3.1).

A phane is a parent hydride (P-26.1.6). A cationic ring atom of one of its amplificants takes the
suffix 'ium' for an added hydron, or 'ylium' on the hydride of the next bonding number.
"""
from __future__ import annotations

from .prefix_only_groups import azido_or_diazo_atom, nitro_charge
from .ring_units import HETERO, RING_ION, RING_ONIUM


def _cationic_rings(mol):
    """{atom: mark} of the ring cations when no other atom has a charge, else {}."""
    info, marks = mol.GetRingInfo(), {}
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if not charge or nitro_charge(atom) or azido_or_diazo_atom(atom):
            continue
        number = atom.GetAtomicNum()
        if charge != 1 or number not in HETERO or not info.NumAtomRings(atom.GetIdx()) or atom.GetNumRadicalElectrons():
            return {}
        # One more skeletal bond than in the neutral ring calls for 'ylium' (P-73.3.1).
        inside = sum(bond.GetBondTypeAsDouble() for bond in atom.GetBonds() if info.NumBondRings(bond.GetIdx()))
        marks[atom.GetIdx()] = RING_ION if inside > HETERO[number][1] else RING_ONIUM
    return marks


def linear_phane_cation(mol, Chem):
    """The name of a ring cation whose senior parent is an unbranched phane, or ''."""
    if mol.GetRingInfo().NumRings() < 4:
        return ''
    marks = _cationic_rings(mol)
    if not marks or len(set(marks.values())) > 1 or len(Chem.GetMolFrags(mol)) != 1:
        return ''
    from .phane_frames import linear_phanes, narrowed_frames, phane_frames
    from .ring_frames import ranked_name
    from .ring_parents import _saturated_carbocycles, ring_components

    components = [atoms for atoms, _ in ring_components(mol)]
    if len(components) < 4:
        return ''
    rows = []
    for ions in _forms(mol, marks):
        copy = Chem.RWMol(mol)
        for i, mark in marks.items():
            copy.GetAtomWithIdx(i).SetFormalCharge(0)
        for i, mark in ions.items():
            copy.GetAtomWithIdx(i).SetFormalCharge(1)
            copy.GetAtomWithIdx(i).SetBoolProp(mark, True)
        copy = copy.GetMol()
        copy.UpdatePropertyCache(strict=False)
        # P-41, P-44.1.1: the phane holds all the cationic centres.
        phanes = linear_phanes(copy, components, lambda atoms, ions=ions: len(ions.keys() & atoms))
        if not phanes or any(not ions.keys() <= phane.skeleton.atoms for phane in phanes) or _saturated_carbocycles(
                mol, phanes[0].skeleton.atoms & frozenset().union(*components)):
            return ''
        for phane in phanes:
            def ranked(frames, copy=copy, phane=phane):
                return ranked_name(copy, Chem, phane.skeleton, frames)

            frames = phane_frames(phane) or narrowed_frames(phane, ranked)
            if not frames:
                return ''
            rows.append((min(frame.fixed for frame in frames), ranked, frames))
    lowest = min(row[0] for row in rows)
    names = [ranked(frames) for fixed, ranked, frames in rows if fixed == lowest]
    if not all(name for _, name in names):
        return ''
    return min(names, key=lambda row: (row[0], len(row[1]), row[1]))[1]


def linear_phane_aminium(mol, Chem, name):
    """P-41, P-52.2.5.2 and P-73.1.2.1: ...phan-3^4-aminium for the nitrogen cations on the rings of a phane, or ''.

    The cation takes the suffix that every other senior class has on the same phane.
    """
    from .like_ring_parents import _aminium_groups, _aminium_words
    from .ring_parents import ring_parent_name

    if (mol.GetRingInfo().NumRings() < 4 or name.endswith(('aminium', 'aminium)')) and 'phan' in name
            or mol.GetStereoGroups() or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    copy = Chem.Mol(mol)
    groups = _aminium_groups(copy)
    if groups is None or any(not any(n.IsInRing() for n in mol.GetAtomWithIdx(group.center).GetNeighbors())
                             for group in groups):
        return ''
    text = ring_parent_name(copy, Chem, lambda _skeleton, kind: kind == 'linear-phane', onium_groups=groups)
    text = _aminium_words(text) if 'phan' in text else ''
    return text if text != name else ''


def _forms(mol, marks):
    """The Kekule forms that place 'ium' on either nitrogen atom of an azolium N-C-N unit."""
    forms = [marks]
    for i, mark in marks.items():
        atom = mol.GetAtomWithIdx(i)
        if mark != RING_ONIUM or atom.GetAtomicNum() != 7 or not atom.GetIsAromatic():
            continue
        for middle in atom.GetNeighbors():
            for other in middle.GetNeighbors() if middle.GetIsAromatic() and middle.GetAtomicNum() == 6 else ():
                k = other.GetIdx()
                if (k != i and other.GetAtomicNum() == 7 and other.GetIsAromatic() and not other.GetFormalCharge()
                        and other.GetDegree() + other.GetTotalNumHs() == 3 and len(forms) < 8):
                    forms += [{**{j: m for j, m in form.items() if j != i}, k: mark} for form in forms if k not in form]
    return forms


def with_chain_marks(mol, Chem, root, blocked):
    """The molecule with marks on the cationic ring and chain atoms of a branch that a phane could state.

    P-73.6 and P-73.4: ...-6-aza-...phan-6-ium-1-yl, where the chain passes through NH2(+) or NR2(+).
    """
    from .branch_rules import collect_subtree
    from .ring_onium_names import with_onium_marks

    atoms = frozenset(collect_subtree(mol, root, blocked))
    chain = [i for i in atoms if _chain_onium(mol.GetAtomWithIdx(i))]
    marked = with_onium_marks(mol, Chem, atoms) if any(
        mol.GetAtomWithIdx(i).GetFormalCharge() > 0 and mol.GetAtomWithIdx(i).IsInRing() for i in atoms) else None
    if not chain:
        return marked or mol
    copy = marked or Chem.Mol(mol)
    for i in chain:
        copy.GetAtomWithIdx(i).SetBoolProp(RING_ONIUM, True)
    return copy


def cationic_phane_arm(mol, Chem, start):
    """(host, ring atom, prefix) of the unbranched phane with a cationic centre in an arm seen from ``start``, or None."""
    from .ring_parents import linear_phane_prefix

    if mol.GetRingInfo().NumRings() < 4:
        return None
    for atom in mol.GetAtoms():
        if atom.GetFormalCharge() <= 0 or nitro_charge(atom) or azido_or_diazo_atom(atom) or atom.GetIdx() == start:
            continue
        path = Chem.GetShortestPath(mol, start, atom.GetIdx())
        for host, root in zip(path, path[1:]):
            if mol.GetAtomWithIdx(root).IsInRing() and not mol.GetBondBetweenAtoms(host, root).IsInRing():
                text = linear_phane_prefix(mol, Chem, root, host)[0]
                if '-ium' in text:
                    return host, root, text
                break
    return None


def _chain_onium(atom):
    """N, P or As with four single bonds, two or more of them to skeletal atoms."""
    return (atom.GetFormalCharge() == 1 and atom.GetAtomicNum() in (7, 15, 33) and not atom.IsInRing()
            and atom.GetTotalValence() == 4 and atom.GetTotalDegree() == 4 and atom.GetDegree() > 1
            and not atom.GetNumRadicalElectrons() and not atom.GetIsotope())
