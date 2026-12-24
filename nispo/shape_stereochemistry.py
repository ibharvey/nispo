"""Configurations that only coordinates or a wedged axis can state.

P-92.1.2 and P-93.4 to P-93.5: axes of allenes, cumulenes, ring alkylidenes and
hindered biaryls (M, P, or m, p when the ligands differ in configuration only),
the ends of cumulenes with an odd number of double bonds and of double bonds on
rings (E, Z, seqCis, seqTrans), the planes of phanes, and helicenes. Each unit is
read once from the input and kept as a property of its atoms or bonds, which
survives the copies and fragments made while naming.

CIP ranks are taken from RDKit's labeller. A cumulene is labelled on a graph in
which its two ends are joined directly, since the ligands of each end are the same.
"""
from __future__ import annotations

from math import atan2, degrees

SHAPE = '_NispoShape'
_BOND_CODES = {'E': 'E', 'Z': 'Z', 'e': 'seqTrans', 'z': 'seqCis'}
_AXIS_CODES = {'E': 'M', 'Z': 'P', 'e': 'm', 'z': 'p'}
_HELIX_LIGANDS = {6, 7, 8, 9, 16, 17, 35, 53}


def _minus(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _length(a):
    return _dot(a, a) ** 0.5


def _torsion(points):
    """Signed dihedral in degrees, positive when the far bond is turned clockwise."""
    a, b, c, d = points
    first, axis, last = _minus(b, a), _minus(c, b), _minus(d, c)
    m, n = _cross(first, axis), _cross(axis, last)
    return degrees(atan2(_dot(_cross(m, n), axis) / (_length(axis) or 1), _dot(m, n)))


def cumulene_path(mol, Chem, bond):
    """The atoms of the whole run of cumulated double bonds that holds a bond."""
    path = [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]
    for _ in range(2):
        while True:
            atom = mol.GetAtomWithIdx(path[-1])
            if atom.GetDegree() != 2 or atom.GetAtomicNum() != 6:
                break
            other = next(b for b in atom.GetBonds() if b.GetOtherAtomIdx(path[-1]) != path[-2])
            if other.GetBondType() != Chem.BondType.DOUBLE or other.GetOtherAtomIdx(path[-1]) in path:
                break
            path.append(other.GetOtherAtomIdx(path[-1]))
        path.reverse()
    return path


def shape_bonds(mol, Chem):
    """(first atom, last atom, descriptor) of every double bond, cumulene or axis read from the shape."""
    rows = {}
    for bond in mol.GetBonds():
        if bond.HasProp(SHAPE):
            double = bond.GetBondType() == Chem.BondType.DOUBLE
            path = cumulene_path(mol, Chem, bond) if double else [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]
            rows[frozenset((path[0], path[-1]))] = (path[0], path[-1], bond.GetProp(SHAPE))
    return list(rows.values())


def shape_atoms(mol):
    """Atom index to R, S, r, s of a centre, or to M, P, m, p of a plane, as read from the shape."""
    return {atom.GetIdx(): atom.GetProp(SHAPE) for atom in mol.GetAtoms() if atom.HasProp(SHAPE)}


def helix_presentation(mol, name):
    """P-93.5.6: the turn of a helix stands alone before the name."""
    turn = mol.GetProp(SHAPE) if mol.HasProp(SHAPE) else ''
    return f'({turn})-{name}' if turn and name and name[0].isalnum() else name


def has_shape(mol):
    return mol.HasProp(SHAPE)


def with_shape(mol, Chem):
    """The molecule itself, or a copy that carries the configurations its shape shows."""
    if mol.HasProp(SHAPE):
        return mol
    solid = mol.GetNumConformers() and mol.GetConformer().Is3D()
    if not solid and not any(b.GetStereo() in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)
                             for b in mol.GetBonds()):
        return mol
    graph = Chem.Mol(mol)
    points = [tuple(p) for p in graph.GetConformer().GetPositions()] if solid else None
    if points and len({tuple(round(x, 2) for x in p) for p in points}) != len(points):
        return mol
    found = _labels(graph, Chem, points)
    if points:
        found[0].update({i: code for i, code in _planes(graph, Chem, points).items() if i not in found[0]})
    turn = _helix(graph, points) if points else ''
    if not any(found) and not turn:
        return mol
    atoms, bonds = found
    for i, code in atoms.items():
        graph.GetAtomWithIdx(i).SetProp(SHAPE, code)
    if points and atoms:
        # Writers that look for native marks find those of the shaped centres too.
        tagged = Chem.Mol(graph)
        Chem.AssignAtomChiralTagsFromStructure(tagged, replaceExistingTags=False)
        for i, code in atoms.items():
            if code in 'RSrs':
                graph.GetAtomWithIdx(i).SetChiralTag(tagged.GetAtomWithIdx(i).GetChiralTag())
    for i, code in bonds.items():
        bond = graph.GetBondWithIdx(i)
        path = cumulene_path(graph, Chem, bond) if bond.GetBondType() == Chem.BondType.DOUBLE else [
            bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]
        for a, b in zip(path, path[1:]):
            graph.GetBondBetweenAtoms(a, b).SetProp(SHAPE, code)
    graph.SetProp(SHAPE, turn)
    return graph


def _label(graph, Chem):
    from rdkit.Chem import rdCIPLabeler

    for item in (*graph.GetAtoms(), *graph.GetBonds()):
        item.ClearProp('_CIPCode')
    try:
        rdCIPLabeler.AssignCIPLabels(graph, maxRecursiveIterations=1_000_000)
    except (ValueError, RuntimeError):
        return False
    return True


def _labels(graph, Chem, points):
    """Descriptors by atom and by bond index that the plain SMILES does not already state."""
    plain = Chem.Mol(graph)
    for atom in plain.GetAtoms():
        atom.SetAtomMapNum(0)
    stated = {b.GetIdx() for b in graph.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE}
    source = Chem.RWMol(plain)
    axes, removed = {}, []
    if points:
        Chem.AssignAtomChiralTagsFromStructure(source, replaceExistingTags=False)
        seen = set()
        for bond in graph.GetBonds():
            if bond.GetBondType() != Chem.BondType.DOUBLE or bond.GetIdx() in stated or bond.GetIsAromatic():
                continue
            path = cumulene_path(graph, Chem, bond)
            ends = frozenset((path[0], path[-1]))
            if ends in seen or len(ends) < 2:
                continue
            seen.add(ends)
            rings = graph.GetRingInfo()
            if len(path) == 2 and rings.NumBondRings(bond.GetIdx()) and rings.MinBondRingSize(bond.GetIdx()) < 8:
                continue
            ligands = []
            for end, following in ((path[0], path[1]), (path[-1], path[-2])):
                atom = graph.GetAtomWithIdx(end)
                around = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != following]
                if atom.GetAtomicNum() not in (6, 7, 14, 32) or not 1 <= len(around) <= 2 or (
                        atom.GetAtomicNum() != 7 and len(around) + atom.GetTotalNumHs() != 2):
                    break
                ligands.append(around[0])
            if len(ligands) != 2 or len({*ligands, *path}) != len(path) + 2:
                continue
            turn = _torsion([points[i] for i in (ligands[0], path[0], path[-1], ligands[1])])
            axis = len(path) % 2 == 1
            if axis and not 20 < abs(turn) < 160 or not axis and 70 < abs(turn) < 110:
                continue  # Too flat or too skewed to show a configuration.
            if len(path) > 2:
                for a, b in zip(path, path[1:]):
                    source.RemoveBond(a, b)
                source.AddBond(path[0], path[-1], Chem.BondType.DOUBLE)
                removed.extend(path[1:-1])
            else:
                same = plain.GetBondWithIdx(bond.GetIdx())
                same.SetStereoAtoms(*(ligands if same.GetBeginAtomIdx() == path[0] else ligands[::-1]))
                same.SetStereo(Chem.BondStereo.STEREOCIS if abs(turn) < 90 else Chem.BondStereo.STEREOTRANS)
            made = source.GetBondBetweenAtoms(path[0], path[-1])
            made.SetIntProp('_unit', bond.GetIdx())
            first, last = ligands if made.GetBeginAtomIdx() == path[0] else ligands[::-1]
            made.SetStereoAtoms(first, last)
            near = turn > 0 if axis else abs(turn) < 90
            made.SetStereo(Chem.BondStereo.STEREOCIS if near else Chem.BondStereo.STEREOTRANS)
            axes[bond.GetIdx()] = axis
    # Atoms are labelled on the graph as given when that is enough for them.
    full = plain
    if points:
        Chem.AssignAtomChiralTagsFromStructure(full, replaceExistingTags=False)
    for item in source.GetAtoms():
        item.SetIntProp('_unit', item.GetIdx())
    for i in sorted(set(removed), reverse=True):
        source.RemoveAtom(i)
    joined = source.GetMol()
    joined.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(joined)
    if not _label(full, Chem) or not _label(joined, Chem):
        return {}, {}
    atoms, bonds = {}, {}
    # A centre whose branches differ only by an axis: M ranks above P, where the
    # joined graph ranked Z above E, and a mirror image leaves the centre as it is.
    turned = {'R': 's', 'S': 'r'} if any(axes.values()) else {}
    for atom in joined.GetAtoms():
        if atom.HasProp('_CIPCode') and atom.GetProp('_CIPCode') in 'RSrs':
            code = atom.GetProp('_CIPCode')
            atoms[atom.GetIntProp('_unit')] = turned.get(code, code)
    for atom in full.GetAtoms():
        if atom.HasProp('_CIPCode') and atom.GetProp('_CIPCode') in 'RSrs':
            atoms[atom.GetIdx()] = atom.GetProp('_CIPCode')
    for bond in joined.GetBonds():
        if bond.HasProp('_unit') and bond.HasProp('_CIPCode'):
            unit = bond.GetIntProp('_unit')
            code = (_AXIS_CODES if axes[unit] else _BOND_CODES).get(bond.GetProp('_CIPCode'))
            if code:
                bonds[unit] = code
    for bond in full.GetBonds():
        if str(bond.GetStereo()).startswith('STEREOATROP') and bond.HasProp('_CIPCode') and (
                bond.GetProp('_CIPCode') in 'MPmp'):
            bonds[bond.GetIdx()] = bond.GetProp('_CIPCode')
    known = {a.GetIdx() for a in graph.GetAtoms() if int(a.GetChiralTag())}
    if not bonds and not atoms.keys() - known:
        return {}, {}
    return atoms, bonds


def _substituents(mol, atom, source, seen):
    """(atomic number, atom, whether it is a duplicate) of each substituent, hydrogens included."""
    item = mol.GetAtomWithIdx(atom)
    rows = []
    for bond in item.GetBonds():
        other = bond.GetOtherAtomIdx(atom)
        if other != source:
            rows.append((_number(mol, other), other, other in seen))
        if not bond.GetIsAromatic():
            rows.extend([(_number(mol, other), other, True)] * (round(bond.GetBondTypeAsDouble()) - 1))
    if item.GetIsAromatic() and item.GetAtomicNum() == 6:
        rows.append((6, atom, True))
    rows.extend([(1, None, True)] * item.GetTotalNumHs())
    return rows


def _spheres(mol, root, parent, codes, depth=14, limit=4000):
    """Atomic numbers, isotopes and configurations of a ligand, sphere by sphere (P-92.1.4)."""
    level = [(root, frozenset((parent, root)), parent)]
    numbers = [((_number(mol, root),),)]
    marks = [((mol.GetAtomWithIdx(root).GetIsotope(), codes.get(root, 0)),)]
    for _ in range(depth):
        following, row, notes = [], [], []
        for atom, seen, source in level:
            order = []
            for number, other, copy in _substituents(mol, atom, source, seen):
                beyond = () if copy else tuple(sorted(
                    -n for n, _, _ in _substituents(mol, other, atom, seen | {other})))
                # The closing zero ranks a longer set above its own beginning.
                order.append((-number, copy, (*beyond, 0), -codes.get(other, 0) if not copy else 0,
                              -1 if other is None else other))
            order.sort()
            row.append(tuple(-entry[0] for entry in order))
            notes.append(tuple((0, 0) if copy else (mol.GetAtomWithIdx(other).GetIsotope(), -code)
                               for _, copy, _, code, other in order))
            following.extend((other, seen | {other}, atom) for _, copy, _, _, other in order if not copy)
        numbers.append(tuple(row))
        marks.append(tuple(notes))
        level = following
        if not level or len(level) > limit:
            break
    return numbers, marks


def _number(mol, i):
    return mol.GetAtomWithIdx(i).GetAtomicNum()


def _rank(mol, ligands, codes):
    """(ligands in falling rank with ties grouped, whether only configurations told them apart)."""
    keys = {}
    for root, parent in ligands:
        keys[root, parent] = _spheres(mol, root, parent, codes)
    order = sorted(ligands, key=lambda row: keys[row], reverse=True)
    groups = []
    for row in order:
        if groups and keys[groups[-1][0]] == keys[row]:
            groups[-1].append(row)
        else:
            groups.append([row])
    plain = {tuple(map(tuple, keys[row][0])) for row in ligands}
    return groups, len(groups) > 1 and len(plain) == 1


def _planes(graph, Chem, points):
    """M, P, m, p of each ring plane held by a bridge, by the ring atom the pilot atom leads to.

    P-92.1.2.1.3: the plane holds the ring and the atoms attached to it. The pilot
    atom is the first atom of the bridge outside the plane, next to the attached atom
    of higher rank, and the turn is seen from it along that attached atom, the ring
    atom and its higher neighbour.
    """
    codes, info, labels = {}, graph.GetRingInfo(), None
    for ring in info.AtomRings():
        if len(ring) not in (5, 6) or not all(graph.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        plane = set(ring)
        outside = {i: [n.GetIdx() for n in graph.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in plane]
                   for i in ring}
        bridge = _bridge(graph, plane, outside, ring)
        if not bridge:
            continue
        if labels is None:
            labels = _configurations(graph, Chem)
        ends = {}
        for attached, pilot in ((bridge[0], bridge[1]), (bridge[-1], bridge[-2])):
            held = [i for i in ring if attached in outside[i]]
            if len(held) == 1:
                ends[pilot, held[0]] = attached
        if not ends:
            continue
        ranked, _ = _rank(graph, sorted({(attached, None) for attached in ends.values()}), labels)
        chosen = {attached for attached, _ in ranked[0]}
        results = {}
        for (pilot, held), attached in ends.items():
            if attached not in chosen:
                continue
            place = ring.index(held)
            order, only = _rank(graph, [(ring[place - 1], held), (ring[(place + 1) % len(ring)], held)], labels)
            turn = _torsion([points[i] for i in (pilot, attached, held, order[0][0][0])])
            if len(order) == 2 and 15 < abs(turn) < 165:
                code = 'P' if turn > 0 else 'M'
                results[held] = code.lower() if only else code
        if results and len(set(results.values())) == 1:
            codes[min(results)] = next(iter(results.values()))
    return codes


def _configurations(graph, Chem):
    copy = Chem.Mol(graph)
    _label(copy, Chem)
    return {a.GetIdx(): {'R': 2, 'S': 1}[a.GetProp('_CIPCode')] for a in copy.GetAtoms()
            if a.HasProp('_CIPCode') and a.GetProp('_CIPCode') in 'RS'}


def _bridge(graph, plane, outside, ring):
    """Atoms of the shortest chain that ties two non-adjacent atoms of the plane, or ()."""
    best = ()
    size = len(ring)
    for x, a in enumerate(ring):
        for b in ring[x + 2:]:
            if min(ring.index(b) - x, size - ring.index(b) + x) < 2:
                continue
            for start in outside[a]:
                goals, before, queue = set(outside[b]), {start: None}, [start]
                for atom in queue:
                    if atom in goals:
                        path = []
                        while atom is not None:
                            path.append(atom)
                            atom = before[atom]
                        if 3 <= len(path) <= 14 and (not best or len(path) < len(best)):
                            best = tuple(path)
                        break
                    for n in graph.GetAtomWithIdx(atom).GetNeighbors():
                        if n.GetIdx() not in plane and n.GetIdx() not in before:
                            before[n.GetIdx()] = atom
                            queue.append(n.GetIdx())
    return best


def _helix(graph, points):
    """M or P of an ortho-fused helix, from the turn of its inner edge.

    Only one-atom substituents are allowed: with them the helix stays the parent,
    so that its descriptor belongs in front of the whole name.
    """
    from rdkit import Chem

    rings = graph.GetRingInfo().AtomRings()
    if len(rings) < 5 or any(
            not a.GetIsAromatic() and (a.GetAtomicNum() not in _HELIX_LIGANDS or sum(
                n.GetAtomicNum() > 1 for n in a.GetNeighbors()) != 1) for a in graph.GetAtoms() if a.GetAtomicNum() > 1):
        return ''
    joined = {i: [j for j in range(len(rings)) if i != j and len(set(rings[i]) & set(rings[j])) == 2]
              for i in range(len(rings))}
    tips = [i for i, row in joined.items() if len(row) == 1]
    if len(tips) != 2 or any(len(row) > 2 for row in joined.values()):
        return ''
    first, last = (set(rings[i]) for i in tips)
    inner = min((Chem.GetShortestPath(graph, a, b) for a in first for b in last), key=len)
    if len(inner) < 4:
        return ''
    turn = sum(_torsion([points[i] for i in inner[k:k + 4]]) for k in range(len(inner) - 3))
    return ('P' if turn > 0 else 'M') if abs(turn) > 30 else ''
