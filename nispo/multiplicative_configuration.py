"""Configurations in multiplicative names (P-15.3.0, P-51.3 and P-93.6).

The constitution is named first, on a copy without configurations. Each unit
is then named again as a fragment whose centres are set so that they carry the
labels they have in the whole molecule. The labels at the front of the unit
name are cited once per unit, with primes. A label inside a substituent of the
unit stays there, so it has to be the same in every unit. Labels on the linker
are cited in front of its own segments. Every label of the molecule must find
a place, otherwise no name is written.
"""
from __future__ import annotations

import re
from itertools import product

_FRONT = re.compile(r"\((?:\d+'*[a-z]?'*[RSEZrs],?)+\)-")
_MAX_CENTRES = 6


class Labels(tuple):
    """The rows of `labels_of` with the molecule that has the configurations."""

    source = None

    @classmethod
    def of(cls, mol, Chem):
        rows = labels_of(mol, Chem)
        if rows is None:
            return None
        found = cls(rows)
        found.source = mol
        return found


def labels_of(mol, Chem):
    """({atom: label}, {atom pair: label}), or None when a centre has no label."""
    from rdkit.Chem import rdCIPLabeler

    copy = Chem.Mol(mol)
    for item in (*copy.GetAtoms(), *copy.GetBonds()):
        if item.HasProp('_CIPCode'):
            item.ClearProp('_CIPCode')
    try:
        rdCIPLabeler.AssignCIPLabels(copy, maxRecursiveIterations=1_000_000)
    except (ValueError, RuntimeError):
        return None
    atoms, bonds = {}, {}
    for atom in copy.GetAtoms():
        if int(atom.GetChiralTag()):
            if not atom.HasProp('_CIPCode') or atom.GetProp('_CIPCode') not in {'R', 'S', 'r', 's'}:
                return None
            atoms[atom.GetIdx()] = atom.GetProp('_CIPCode')
    for bond in copy.GetBonds():
        if int(bond.GetStereo()) > 1:
            if not bond.HasProp('_CIPCode') or bond.GetProp('_CIPCode') not in {'E', 'Z'}:
                return None
            bonds[frozenset((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))] = bond.GetProp('_CIPCode')
    return atoms, bonds


def configured_fragment(fragment, Chem, atoms, bonds):
    """SMILES of a flat fragment whose centres carry exactly the given labels, or ''."""
    if len(atoms) + len(bonds) > _MAX_CENTRES:
        return ''
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    shapes = (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)
    pairs = [tuple(sorted(pair)) for pair in bonds]
    ends = []
    for a, b in pairs:
        near = [min((n.GetIdx() for n in fragment.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() != y), default=None)
                for x, y in ((a, b), (b, a))]
        if None in near:
            return ''
        ends.append(near)
    for choice in product(*([tags] * len(atoms) + [shapes] * len(pairs))):
        copy = Chem.Mol(fragment)
        for idx, tag in zip(atoms, choice):
            copy.GetAtomWithIdx(idx).SetChiralTag(tag)
        for (a, b), near, shape in zip(pairs, ends, choice[len(atoms):]):
            bond = copy.GetBondBetweenAtoms(a, b)
            first, last = near if bond.GetBeginAtomIdx() == a else near[::-1]
            bond.SetStereoAtoms(first, last)
            bond.SetStereo(shape)
        if labels_of(copy, Chem) != (atoms, bonds):
            continue
        Chem.SetDoubleBondNeighborDirections(copy)
        smiles = Chem.MolToSmiles(copy)
        written = Chem.MolFromSmiles(smiles)
        found = labels_of(written, Chem) if written is not None else None
        # The text must hold every configuration, whatever the atom order.
        if found is not None and all(sorted(a.values()) == sorted(b.values()) for a, b in zip(found, (atoms, bonds))):
            return smiles
    return ''


def split_front(name):
    """(rows of (locant, label), rest) of a name with descriptors at the front."""
    match = _FRONT.match(name)
    if match is None:
        return (), name
    rows = re.findall(r"(\d+'*[a-z]?'*)([RSEZrs])", match[0])
    return tuple(rows), name[match.end():]


def _locant_order(locant):
    match = re.match(r"(\d*)('*)([a-z]?)('*)", locant)
    return int(match[1] or 0), match[3], len(match[2] + match[4])


_PRIORITY = {label: rank for rank, label in enumerate('ZERSrs')}


def joined_front(fronts, interchangeable):
    """The descriptors of all units with primes, or None when the primes are not settled."""
    if len(set(fronts)) > 1:
        # E and Z units differ as parents; only mirror-image centres are joined.
        if not interchangeable or len({tuple(row for row in rows if row[1] in 'EZ') for rows in fronts}) > 1:
            return None
        # P-14.4: the lower locants go to the Z and R labels.
        fronts = sorted(fronts, key=lambda rows: [(_locant_order(loc), _PRIORITY[label]) for loc, label in rows])
    rows = [(loc + "'" * k, label) for k, front in enumerate(fronts) for loc, label in front]
    if not rows:
        return ''
    rows.sort(key=lambda row: (_locant_order(row[0]), row[1]))
    return f'({",".join(loc + label for loc, label in rows)})-'


class Linker:
    """The labels of the linker atoms and the record of those already cited."""

    def __init__(self, atoms, bonds):
        self.atoms, self.bonds, self.cited = atoms, bonds, set()

    def write(self, mol, unit, located, members):
        """The segment name with the labels of its own atoms in front, or ''."""
        atoms = {i: d for i, d in self.atoms.items() if i in members}
        bonds = {pair: d for pair, d in self.bonds.items() if pair <= members}
        if not atoms and not bonds:
            return unit
        rows = []
        for idx, label in atoms.items():
            if located.get(idx) is None:
                return ''
            rows.append((located[idx], label))
        placed = self._chain_bonds(unit, located, bonds) if len(bonds) > 1 else None
        if placed:
            rows += placed
            bonds, done = {}, set(bonds)
        else:
            done = set(bonds)
        for pair, label in bonds.items():
            place = (['1'] if re.search(r'(?:ethene|cyclo[a-z]+ene)-', unit) else re.findall(r'-(\d+)-ene-', unit))
            if len(bonds) != 1 or len(place) != 1 or sum(
                    b.GetBondTypeAsDouble() == 2 and not b.GetIsAromatic() and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= members
                    and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in pair) for b in mol.GetBonds()) != 1:
                return ''
            rows.append((place[0], label))
        self.cited |= set(atoms) | done
        rows.sort(key=lambda row: _locant_order(row[0]))
        return f'({",".join(loc + label for loc, label in rows)})-{unit}'

    @staticmethod
    def _chain_bonds(unit, located, bonds):
        """[(locant, label)] of the double bonds of a polyene chain, whose locants the ending lists, or ()."""
        ending = re.search(r'-(\d+(?:,\d+)+)-[a-z]+ene-[\d,]+-[a-z]+yl$', unit)
        if ending is None:
            return ()
        rows = []
        for pair, label in bonds.items():
            ends = [str(located.get(i) or '') for i in pair]
            if not all(end.isdigit() for end in ends):
                return ()
            low, high = sorted(map(int, ends))
            if high != low + 1 or str(low) not in ending[1].split(','):
                return ()
            rows.append((str(low), label))
        return rows

    def low_labels(self, located):
        """P-14.4 (j): the locants of the labels in a numbering, Z before E and R before S."""
        rows = [(_locant_order(str(located[i])), _PRIORITY[d]) for i, d in self.atoms.items() if located.get(i)]
        rows += [(min(_locant_order(str(located[i])) for i in pair), _PRIORITY[d]) for pair, d in self.bonds.items()
                 if all(located.get(i) for i in pair)]
        return sorted(loc for loc, _ in rows), [rank for _loc, rank in sorted(rows)]

    def complete(self):
        return self.cited == set(self.atoms) | set(self.bonds)
