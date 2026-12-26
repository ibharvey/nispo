"""The descriptor of a hindered biaryl axis inside a component of the name (P-93.5.7).

A ring assembly that is the parent of the whole name gets its M or P from the
writers. An assembly that is an ester alcohol, an acid part or a substituent is
written here: the constitution is named without the axis, and the descriptor is
then cited with the lowest junction locant in front of the component that holds
the assembly, as in 2'-hydroxy[1,1'-binaphthalen]-2-yl acetate.
"""

from __future__ import annotations

import re

from .shape_stereochemistry import SHAPE, shape_atoms, shape_bonds

_ASSEMBLY = re.compile(r"\[(\d+[a-z]?)('*),(\d+[a-z]?)('*)-bi(?!cyclo|s\()")
_HEAD = re.compile(r"\(((?:\d+[a-z]*'*(?:[RSrsEZMPmp]|seqCis|seqTrans),?)+)\)-")
_LOCANT = re.compile(r"(\d+)([a-z]*?)('*)(?=[RSrsEZMPmp]|seq)")


def _ring_systems(mol):
    systems = []
    for ring in mol.GetRingInfo().AtomRings():
        joined = set(ring)
        for other in [s for s in systems if s & joined]:
            joined |= other
            systems.remove(other)
        systems.append(joined)
    return systems


def _is_sole_assembly_axis(mol, Chem, first, last):
    """Whether this bond is the only one between two ring systems of one kind."""
    systems = _ring_systems(mol)
    place = {i: n for n, system in enumerate(systems) for i in system}

    def kind(number):
        # Elements and links only: substituents do not change the component.
        fragment = Chem.RWMol()
        index = {i: fragment.AddAtom(Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum()))
                 for i in sorted(systems[number])}
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a in index and b in index:
                fragment.AddBond(index[a], index[b], Chem.BondType.SINGLE)
        return Chem.MolToSmiles(fragment)

    found = []
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in place and b in place and place[a] != place[b] and kind(place[a]) == kind(place[b]):
            found.append({a, b})
    return found == [{first, last}]


def _locant_order(descriptor):
    match = _LOCANT.match(descriptor)
    return (int(match[1]), match[2], len(match[3])) if match else (0, "", 0)


def _component_start(name, at):
    stack = []
    for i, mark in enumerate(name[:at]):
        if mark in "([{":
            stack.append(i)
        elif mark in ")]}" and stack:
            stack.pop()
    return stack[-1] + 1 if stack else name.rfind(" ", 0, at) + 1


def with_axis_descriptor(name, code):
    """Cite an axis descriptor in front of the only two-ring assembly of a name."""
    found = list(_ASSEMBLY.finditer(name.replace("′", "'")))
    if len(found) != 1:
        return ""
    match = found[0]
    lowest = min(((int(re.match(r"\d+", loc)[0]), loc, len(primes)), loc + primes)
                 for loc, primes in ((match[1], match[2]), (match[3], match[4])))[1]
    start = _component_start(name, match.start())
    descriptors = [lowest + code]
    rest = name[start:]
    head = _HEAD.match(rest)
    if head:
        descriptors += head[1].split(",")
        rest = rest[head.end():]
    text = f"({','.join(sorted(descriptors, key=_locant_order))})-"
    from .prefix_presentation import normalize_enclosing_marks

    return normalize_enclosing_marks(name[:start] + text + rest)


def biaryl_axis_name(mol, Chem, name_of):
    """The name of a molecule with one biaryl axis in a part that has no axial writer."""
    axes = shape_bonds(mol, Chem)
    if len(axes) != 1 or mol.GetStereoGroups() or mol.GetProp(SHAPE):
        return ""
    first, last, code = axes[0]
    axis = mol.GetBondBetweenAtoms(first, last)
    if (axis is None or axis.GetBondType() != Chem.BondType.SINGLE or axis.IsInRing()
            or not _is_sole_assembly_axis(mol, Chem, first, last)):
        return ""
    plain = Chem.Mol(mol)
    plain.GetBondBetweenAtoms(first, last).SetStereo(Chem.BondStereo.STEREONONE)
    plain.RemoveAllConformers()
    for item in (*plain.GetAtoms(), *plain.GetBonds()):
        item.ClearProp(SHAPE)
    plain.ClearProp(SHAPE)
    from .stereochemistry import assigned_atom_stereochemistry

    centres = dict(assigned_atom_stereochemistry(plain, Chem, include_pseudo=True))
    if any(centres.get(i) != label for i, label in shape_atoms(mol).items()):
        return ""  # A centre that depends on the axis needs a joint writer.
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(plain))
    name = name_of(plain) if plain is not None else ""
    return with_axis_descriptor(name, code) if name else ""
