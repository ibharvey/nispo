"""P-93.1.2 and P-93.1.3: names for native OR and AND stereo groups.

A group states that a molecule is one member (OR) or a mixture of both members
(AND) of a pair that differs in all the group's centres. Both members are named;
the one with R at the first chirality centre cited is written. ``rel`` or
``rac`` stands for a group of every chirality centre, and otherwise the group's
own descriptors are marked, as R* and S* or as RS and SR. Everything not covered
gives no name, so that no member is ever asserted as the absolute one.
"""
import re

_DESCRIPTOR = re.compile(r"(?<=[(,])((?:\d+(?:\^\d+)?[a-z]?['′]*)?(?:\(\d+[a-z]?['′]*\))?)([RSrs])(?=[,)])")


def _members(mol, Chem):
    """(kind, one member, the other, whether every centre belongs to the group)."""
    from .input_stereochemistry import _source_has_relative_flag

    kinds = Chem.StereoGroupType
    groups = [group for group in mol.GetStereoGroups() if group.GetGroupType() != kinds.STEREO_ABSOLUTE]
    if len(groups) != 1 or _source_has_relative_flag(mol):
        return None
    # RDKit 2024.9.6, the oldest release tested, has no GetBonds; there the test of the bonds below serves.
    if getattr(groups[0], 'GetBonds', tuple)():
        return None
    tetrahedral = {Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW}
    centres = {atom.GetIdx() for atom in mol.GetAtoms() if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    chosen = {atom.GetIdx() for atom in groups[0].GetAtoms()}
    if not chosen or not chosen <= centres or any(
            mol.GetAtomWithIdx(i).GetChiralTag() not in tetrahedral for i in centres) or any(
            str(bond.GetStereo()).startswith('STEREOATROP') for bond in mol.GetBonds()):
        return None
    first = Chem.RWMol(mol)
    first.SetStereoGroups([])
    first = first.GetMol()
    if first.HasProp('_CXSMILES_Data'):
        first.ClearProp('_CXSMILES_Data')
    second = Chem.Mol(first)
    for i in chosen:
        second.GetAtomWithIdx(i).InvertChirality()
    for member in (first, second):
        Chem.AssignStereochemistry(member, cleanIt=True, force=True)
    if any(first.GetAtomWithIdx(i).GetChiralTag() not in tetrahedral for i in chosen):
        return None
    kind = 'rel' if groups[0].GetGroupType() == kinds.STEREO_OR else 'rac'
    return kind, first, second, chosen == centres


def enhanced_stereo_name(mol, Chem, name_member):
    """The rel-, rac-, R*/S* or RS/SR name of a molecule with one such group, or ''."""
    if not mol.GetStereoGroups():
        return ''
    members = _members(mol, Chem)
    if members is None:
        return ''
    kind, first, second, complete = members
    if Chem.MolToSmiles(first) == Chem.MolToSmiles(second):
        return name_member(first)  # A meso compound is its own mirror image.
    names = [name_member(first), name_member(second)]
    if not all(names):
        return ''
    if complete:
        leading = [next((m[2] for m in _DESCRIPTOR.finditer(name) if m[2] in 'RS'), '') for name in names]
        preferred = [name for name, code in zip(names, leading) if code == 'R']
        return f'{kind}-{min(preferred)}' if preferred and all(leading) else ''
    # The two names must agree in everything but the group's own descriptors.
    if len({_DESCRIPTOR.sub(r'\1*', name) for name in names}) != 1:
        return ''
    codes = [[m[2] for m in _DESCRIPTOR.finditer(name)] for name in names]
    changed = [k for k, pair in enumerate(zip(*codes)) if pair[0] != pair[1]]
    size = next(len(group.GetAtoms()) for group in mol.GetStereoGroups()
                if group.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE)
    if len(changed) != size or any(code in 'rs' for row in codes for k, code in enumerate(row) if k in changed):
        return ''
    name = names[0] if codes[0][changed[0]] == 'R' else names[1]
    count = iter(range(len(codes[0])))
    marks = {'R': 'R*', 'S': 'S*'} if kind == 'rel' else {'R': 'RS', 'S': 'SR'}
    return _DESCRIPTOR.sub(lambda m: m[1] + (marks[m[2]] if next(count) in changed else m[2]), name)
