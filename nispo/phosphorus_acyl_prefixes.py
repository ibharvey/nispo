"""Typed P-67.1.4.1.1.5 P(V) acyl prefixes with chalcogen ligands.

This is a subordinate-group writer, not a whole-molecule principal selector.
P-C/P-H and non-single attachment operations retain their distinct acid parents.
"""

from dataclasses import dataclass

from .branch_rules import collect_subtree
from .component_mapping import _general_branch_stereo_is_cited, mapped_branch, mapped_general_branch
from .formatting import enclose_name_unit
from .prefix_sequences import PrefixUnit, mononuclear_prefix_sequence, prefix_alphabetization_key
from .stereochemistry import assigned_atom_stereochemistry


_ENDING = {8: 'phosphoryl', 16: 'phosphorothioyl',
           34: 'phosphoroselenoyl', 52: 'phosphorotelluroyl'}
_TERMINAL = {8: 'hydroxy', 16: 'sulfanyl', 34: 'selanyl', 52: 'tellanyl'}
_RETAINED_OXY = frozenset({'methoxy','ethoxy','propoxy','butoxy','phenoxy','tert-butoxy'})


@dataclass(frozen=True, slots=True)
class PhosphorusAcylPrefix:
    name: str
    phosphorus: int
    terminal_chalcogen: int
    ligand_atoms: tuple[frozenset[int], ...]
    atoms: frozenset[int]
    rule: str = 'P-67.1.4.1.1.5/P-16.3.6(a)/P-16.5.1.3.1'


def phosphorus_acyl_prefix(mol, Chem, idx, blocked):
    """Prove P(=X)(YR)(ZR)– with disjoint mapped ligand components."""
    atom = mol.GetAtomWithIdx(idx)
    bond = mol.GetBondBetweenAtoms(idx, blocked)
    if (atom.GetAtomicNum() != 15 or atom.IsInRing() or atom.GetFormalCharge()
            or atom.GetNumRadicalElectrons() or atom.GetIsotope()
            or atom.GetTotalValence() != 5 or atom.GetTotalNumHs(includeNeighbors=True)
            or bond is None or bond.GetBondType() != Chem.BondType.SINGLE):
        return None
    neighbors = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1 and n.GetIdx() != blocked]
    oxo = [n for n in neighbors if n.GetAtomicNum() in _ENDING
           and mol.GetBondBetweenAtoms(idx,n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE
           and sum(a.GetAtomicNum() > 1 for a in n.GetNeighbors()) == 1
           and n.GetTotalValence() == 2 and not n.GetTotalNumHs(includeNeighbors=True)]
    if len(oxo) != 1 or len(neighbors) != 3:
        return None
    terminal = oxo[0]
    if any(second.GetAtomicNum() == 15 and second.GetIdx() != idx for n in neighbors
           if n.GetAtomicNum() == 8 for second in n.GetNeighbors()):
        # P-67.2.6 (2): the chain of phosphorus atoms is the parent of the prefix.
        from .branch.functional_groups import _phosphoxanyl
        name = _phosphoxanyl(mol, atom, blocked) if not int(atom.GetChiralTag()) else ''
        if name:
            arms = tuple(frozenset(collect_subtree(mol, n.GetIdx(), idx))
                         for n in neighbors if n.GetIdx() != terminal.GetIdx())
            return PhosphorusAcylPrefix(name, idx, terminal.GetIdx(), arms,
                                        frozenset({idx, terminal.GetIdx()}).union(*arms))
    if terminal.GetIsotope() or terminal.GetFormalCharge() or terminal.GetNumRadicalElectrons():
        return None
    units, roles, owned = [], [], {idx,terminal.GetIdx()}
    for ligand in neighbors:
        root = ligand.GetIdx()
        if root == terminal.GetIdx():
            continue
        number = ligand.GetAtomicNum()
        if (number not in _TERMINAL or ligand.IsInRing() or ligand.GetFormalCharge()
                or ligand.GetIsotope() or ligand.GetNumRadicalElectrons()
                or int(ligand.GetChiralTag()) or ligand.GetTotalValence() != 2
                or any(n.GetAtomicNum() == 1 and n.GetIsotope() for n in ligand.GetNeighbors())
                or mol.GetBondBetweenAtoms(idx,root).GetBondType() != Chem.BondType.SINGLE):
            return None
        distal = [n.GetIdx() for n in ligand.GetNeighbors() if n.GetAtomicNum() > 1 and n.GetIdx() != idx]
        if not distal:
            if ligand.GetTotalNumHs(includeNeighbors=True) != 1:
                return None
            text, atoms, nature = _TERMINAL[number], frozenset({root}), 'simple'
        else:
            if len(distal) != 1 or ligand.GetTotalNumHs(includeNeighbors=True):
                return None
            if number == 8 and mol.GetAtomWithIdx(distal[0]).GetAtomicNum() == 15:
                # P-67.2.2: a condensed acid is cited as a phosphoryl ligand.
                inner = phosphorus_acyl_prefix(mol, Chem, distal[0], root)
                if inner is None or inner.atoms & owned:
                    return None
                text = (inner.name if inner.name == 'phosphono'
                        else enclose_name_unit(inner.name)) + 'oxy'
                atoms = inner.atoms | {root}
                units.append(PrefixUnit(text, 'compound'))
                roles.append(frozenset(atoms))
                owned.update(atoms)
                continue
            from .group14_mononuclear_methods import _carbon_organyl
            carbon_atoms = _carbon_organyl(mol,distal[0],root)
            general = carbon_atoms is None and number == 8 and mol.GetAtomWithIdx(distal[0]).GetAtomicNum() == 6
            if general:
                # A nucleoside or other substituted alcohol residue.
                carbon_atoms = frozenset(collect_subtree(mol, distal[0], root))
                if idx in carbon_atoms:
                    return None
            if carbon_atoms is None or any(mol.GetAtomWithIdx(i).GetIsotope()
                    or mol.GetAtomWithIdx(i).GetFormalCharge()
                    or mol.GetAtomWithIdx(i).GetNumRadicalElectrons() for i in carbon_atoms):
                return None
            text, atoms = (mapped_general_branch if general else mapped_branch)(mol,Chem,root,idx)
            if number == 8 and text and not text.isalpha():
                from .branch.contracted_alkoxy import mapped_contracted_alkoxy
                contracted = mapped_contracted_alkoxy(mol, Chem, root, idx)
                if contracted is not None and contracted[1] == atoms:
                    text = contracted[0]
            if (not text or atoms != carbon_atoms | {root}
                    or not _general_branch_stereo_is_cited(mol, Chem, atoms, text)):
                return None
            nature = 'simple' if number == 8 and text in _RETAINED_OXY else 'compound'
        if atoms & owned or blocked in atoms:
            return None
        units.append(PrefixUnit(text,nature))
        roles.append(frozenset(atoms))
        owned.update(atoms)
    if len(units) != 2:
        return None
    if terminal.GetAtomicNum() == 8 and all(u.component == 'hydroxy' for u in units):
        name = 'phosphono'
    else:
        sequence = mononuclear_prefix_sequence(units)
        if sequence is not None:
            text = sequence.text
        else:
            # Two different ligands, at least one with nesting marks or a
            # configuration: P-14.5 order, each compound unit enclosed.
            keys = [prefix_alphabetization_key(unit.component) for unit in units]
            if keys[0] == keys[1]:
                return None
            first, second = (unit for _key, unit in sorted(zip(keys, units), key=lambda row: row[0]))
            text = ((first.component if first.nature == 'simple' else enclose_name_unit(first.component))
                    + enclose_name_unit(second.component))
        name = text + _ENDING[terminal.GetAtomicNum()]
    if int(atom.GetChiralTag()):
        descriptor = dict(assigned_atom_stereochemistry(mol, Chem, atom_order='idx')).get(idx)
        if descriptor not in {'R', 'S'}:
            return None
        name = f'({descriptor})-{name}'
    return PhosphorusAcylPrefix(name,idx,terminal.GetIdx(),tuple(roles),frozenset(owned))
