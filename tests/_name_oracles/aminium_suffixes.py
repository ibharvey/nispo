"""Read '...aminiumyl' prefixes and '...aminoxylium' cations from the name alone.

OPSIN reads neither suffix, but it reads the '...aminium' cation, whose charged
nitrogen is the site of the free valence or of the oxygen. A prefix is read by
putting an astato mark in its place and grafting the cation on the marked bond.
"""
import re

from rdkit import Chem

_CLOSED = {')': '(', ']': '[', '}': '{'}


def _cation(name, parse):
    """(molecule, index of its one N-H+ atom) of an aminium name, or None."""
    graph = parse(name)
    mol = Chem.MolFromSmiles(graph) if graph else None
    if mol is None:
        return None
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 1 or charged[0].GetAtomicNum() != 7 or not charged[0].GetTotalNumHs():
        return None
    return mol, charged[0].GetIdx()


def _labels(mol):
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return sorted((a.GetIdx(), a.GetProp('_CIPCode')) for a in mol.GetAtoms() if a.HasProp('_CIPCode'))


def _oxylium(name, parse):
    row = _cation(name[:-len('oxylium')] + 'ium', parse)
    if row is None:
        return None
    mol, site = Chem.RWMol(row[0]), row[1]
    mol.GetAtomWithIdx(site).SetFormalCharge(0)
    atom = mol.GetAtomWithIdx(site)
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(row[0].GetAtomWithIdx(site).GetTotalNumHs() - 2)
    oxygen = Chem.Atom(8)
    oxygen.SetFormalCharge(1)
    oxygen.SetNoImplicit(True)
    mol.AddBond(site, mol.AddAtom(oxygen), Chem.BondType.SINGLE)
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol)


def recover_aminium_suffixes(name, parse):
    if name.endswith('aminoxylium') and ' ' not in name:
        return _oxylium(name, parse)
    found = re.search(r'aminiumyl(?=[)\]}])', name)
    if found is None or 'astat' in name or name.count('aminiumyl') != 1:
        return None
    opener, close = _CLOSED[name[found.end()]], name[found.end()]
    depth, start = 1, found.start()
    while depth and start:
        start -= 1
        depth += (name[start] == close) - (name[start] == opener)
    if depth or re.search(r'(?:bis|tris|di|tri)$', name[:start]):
        return None
    row = _cation(name[start + 1:found.end() - 2], parse)
    graph = parse(name[:start] + '(astato)' + name[found.end() + 1:])
    marked = Chem.MolFromSmiles(graph) if graph and row else None
    if marked is None:
        return None
    marks = [a for a in marked.GetAtoms() if a.GetAtomicNum() == 85]
    if len(marks) != 1 or marks[0].GetDegree() != 1:
        return None
    before = _labels(marked)
    # The mark becomes the nitrogen, which keeps the configuration of its neighbour.
    whole = Chem.RWMol(Chem.CombineMols(marked, row[0]))
    mark, site = marks[0].GetIdx(), marked.GetNumAtoms() + row[1]
    source = whole.GetAtomWithIdx(site)
    hydrogens = source.GetTotalNumHs() - 1
    target = whole.GetAtomWithIdx(mark)
    target.SetAtomicNum(7)
    target.SetFormalCharge(1)
    target.SetNoImplicit(True)
    target.SetNumExplicitHs(hydrogens)
    for bond in list(source.GetBonds()):
        whole.AddBond(mark, bond.GetOtherAtomIdx(site), bond.GetBondType())
    whole.RemoveAtom(site)
    mol = whole.GetMol()
    Chem.SanitizeMol(mol)
    # Descriptors were read with the mark in place; they must hold for nitrogen too.
    after = [row for row in _labels(mol) if row[0] < marked.GetNumAtoms()]
    return Chem.MolToSmiles(mol) if after == before else None
