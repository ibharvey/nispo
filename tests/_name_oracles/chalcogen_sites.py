"""Name-only reading of chalcogen site letters that OPSIN 2.9 does not know.

Three spellings are covered. P-65.1.5.1 and P-67.1.2.6 cite the atoms that
hold the acid hydrons (..thioic O,O-acid). P-72.2.2.2.2 names the anions of
-S-OH and its analogues as (SO-thioperoxolate). P-65.6.3.3.7 cites the oxygen
atoms of a peroxy ester (OO-organyl .. peroxoate). OPSIN reads the name
without the letters; the letters then fix one graph, or the name is declined.
The input molecule and NISPO are never used.
"""
from collections import Counter
import re

from rdkit import Chem

_ELEMENT = {'O': 8, 'S': 16, 'Se': 34, 'Te': 52}
_ACID = re.compile(r'(.+ic) ((?:O|S|Se|Te)(?:,(?:O|S|Se|Te))+)-acid')
_PEROXOLATE = re.compile(r'(.+?)-?\(SO-thioperoxolate\)')
_PEROXY_ESTER = re.compile(r'OO-([a-z]+yl) ([a-z]+)operoxoate')


def _plain(value):
    mol = Chem.MolFromSmiles(value) if value else None
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None
    return mol


def _set(atom, hydrogens, charge=0):
    atom.SetNumExplicitHs(hydrogens)
    atom.SetNoImplicit(True)
    atom.SetFormalCharge(charge)


def _smiles(mol):
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def _acid(name, letters, parse_raw):
    mol = _plain(parse_raw(name + ' acid'))
    if mol is None or any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    wanted = Counter(_ELEMENT[letter] for letter in letters.split(','))
    sites = []
    for atom in mol.GetAtoms():
        ends = [n for n in atom.GetNeighbors() if n.GetDegree() == 1 and n.GetAtomicNum() in _ELEMENT.values()]
        if atom.GetAtomicNum() in (6, 15, 33) and len(ends) == sum(wanted.values()) + 1:
            sites.append((atom, ends))
    if len(sites) != 1:
        return None
    centre, ends = sites[0]
    rest = Counter(n.GetAtomicNum() for n in ends)
    rest.subtract(wanted)
    if min(rest.values()) < 0:
        return None
    double = next(z for z, count in rest.items() if count)
    placed = False
    for end in ends:
        bond = mol.GetBondBetweenAtoms(centre.GetIdx(), end.GetIdx())
        chosen = end.GetAtomicNum() == double and not placed
        placed = placed or chosen
        bond.SetBondType(Chem.BondType.DOUBLE if chosen else Chem.BondType.SINGLE)
        _set(end, 0 if chosen else 1)
    return _smiles(mol)


def _peroxolate(parent, parse_raw):
    thiol = parent + 'thiol' if not re.search(r'\d$', parent) else parent + '-thiol'
    mol = _plain(parse_raw(thiol))
    if mol is None or any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    sulfur = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 16 and a.GetTotalNumHs() == 1]
    if len(sulfur) != 1:
        return None
    graph = Chem.RWMol(mol)
    oxygen = graph.AddAtom(Chem.Atom(8))
    graph.AddBond(sulfur[0].GetIdx(), oxygen, Chem.BondType.SINGLE)
    _set(graph.GetAtomWithIdx(sulfur[0].GetIdx()), 0)
    _set(graph.GetAtomWithIdx(oxygen), 0, -1)
    return _smiles(graph)


def _peroxy_ester(organyl, stem, parse_raw):
    mol = _plain(parse_raw(f'{organyl} {stem}ate'))
    if mol is None:
        return None
    links = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 8 and a.GetDegree() == 2
             and sorted(n.GetAtomicNum() for n in a.GetNeighbors()) == [6, 15]]
    if len(links) != 1:
        return None
    carbon = next(n.GetIdx() for n in links[0].GetNeighbors() if n.GetAtomicNum() == 6)
    graph, old = Chem.RWMol(mol), links[0].GetIdx()
    graph.RemoveBond(old, carbon)
    new = graph.AddAtom(Chem.Atom(8))
    graph.AddBond(old, new, Chem.BondType.SINGLE)
    graph.AddBond(new, carbon, Chem.BondType.SINGLE)
    return _smiles(graph)


def recover_chalcogen_sites(name, parse_raw):
    if not isinstance(name, str):
        return None
    try:
        if match := _ACID.fullmatch(name):
            return _acid(match[1], match[2], parse_raw)
        if match := _PEROXOLATE.fullmatch(name):
            return _peroxolate(match[1], parse_raw)
        if match := _PEROXY_ESTER.fullmatch(name):
            return _peroxy_ester(match[1], match[2], parse_raw)
    except (ValueError, RuntimeError):
        return None
    return None
