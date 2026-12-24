"""Name-only reading of the suffix aminylidene, which OPSIN 2.9 does not know.

P-71.3 forms it from an amine by loss of both hydrogen atoms of -NH2. OPSIN
reads the amine; both hydrogens are then removed from its nitrogen. The proof
declines unless that amine has exactly one -NH2 group and no other charge,
radical or isotope. It never receives the input molecule.
"""
from rdkit import Chem


def recover_aminylidene(name, parse_raw):
    if not isinstance(name, str) or ' ' in name or not name.endswith('aminylidene'):
        return None
    parsed = parse_raw(name.removesuffix('aminylidene') + 'amine')
    mol = Chem.MolFromSmiles(parsed) if parsed else None
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()):
        return None
    primary = [a for a in mol.GetAtoms()
               if a.GetAtomicNum() == 7 and a.GetDegree() == 1 and a.GetTotalNumHs() == 2]
    if len(primary) != 1:
        return None
    nitrogen = primary[0]
    nitrogen.SetNumExplicitHs(0)
    nitrogen.SetNoImplicit(True)
    nitrogen.SetNumRadicalElectrons(2)
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol, isomericSmiles=True)
