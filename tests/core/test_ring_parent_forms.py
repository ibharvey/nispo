"""Ring parents with unusual atoms, charges, spiro centres and fusion shapes keep the input graph."""

import re

import pytest
from rdkit import Chem

CASES = {
    "halogen-ring-atoms": ("O1CCOI1c1ccccc1", "Clc1ccc2c(c1)[I+]c1ccccc12", "c1ccc2c(c1)[Br+]c1ccccc12"),
    "ring-cations-without-hydron": (
        "Clc1cc[n+]2CCCc2c1", "C1C[N+]2(CCO1)Cc1cscc1C2", "Cc1c[n+]2ccccc2s1", "c1cc2sccc2c2cccc[n+]12",
        "C1CC[P+]2(C1)Cc1ccccc1C2", "C1CC[As+]2(C1)c1ccccc1-c1ccccc12", "C1CC[N+]2(CC1)C=Cc1ccccc1C2",
        "CC1(C)C=C[N+]2(CCCC2)C1", "COc1ccc2cc3-c4cc5OCOc5cc4CC[n+]3cc2c1OC"),
    "several-ring-ions": (
        "F[B-]1(F)n2c(C)cc(C)c2C=C2C(C)=CC(C)=[N+]12", "c1cc[n+]2c(c1)-c1cccc[n+]1CC2",
        "C1C[N+]2(CCC1)CC[N+]1(CCCCC1)CC2"),
    "thioxo-beside-oxo": ("S=C1CCC(=O)c2ccccc21", "S=C1NC(=O)c2ccccc21", "S=C1C=CC(=O)C=C1"),
    "repeated-sulfanylidene": ("NC(=S)C(=S)c1ccccc1Cl", "OC(=O)c1ccc(cc1)C(=S)CCC(=S)c1ccccc1"),
    "spiro-atoms": (
        "S123(OCCO1)(OCCO2)OCCCO3", "S123(OCCCO1)(OCCCO2)OCCO3", "S13(Oc2ccccc2O1)(Oc1ccccc1O3)OCCS",
        "C1CC2(CCO1)OC1CC3CC(C1)CC2C3", "C1CCC2(C1)C1CC3CC(C1)CC2C3"),
    "large-and-peri-fused-rings": (
        "c1ccc2c(c1)OC=CC=CC=CC=CO2", "c1cc2cccc3c2c(c1)C=CO3", "c1ccc2c(c1)C=CC=CC=CC=CC=C2",
        "Clc1ccc2c(c1)C=CC=CN=C2"),
    # Locants that hang on the outline of an octagon, or on which of two rings
    # continues a row through a heptagon, must not misplace a substituent.
    "open-orientation": (
        "CC1=CC2=C3C=CC=C3C=CC=CC2=CS1", "CC1=CC=C2C1=CCOC=C1OCOC=C12",
        "CC1=COc2cc3cc(Cl)cc4ccccc(cc2=C1)-c43", "CC1=Cc2cccc3nooccc(c23)CC=C1"),
    "row-of-three-with-an-octagon": ("Cc1ccc2cc3CC=CC=CCc3cc2c1", "Cc1cc2cc3CCC=CCCc3cc2s1"),
}


@pytest.mark.full_only
@pytest.mark.parametrize("inputs", CASES.values(), ids=CASES)
def test_ring_parent_names_keep_the_graph(naming, assert_graphs, inputs):
    names = naming.names(inputs)
    assert all(names)
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_smaller_rings_beside_an_octagon_follow_its_permitted_shapes(naming):
    """P-25.3.2.3.1 to P-25.3.2.3.3: OPSIN draws these systems otherwise and gives the methyl group to another ring.

    One bond lies between the two rings on the octagon, so that the second stands on it, above the row and
    in the upper right quadrant. Numbering starts there and leaves the longer side of the octagon behind it.
    """
    dithiole, indene = naming.names(("CC1=C2C(=CC=CC=C3SSC=C32)C=C1", "Cc1cccc2ccc3cccc3c2c2cccc1-2"))
    assert dithiole.startswith("10-methylcyclopenta[3,4]cycloocta") and indene.startswith("4-methylcyclopenta[7,8]cycloocta")


def _marked(mol, wanted):
    """Heavy skeleton without bond orders, with the wanted atoms labelled."""
    rows = [atom.GetIdx() for atom in mol.GetAtoms() if wanted(atom)]
    plain = Chem.RWMol()
    for atom in mol.GetAtoms():
        plain.AddAtom(Chem.Atom(atom.GetAtomicNum()))
    for bond in mol.GetBonds():
        plain.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    for i in rows:
        plain.GetAtomWithIdx(i).SetIsotope(99)
    return len(rows), Chem.MolToSmiles(plain)


@pytest.mark.full_only
def test_delta_locant_is_the_cumulated_atom(naming, opsin_paths):
    """OPSIN lacks the delta convention, but reads the parent with indicated hydrogen at that locant."""
    import subprocess

    inputs = ("C1=CC2=CC=CC=C2C=C=C1", "Cc1ccc2c(c1)C=CC=C=CC=C2")
    names = naming.names(inputs)
    asked = [re.sub(r"(\d+)δ2-", r"\1H-", name) for name in names]
    assert all(text != name for text, name in zip(asked, names, strict=True))
    java, jar = opsin_paths
    read = subprocess.run([java, "-jar", str(jar), "-osmi"], input="\n".join(asked) + "\n",
                          capture_output=True, text=True, check=True, timeout=120).stdout.splitlines()
    for smiles, text in zip(inputs, read, strict=True):
        cumulated = _marked(Chem.MolFromSmiles(smiles), lambda atom: atom.GetHybridization() == Chem.HybridizationType.SP)
        saturated = _marked(Chem.MolFromSmiles(text), lambda atom: (
            atom.IsInRing() and atom.GetHybridization() == Chem.HybridizationType.SP3))
        assert cumulated == saturated and cumulated[0] == 1
