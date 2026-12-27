"""Bridged fused systems (P-25.4) read back by a reader of their own.

OPSIN gives the atoms and locants of the fused parent only. The bridges, their
directions, their numbering and the hydrogen come from the name through
`_name_oracles.bridged_fused`, which shares no code with the namer.
"""

import pytest
from rdkit import Chem

from _name_oracles.bridged_fused import fused_frames, hydrogen_graph, rebuild, split


@pytest.fixture(scope="module")
def assert_bridged(opsin_paths):
    def check(inputs, names):
        frames = fused_frames([split(name)[4] for name in names], *opsin_paths)
        for smiles, name, frame in zip(inputs, names, frames, strict=True):
            assert split(name)[3] and frame is not None, (smiles, name)
            assert rebuild(name, frame) == hydrogen_graph(smiles), (smiles, name)
    return check


CASES = {
    "ring-bridges": (
        "c1ccc2c(c1)c1c3ccccc3c2c2occc21", "Clc1cc2c(o1)C1C=C3C=CC=CC3C2c2ccccc21",
        "c1ccc2c(c1)C1c3cocc3C2c2occc21", "C1CC2CCC1c1c2c2sccc2c2ccccc12",
        "Clc1cccc2c1C1C3=C(C4C=CC3c3occc34)C2c2ccoc21"),
    "composite-bridges": (
        "c1cc2cc(c1)-c1cccc3c(c4sccc4cc13)C2", "C1=Cc2ccccc2Cc2ccc3c(c2)C=C2C=C1CC=C2O3",
        "c1cc2cc(c1)C1OC3C4CCC1C3CCC4C2", "c1ccc2c3c4nccc(c4cc2c1)CCOC3",
        "FC1CC2CCC3CSC1CCCC2C3", "Clc1cccc2c1C1C3CC(C2SC1)c1ccccc13"),
    "composite-bridges-with-double-bonds": (
        "C1=CCCCCCCCCNc2cc3ccc4OC(O1)Cc4c3cc2", "C1C=CCCCCCCNc2ccc3c4CC(O1)Oc4ccc3c2",
        "C1C=CC=CCCCCNc2ccc3c4CC(O1)Oc4ccc3c2", "C1=CCCCCCCNc2cc3cc4OC(O1)Cc4cc3cc2"),
    "polyvalent-bridges": (
        "C1=CC=c2cc3c(cccc3c3sccc23)=C1", "C1=CC2C3=CC4=CC(SCC1C3)C1C=C4C2c2ccccc21",
        "C1=CC2=C3C=CC(=Cc4ccc(cc42)NC3)C1", "c1cc2c3cc4c(c5ccc4c(c3n1)S5)CC2"),
    "carbon-ring-bridges": (
        "Clc1ccc2c3c4ccccc4c(c2c1)C1=CC31", "Clc1ccc2c3c4ccccc4c(c2c1)C1CC31",
        "c1ccc2c3c4ccccc4c(c2c1)C1=C3C1", "Clc1ccc2c3c4ccccc4c(c2c1)C1=C3C=CC1",
        "c1ccc2c3c4ccccc4c(c2c1)C1=CC=CC31", "c1ccc2c(c1)C1c3ccccc3C2C2CCCC21",
        "c1ccc2c(c1)C1c3ccccc3C2C2CCC1C(F)C2", "C1CCC2C(C1)C1c3ccccc3C2C2CCCCC12"),
    "bridges-at-three-atoms": (
        "FC1=C2C3=C4C=CCC(C3)P2C(C1)C4", "C1=C2C=C3CCC4=CCC13C24", "FC12CCCCC1CCC1=C3CCC24C1CCCC34",
        "FC1C=C2C3=C4CCC3(N1)C2C4", "C1=C2C3CC45CCCCC4CC3C(C1)C25", "FC1C2CC=C3C(C2)C2C1C=CCC31C=CCCC21",
        "c1cc2c3cc1C14CCCCCC21CCCC34"),
    "dependent-bridges": (
        "c1ccc2c(c1)CCC1C3CCC4CC3CCC3C2CCC(C4)C31", "c1ccc2c(c1)CCC1C3CCCC(C2)C3C2SC3CCCC2C31",
        "c1ccc2c(c1)C1CC=CC3=C1Sc1ncccc1C3N2"),
    "several-directed-bridges": (
        "C1=CC2C3C=C(S3)C3COC2C3=C1",
        "C1=CC2NC3=CC(C1)CC1CCCC2N=C31"),
    "replacement-prefixes": ("ClC=1OC2=C3C(C4=CC=C(C13)N4)=CO2", "ClC=1SC2=C3C(C4CCC(C13)O4)=CO2"),
    "bridgeheads-with-and-without-hydro": (
        "C1CC2=C3C=C(Cl)C=CC3=C1C=C2", "C1CC2C=CC1c1ccccc12", "c1ccc2c(c1)C1c3ccccc3C2c2ccccc21",
        "c1ccc2c(c1)c1c3ccccc3c2S1", "C1=CC2NC1c1ccccc12", "C1=CC2OCC1c1ncccc12"),
}


@pytest.mark.full_only
@pytest.mark.parametrize("inputs", CASES.values(), ids=CASES)
def test_bridged_names_rebuild_the_original_graph(naming, assert_bridged, inputs):
    assert_bridged(inputs, naming.names(inputs))


@pytest.mark.full_only
def test_bridged_name_of_a_parent_that_opsin_does_not_number(naming):
    """P-25.4.3.4.2 (a): four rings before bridging. The frame of tribenzo[b,d,h]oxonine is written out here."""
    structure = "ClC1=CC2CCc3ccccc3C3CC=CC4=CC(=C2OC43)C1"
    name, = naming.names((structure,))
    assert split(name)[4] == "tribenzo[b,d,h]oxonine"
    rim = "1 2 3 4 4a 5 5a 6 7 8 9 9a 10 11 11a 12 13 14 15 15a 15b".split()
    bonds = {*map(frozenset, zip(rim, rim[1:] + rim[:1])), *map(frozenset, (("4a", "15b"), ("5a", "9a"), ("11a", "15a")))}
    assert rebuild(name, ({i: "O" if i == "5" else "C" for i in rim}, bonds)) == hydrogen_graph(structure)


@pytest.mark.full_only
def test_direction_and_place_of_a_bridge_separate_isomers(naming, assert_bridged):
    isomers = ("c1ccc2c(c1)C1c3ncccc3C2c2occc21", "c1ccc2c(c1)C1c3cccnc3C2c2occc21",
               "c1ccc2c(c1)C1c3ncccc3C2c2cocc21", "C1=CC2OCC1c1ncccc12", "C1=CC2OCC1c1cccnc12")
    names = naming.names(isomers)
    assert_bridged(isomers, names)
    assert len(set(names)) == len(isomers)
    turned = []
    for text in isomers:
        mol = Chem.MolFromSmiles(text)
        turned.append(Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(range(mol.GetNumAtoms()))[::-1]), canonical=False))
    assert list(naming.names(tuple(turned))) == list(names)


@pytest.mark.full_only
def test_fused_throughout_needs_no_bridge(naming, assert_graphs):
    """Rings that fusion nomenclature, or 'a' prefixes on it, can name are not cited as bridges."""
    inputs = ("Cc1ccc2c3cccc-3ccccc1-2", "Cc1nccc2cccc-2c2c3ccccc3cc1-2", "Cc1coc2c(Cl)cc3sccc1c32",
              "Cc1ccc2cccc3c2c1C=c1cccnc1=C3", "CC1=C2C=CC=C2C2=CCC=CC2=C(Cl)C=C1",
              "Cc1ccc2c(c3c(cc4cccc(Cl)c5cccccc3c45)s1)=CCN=CN=C2")
    names = naming.names(inputs)
    assert not any(split(name)[3] for name in names if "cyclo[" not in name)
    assert_graphs(inputs, names)
