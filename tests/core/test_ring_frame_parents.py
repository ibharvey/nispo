"""Graph recovery for names written on numbered ring frames.

Spiro systems, von Baeyer cages, uncommon heteromonocycles, ring assemblies
and phanes share one numbering and hydrogen writer. The inputs are chosen
independently; the checks concern graphs and atom-order independence.
"""

import pytest
from rdkit import Chem


@pytest.mark.full_only
@pytest.mark.parametrize(
    "inputs",
    (
        pytest.param(
            ("CC1CC2(CCC1)CC1CCC2CC1", "OC1CC2(CCC1)CC1CCC2C1", "C1CC2(CCC1)CC1CNC2CC1",
             "O=C1c2ccccc2C(=O)C12CCCC2", "CN1CCC2(CC1)c1ccccc1N(C)C2=O",
             "C1CCC2(CC1)Cc1c(ccc3ccccc13)O2", "O=C1OC2(c3ccccc31)c1ccccc1Oc1ccccc12"),
            id="spiro-components",
        ),
        pytest.param(
            ("C1CC2(CCC1)CC1(CC2)CCCC1", "C1CCC2(CC1)OOC1(CCCCC1)OO2", "C1C[Si]2(CC1)CCCC2",
             "CC1CC2(CCC1=O)C(=O)NC(=O)N2", "C[C@H]1CC2(CCC1)OCCO2", "O=S1(=O)CCC2(CC1)CC2"),
            id="spiro-monocycles",
        ),
        pytest.param(
            ("O[C@@H]1C[C@H]2CC[C@@H]1C2", "C1CC2C=CC1C1CC21", "CC1=CC2CCC1C=C2", "C1CC2CC3CC1CC(C2)C3",
             "C1CP2CCC1CC2", "C1N2CN3CN1CN(C2)C3", "O=S1(=O)CC2CCC1C2", "C1CC2CCC1C(C2)c1ccccc1"),
            id="bridged-cages",
        ),
        pytest.param(
            ("C1C[SiH2]CC=C1", "C1COP=N1", "C[Si]1(C)CCNCC1", "CP1(=O)CCCC1", "C1COB(O1)B1OCCO1",
             "C1CCC(CC1)P1CCCC1"),
            id="uncommon-heteromonocycles",
        ),
        pytest.param(
            ("c1ccc2c(c1)oc1cc3c(cc12)sc1ccccc13", "C1=Cc2cc3sccc3cc2C1", "c1csc2c1ccc1ccsc12",
             "Cc1ccc2nc3sccc3cc2c1", "Clc1cc2[nH]c3ccncc3c2c2ccccc12", "O=C1CCc2cc3occc3cc12",
             "c1cc2nc3ccccc3n2cn1", "Cc1cc2ncnn2c2sccc12", "C1CC2CCC3CCCCC3C2CN1",
             "c1ccc2c(c1)c1ccccc1c1nc3ccccc3nc21"),
            id="fusion-names",
        ),
        pytest.param(
            ("Cc1cc2ccccc2[pH]1", "c1ccc2c(c1)[SiH2]c1ccccc12", "Clc1ccc2c(c1)Oc1ccccc1P2",
             "c1ccc2c(c1)[se]c1ccccc12", "O=C1NC2CCCCC2O1"),
            id="fused-rings-of-heavier-elements",
        ),
        pytest.param(
            ("C1CC2CCC1c1cc3c(cc12)C1C=CC3O1", "C1CC2c3ccccc3C1c1cscc12", "C1CNC2=CC3C=CC2(C1)CC3",
             "CC1CC2CC1c1cc(C(=O)O)ccc12", "O=C1CC2CC1C1CCCC12", "C1C2CC3CC1c1ccccc1C(C2)C3",
             "C1OC2c3ccccc3C1c1cnccc12", "Clc1ccc2c(c1)C1C=CC2c2cc(F)ccc12",
             "CC(=O)c1ccc2c(c1)C1CCC2CC1", "P1C2=CC=C1c1ccccc12"),
            id="bridged-fused-systems",
        ),
        pytest.param(
            # No component holds these heteroatoms, so the carbocycle takes 'a' prefixes (P-25.5.1).
            ("CC1=C2C=CN=C3C2=C(O1)C=C3", "N1=C2C3=C(N=CC3=N1)N=C2"),
            id="replaced-fused-carbocycles",
        ),
        pytest.param(
            # A fusion atom shared by three rings: no bridged name may hide the larger fused system.
            ("C1NCCC23C4C1Cc1cccc(c12)OC3CC=C4",),
            id="larger-fused-system-without-a-name",
        ),
    ),
)
def test_ring_frame_names_recover_the_original_graph(naming, assert_graphs, inputs):
    names = naming.names(inputs)
    assert all(names)
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_composite_assembly_locants_describe_the_original_graph(naming, assert_graphs):
    inputs = ("c1ccc(o1)-c1ccc(o1)-c1ccco1", "Clc1ccc(s1)-c1ccc(s1)-c1ccc(Br)s1",
              "C1CCC(CC1)C1CCC(CC1)C1CCCCC1", "Cc1cccc(c1)-c1ccc(cc1)-c1cccnc1")
    names = naming.names(inputs)
    assert all("^" in name for name in names[:3])
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_phane_names_describe_the_original_graph(naming, assert_graphs):
    inputs = ("O=C1NCc2cccc(c2)OCCOc2cccc1c2", "Clc1cc2ccc1CCc1ccc(nc1)CC2", "C1CC2CCC(CC2)CCCc2ccc1cc2",
              "OC1Cc2cccc(c2)CCCc2ccc1s2", "c1ccc(cc1)Cc1ccc(cc1)Oc1ccc(cc1)Cc1ccncc1",
              "NC(=O)c1ccc(cc1)OCC1CCN(CC1)C(=O)c1ccc(Oc2ccncc2)cc1", "C1OCc2ccc3[nH]nc(c3c2)-c2cccc(c2)OC1")
    names = naming.names(inputs)
    assert all("phan" in name for name in names)
    assert_graphs(inputs, names)


@pytest.mark.full_only
@pytest.mark.parametrize(
    "isomers",
    (
        ("c1cc2cnc1CCc1ccc(cn1)CC2", "c1cc2cnc1CCc1ccc(nc1)CC2", "c1cc2cnc1CCc1cc(ccn1)CC2"),
        ("c1cc2cc(c1)CCOCCc1cccc(c1)CCOCC2", "c1cc2cc(c1)CCOCCc1cccc(c1)CCCOC2"),
        ("C1CC2(CC3CCCC(C2)C3)CC1", "C1CC2(CCC3CCC2C3)CCC1", "C1CC2(CC3CCC2CC3)CC1"),
    ),
)
def test_ring_frame_names_separate_isomers_and_ignore_atom_order(naming, assert_graphs, isomers):
    names = naming.names(isomers)
    assert all(names)
    assert_graphs(isomers, names)
    assert len(set(names)) == len(isomers)
    reordered = []
    for text in isomers:
        mol = Chem.MolFromSmiles(text)
        order = list(range(mol.GetNumAtoms()))[::-1]
        reordered.append(Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False))
    assert list(naming.names(tuple(reordered))) == list(names)


@pytest.mark.full_only
def test_repeated_components_keep_square_brackets(naming, assert_graphs):
    """P-24.4.3 and P-25.3.4.1.2 brackets are not enclosing marks of a prefix."""
    inputs = ("C1CC2CC1CC21CC2CC1CC21CC2CCC1C2", "C1CC2CCC1CC21CC2CCC1CC2",
              "O1c2ccccc2O[Si]12Oc1ccccc1O2")
    names = naming.names(inputs)
    assert all("ter[" in name or "bi[" in name for name in names)
    assert_graphs(inputs, names)
