"""Fused, bridged, assembled and charged ring systems.

The structures were drawn for these tests. Each family varies ring sizes, heteroatoms and groups around one
question of ring nomenclature: which rings are multiplied, which numbering counts, where a bridge or a charge goes.
"""

import os
import re
import subprocess
import sys

import pytest

SEVERAL_SMALL_RINGS = (
    "C1OC1CCC1CO1", "C1OC1COCC1CO1", "C1OC1c1ccc(cc1)C1CO1", "C1SC1CCCC1CS1", "C1CC1CNCC1CC1",
    "C1(O2)C2CC2OC2C1", "C1CC2OC2CCC2OC2CC1", "O1C2CCC3OC3CCC12")
SMALL_RINGS_ON_NAPHTHALENE = ("C1(O2)C2C2OC2c2ccccc12", "C1(S2)C2C2SC2c2ccccc12")   # OPSIN cannot number these.
ONE_SMALL_RING_WITH_TWO_ATOMS = ("CC1(C)OO1", "C1CCCCC12OO2")
SEVERAL_PARENT_COMPONENTS = (
    "o1ccc2c1c1ccoc1cc2", "c1cc2c(o1)ccc1c2occ1", "c1cc2c(s1)ccc1c2cco1", "c1cc2ccc3c(cco3)c2o1", "c1cc2c(o1)c1ccsc1cc2",
    "c1cc2ccc3cocc3c2o1", "c1cnc2c(c1)ccc1c2ccs1", "O1Cc2ccc3OCCc3c2C1", "C1OCc2c1ccc1c2CCO1")
RING_CATIONS = (
    "C[NH+]1CCC(CC1)C(=O)OC", "C1CC[NH+]2CCCCC2C1", "C1C[NH+]2CCC1CC2", "OC(=O)C1C[NH+]2CCC1CC2",
    "O=C1CCCC2C[NH+]3CCCCC3CN12", "C[N+]12CCC(CC1)C(O)C2", "C1C[NH2+]CC2CCCCC12", "CC(=O)OC1CC2CCC(C1)[NH+]2C",
    "C[N+]1(C)CCC2CCCCC12", "C1N2CN3CN1C[NH+](C2)C3")
PERI_FUSED_SMALL_RINGS = (
    "c1cc2cccc3c4cccc1c4c23", "C1CC2CCCC3C4CCCC1C4C23", "Oc1ccc2ccc3cccc4c3c2c14", "Oc1cc2cccc3c4cccc1c4c23",
    "c1cc2cccc3c4cc5ccccc5c1c4c23", "OC(=O)c1ccc2ccc3cccc4c3c2c14", "Cc1cc2cccc3c4cccc1c4c23")
MACROCYCLES_WITH_SEVERAL_RINGS = (
    "O=C1CNC(=O)C2CCCN2C(=O)C2CCCN2C(=O)CNC(=O)C2CCCN2C(=O)CN1",
    "O=C1C2CCCN2C(=O)C2CCCN2C(=O)C2CCCN2C(=O)C2CCCN12",
    "O=C1C2CCCN2C(=O)COC(=O)C2CCCN2C(=O)COC(=O)C2CCCN2C(=O)CO1",
    "O=C1C2CCCN2C(=O)CNC(=O)C2CCCCN2C(=O)CNC(=O)C2CCCN2C(=O)CO1",
    "O=C1COC(=O)C2CCCN2C(=O)C2CCCN2C(=O)C2CCCN2C(=O)C2CCCN2C(=O)CNC(=O)CNC(=O)CNC1=O")
LARGE_RINGS_WITH_ONE_HETEROATOM = (
    "C1CC2CCCCCCCOCCC2C1", "O=C1CCCCCCCC2C=CCC2O1", "C1CCCCc2ccoc2CNCCCC1", "C1CCCCc2cc3ccccc3cc2CNCCCC1",
    "C1CCCCc2cnccc2COCCCC1", "C1CC2CCCCCCC3OC3CCOC2C1", "C1CCCCc2sccc2C[Se]CCCC1")
RINGS_AT_ONE_FUSION_ATOM = (
    "O=C1CCCC2CCCCC23CCCC13", "OC1CCC2CCC(C)C23CCCCC13", "C1CC2CCCCC23CCC(=O)CC13", "NC1CCCC2CCCC23CCCC13",
    "OC(=O)C1CC2CCCCC23CCCC3C1", "O=C1CCC2CCCC23CCCCC3C1")
FIVE_SIX_FIVE_AT_ONE_FUSION_ATOM = (
    "C1CCC2CCCC23C1CCC3", "O=C1CCC2CCCC23C1CCC3", "OC(=O)C1CCC2CCCC23C1CCC3", "CC1CC2CCCC23C(C1)CCC3")
EQUAL_BRIDGED_SYSTEMS = (
    "C1CC2CCC1c1ccc(cc12)-c1ccc2C3CCC(CC3)c2c1", "C1=CC2CCC1c1ccc(cc12)-c1ccc2C3CCC(C=C3)c2c1",
    "O=C1C2CCC1c1ccc(cc12)-c1ccc2C3CCC(C3=O)c2c1", "C1CC2OC1c1ccc(cc12)-c1ccc2C3CCC(O3)c2c1",
    "O=C1CC2CC1c1cccc(c12)-c1ccc2C3CCC(C3)c2c1", "OC(=O)c1cc2C3CCC(C3)c2cc1-c1cc2C3CCC(C3)c2cc1",
    "CN1CC2CC1c1cc(ccc12)-c1ccc2C3CC(N(C)C3)c2c1", "C1CC2CC1C1C2CC(C1)C1CC2C3CCC(C3)C2C1")
ALKYNES_IN_LARGE_BRIDGED_RINGS = (
    "OC1C#CC=CC#CC2Nc3ccccc3C1C2", "O=C1C#CC=CC#CC2Nc3ccccc3C1C2", "OC(=O)c1ccc2NC3C#CC=CC#CC(O)C(C3)c2c1",
    "CC(=O)C1C#CC=CC#CC2Nc3ccccc3C1C2", "OC1C#CC=CC#CC2Cc3ccccc3C1C2", "O=C1C#CC=CC#CC2OC1c1ccccc21",
    "OC1CCC#CCC2c3ccccc3C1O2", "NC1CC#CCC2CC(C1)c1ccccc21")
ALKYNE_BRIDGES = (
    ("C1C2c3ccccc3C(CC#CCCCC2)c2ccccc12", "hept[2]yno"), ("C12c3ccccc3C(CC#CCCC1)c1ccccc12", "hex[2]yno"),
    ("C12c3ccccc3C(C#CC#CC1)c1ccccc12", "penta[1,3]diyno"), ("C12c3ccccc3C(C#CC=CC1)c1ccccc12", "pent[3]en[1]yno"),
    ("C12c3ccccc3C(C=CC#CC1)c1ccccc12", "pent[1]en[3]yno"), ("C12c3ccccc3C(CC#CC#CC1)c1ccccc12", "hexa[2,4]diyno"),
    ("CC(O)C12OC13c1cccnc1NC2C#CC=CC#CC3", "hept[3]en[1,5]diyno"))
CONFIGURED_CARBANIONS = (
    "[CH-]1C(/C=C/C)=Cc2ccccc12", "O=C1[C-](C(=O)OC)c2cc3ccccc3nc2C1CCC(=O)OC/C=C(\\C)CC",
    "O=C1[C-](C(C)=O)C(=O)c2ccc(/C=C/C)cc12",
    "C=Cc1c(C)c2cc3nc(c4c5nc(cc6nc(cc1n2)C(C)=C6CC)c(C)c5C(=O)[C-]4C(=O)OC)C(CCC(=O)OC/C=C(\\C)CC)C3C")

ROUND_TRIPS = {
    "several-small-rings": SEVERAL_SMALL_RINGS + ONE_SMALL_RING_WITH_TWO_ATOMS,
    "several-parent-components": SEVERAL_PARENT_COMPONENTS, "ring-cations": RING_CATIONS,
    "large-rings-with-one-heteroatom": LARGE_RINGS_WITH_ONE_HETEROATOM,
    "five-six-five-at-one-fusion-atom": FIVE_SIX_FIVE_AT_ONE_FUSION_ATOM,
    "equal-bridged-systems": EQUAL_BRIDGED_SYSTEMS, "alkynes-in-large-bridged-rings": ALKYNES_IN_LARGE_BRIDGED_RINGS,
    "configured-carbanions": CONFIGURED_CARBANIONS}


@pytest.mark.full_only
@pytest.mark.parametrize("family", ROUND_TRIPS)
def test_ring_names_keep_the_structure(naming, assert_graphs, family):
    names = naming.names(ROUND_TRIPS[family])
    assert_graphs(ROUND_TRIPS[family], names, raw_only=True)


@pytest.mark.full_only
def test_several_small_rings_are_not_one_ring_with_several_heteroatoms(naming):
    """P-16.3.6 (c), P-25.3.7.1: bis(oxirane), but dioxirane for one ring with two oxygen atoms."""
    pattern = r"(?:di|tri)(?:oxir|thiir|azir)[ae]n"
    for name in naming.names(SEVERAL_SMALL_RINGS + SMALL_RINGS_ON_NAPHTHALENE):
        assert not re.search(pattern, name), name
    assert all(re.search(pattern, name) or "dioxaspiro" in name for name in naming.names(ONE_SMALL_RING_WITH_TWO_ATOMS))


@pytest.mark.full_only
def test_descriptor_of_several_parent_components_starts_low(naming):
    """P-25.3.4.2.4 (d): the locants of the first cited bond are the lowest of the descriptor."""
    for name in naming.names(SEVERAL_PARENT_COMPONENTS):
        for text in re.findall(r"\[((?:\d+,\d+-\w+\W?:)+\d+,\d+-\w+\W?)\]", name):
            rows = [sorted(map(int, row)) for row in re.findall(r"(\d+),(\d+)-", text)]
            assert rows[0] == min(rows) == [1, 2], name


@pytest.mark.full_only
def test_ring_cation_has_an_ending_and_no_onia_prefix(naming):
    """P-73.4: neutral 'a' prefixes with the ending 'ium'."""
    for name in naming.names(RING_CATIONS):
        assert "onia" not in name and re.search(r"-ium", name), name


@pytest.mark.full_only
@pytest.mark.parametrize("structures", (
    PERI_FUSED_SMALL_RINGS, MACROCYCLES_WITH_SEVERAL_RINGS, RINGS_AT_ONE_FUSION_ATOM,
    FIVE_SIX_FIVE_AT_ONE_FUSION_ATOM, LARGE_RINGS_WITH_ONE_HETEROATOM, EQUAL_BRIDGED_SYSTEMS,
    ALKYNES_IN_LARGE_BRIDGED_RINGS), ids=lambda rows: rows[0][:16])
def test_fused_name_is_senior_to_a_von_baeyer_name(naming, structures):
    """P-52.2.4.1, P-44.2.2.2: also with a distorted ring, a large ring or a bridge."""
    for name in naming.names(structures):
        assert name and not re.search(r"cyclo\[\d", name), name


@pytest.mark.full_only
def test_single_heteroatom_of_a_large_component_is_located(naming):
    """P-25.2.2.4: a component above ten members shows the locant of its heteroatom in brackets."""
    for name in naming.names(LARGE_RINGS_WITH_ONE_HETEROATOM):
        assert re.search(r"\[1\](?:oxa|aza|selena)cyclo", name), name


@pytest.mark.full_only
def test_equal_bridged_systems_make_an_assembly(naming):
    """P-28.2.1: both systems have one name."""
    for name in naming.names(EQUAL_BRIDGED_SYSTEMS):
        assert re.search(r"-bi\(\d", name), name


@pytest.mark.full_only
def test_triple_bond_of_a_bridge_is_in_its_prefix(naming):
    """P-25.4.2.1.1: the prefix comes from the name of the hydrocarbon. OPSIN has no such words."""
    for (_, word), name in zip(ALKYNE_BRIDGES, naming.names([structure for structure, _ in ALKYNE_BRIDGES])):
        assert word in name and "dehydro" not in name, name


@pytest.mark.full_only
def test_numbering_does_not_depend_on_the_hash_seed():
    """P-31.1.4: among equal numberings of a fused system the suffix decides, not the order of a set."""
    code = ("from nispo import smiles_to_iupac as name\nimport sys\n"
            "print([name(s, mode='full', timeout_seconds=None) for s in sys.argv[1:]])")
    outputs = {subprocess.run([sys.executable, "-c", code, *RINGS_AT_ONE_FUSION_ATOM], capture_output=True, text=True,
                              check=True, env={**os.environ, "PYTHONHASHSEED": seed}).stdout for seed in "146"}
    assert len(outputs) == 1, outputs
