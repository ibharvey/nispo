"""Equal units on fused, hydrogenated and nitrogen rings, acyl prefixes on long hetero chains, and ions in phanes.

Rules: P-51.3.1 with P-15.3.1.2.2 and P-65.6.3.3.3.1, P-51.4.1 with P-66.1.1.4.3 and P-65.1.7.4, P-65.1.2.2.3,
P-52.2.5.3 with P-61.7 and P-73.4. The structures were drawn for these tests. Names that the oracle reads are read
back; phane names, which it does not read, are looked at for the kind of parent and for the charges only.
"""

import re

import pytest

pytestmark = pytest.mark.full_only

EQUAL_UNITS = {
    "acids-on-ring-nitrogen": (
        "OC(=O)Cc1cn(Cn2cc(CC(=O)O)c3ccccc23)c2ccccc12", "OC(=O)CC1CC(=O)N(CCN2CC(CC(=O)O)CC2=O)C1",
        "OC(=O)CCn1ccc(=O)n(CCC(=O)O)c1=O", "O=C(O)Cn1ccc(=O)c(Oc2cn(CC(=O)O)ccc2=O)c1",
        "OC(=O)C[C@H]1CCN(CN2CC[C@@H](CC(=O)O)C2)C1", "OC(=O)C[C@H]1CCN(CN2CC[C@H](CC(=O)O)C2)C1"),
    "amides-and-amines": (
        "NC(=O)CC1CCC2C(O)CCCC2(C1)SC12CCCC(O)C1CCC(CC(N)=O)C2", "CNC(=O)CC1CCN(CN2CCC(CC(=O)NC)C2)C1",
        "NCCc1ccc2oc(Sc3cc4cc(CCN)ccc4o3)cc2c1", "[NH3+]CCc1ccc2oc(Sc3cc4cc(CC[NH3+])ccc4o3)cc2c1",
        "C[N+](C)(C)CCc1ccc2oc(Sc3cc4cc(CC[N+](C)(C)C)ccc4o3)cc2c1"),
    # Two amide groups in each unit: the joint is the nitrogen atom of the suffix, never of an amino prefix.
    "two-amides-in-each-unit": (
        "CC(=O)NCC(=O)NC1CCC(CC1)NC(=O)CNC(C)=O", "CC(=O)NCCC(=O)NCCOCCNC(=O)CCNC(C)=O",
        "O=C(NCC(=O)Nc1ccc(cc1)NC(=O)CNC(=O)c1ccccc1)c1ccccc1", "CC(=O)N(C)CC(=O)NCCCNC(=O)CN(C)C(C)=O",
        "CC(=O)N[C@@H](C)C(=O)NCCNC(=O)[C@H](C)NC(C)=O", "CC(O)C(=O)NCCC(=O)NCCSSCCNC(=O)CCNC(=O)C(C)O"),
    "esters": (
        "COC(=O)Cc1cc2ccccc2n1Cn1c(CC(=O)OC)cc2ccccc12", "CC(=O)OCc1cc2ccccc2n1Cn1c(COC(C)=O)cc2ccccc12",
        "CC(=O)OCC1CC2CCCCC2(C1)OC12CCCCC1CC(COC(C)=O)C2", "[O-]C(=O)Cc1ccc2oc(Oc3cc4cc(CC(=O)[O-])ccc4o3)cc2c1"),
    "configured-arms": (
        "O=P(O)(O)OC[C@H]1O[C@@H](c2cccc([C@@H]3O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]3O)c2)[C@H](O)[C@@H]1O",
        "CC(=O)OC[C@H]1O[C@@H](Oc2ccc(O[C@@H]3O[C@H](COC(=O)C)[C@@H](O)[C@H]3O)cc2)[C@H](O)[C@@H]1O",
        "CC(=O)O[C@@H]1C[C@H](O)CC(C1)c1ccnc(c1)C1C[C@@H](O)C[C@H](C1)OC(C)=O"),
    "phosphonic-acids": (
        "OP(O)(=O)Cc1ccc(Sc2ccc(CP(O)(=O)O)cc2)cc1", "OP(O)(=O)CC1CCN(CCN2CCC(CP(O)(O)=O)C2)C1",
        "OP(O)(=O)Cc1ccc(-c2ccc(CP(O)(=O)O)cc2)cc1", "OB(O)c1ccc(Cc2ccc(B(O)O)cc2)cc1"),
}
ACYL_CHAINS = {
    "polyethers": (
        "COCCOCCOCCOCC(=O)N1CCCC1C(=O)O", "COCCOCCOCCOCC(=O)n1ccc2cc(C(=O)O)ccc12",
        "COCCOCCOCCOC(C)C(=O)Nc1ccc(C(=O)O)cc1", "COCCOCCOCCOCC(=O)NCC(=O)Nc1ccc(C(=O)O)cc1",
        "COCCOCCOCCOCC(=O)NNc1ccc(C(=O)O)cc1", "COCCOCCOCCOCC(=O)N(C)c1ccc(C(=O)O)cc1"),
    "polyamides": (
        "CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)Nc1ccc(C(=O)O)cc1",
        "CC(=O)NCC(=O)N[C@@H](C)C(=O)N[C@@H](CO)C(=O)NCC(=O)Nc1ccc(C(=O)O)cc1",
        "NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)Oc1ccc(C(=O)O)cc1",
        "CC(=O)NC(C)C(=O)NCC(=O)NC(CC(C)C)C(=O)NC(C)C(=O)N1CCCC1C(=O)O"),
    "carboxy-at-the-chain-end": (
        "OC(=O)COCCOCCOCCOCC(=O)Nc1ccc(C(=O)O)cc1", "[O-]C(=O)COCCOCCOCCOCC(=O)Nc1ccc(C(=O)[O-])cc1",
        "OC(=O)COCCOCCOCCOCCOc1ccc(C(=O)O)cc1", "[O-]C(=O)COCCOCCOCCOCCOc1ccc(C(=O)[O-])cc1"),
}
AZIDES = (
    "[N-]=[N+]=Nc1ccc(Oc2ccc(Oc3ccc(Oc4ccc({})cc4)cc3)cc2)cc1", "[N-]=[N+]=NCc1ccc(Oc2ccc(Oc3ccc(Oc4ccc({})cc4)cc3)cc2)cc1",
    "[O-][N+](=O)c1ccc(Oc2ccc(Oc3ccc(Oc4ccc({})cc4)cc3)cc2)cc1")
GROUPS = ("NC(C)=O", "CC(=O)OC", "COP(=O)(O)O", "C[NH3+]", "C(=O)[O-]", "C(=O)O", "O")
ONIUM_PHANES = (
    "[O-]C(=O)CC1CCCCC1[NH2+]C1CCC(OC2CCC(OC3CCCCO3)OC2)OC1",
    "[O-]C(=O)CC1CCCCC1[N+](C)(C)C1CCC(OC2CCC(OC3CCCCO3)OC2)OC1",
    "[O-]C(=O)C[C@@H]1CCCC[C@H]1[NH2+][C@H]1CC[C@@H](O[C@H]2CC[C@H](O[C@H]3CCCCO3)OC2)OC1",
    "[O-]P([O-])(=O)OCC1CCCCC1[NH2+]C1CCC(OC2CCC(OC3CCCCO3)OC2)OC1",
    "COP([O-])(=O)OCc1ccc(Oc2ccc(Oc3ccc([NH2+]c4ccccc4)cc3)cc2)cc1",
    "[O-]S(=O)(=O)CCc1ccc(Oc2ccc(Oc3ccc(C[NH2+]Cc4ccccc4)cc3)cc2)cc1",
    "[O-]C(=O)Cc1ccc(Oc2ccc(Oc3ccc(Oc4cc[n+](C)cc4)cc3)cc2)cc1",
)
ANION_WORDS = r"(?:acetate|phosphate|sulfonate)$"


@pytest.mark.parametrize("family", EQUAL_UNITS)
def test_equal_units_are_read_back(naming, assert_roundtrips, family):
    assert_roundtrips(EQUAL_UNITS[family], name_batch=naming.names)


@pytest.mark.parametrize("family", ACYL_CHAINS)
def test_acyl_groups_on_hetero_chains_are_read_back(naming, assert_roundtrips, family):
    assert_roundtrips(ACYL_CHAINS[family], name_batch=naming.names)


@pytest.mark.parametrize("smiles", AZIDES)
def test_a_charge_that_is_only_spelling_keeps_the_phane(naming, smiles):
    names = {group: naming.name(smiles.format(group)) for group in GROUPS}
    assert all(re.search(r"tetrabenzena[a-z]+phan(?:e|-)", name) for name in names.values()), names


@pytest.mark.parametrize("smiles", ONIUM_PHANES)
def test_a_cation_in_a_phane_prefix(naming, smiles):
    name = naming.name(smiles)
    assert name.count("-ium-") == 1 and "phan-" in name and "aminium" not in name, name
    assert re.search(ANION_WORDS, name), name


def test_a_peptide_with_a_free_acid_end_has_its_residues_cited(naming, assert_roundtrips):
    structures = ("CC(=O)NCC(=O)N[C@@H](C)C(=O)N[C@@H](CO)C(=O)NCC(=O)N[C@@H](C)C(=O)O",
                  "NCC(=O)NCC(=O)N[C@@H](CC(C)C)C(=O)NCC(=O)NCC(=O)N[C@@H](CO)C(=O)O")
    assert not any("aza" in name for name in naming.names(structures))
    assert_roundtrips(structures, name_batch=naming.names)
