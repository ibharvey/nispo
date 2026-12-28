"""Every equal parent on one linker, polyol esters as one multivalent ester, and the rank of partial phosphates.

Rules: P-51.3.1 with P-15.3 and P-45.2.1, P-65.6.3.3.3 with P-52.2.5.1 and P-51.4.1.1, and P-67.1.3.2 with P-41 and
P-42: a hydrogen phosphate or sulfate that bears an organyl group is an ester, junior to those of carbon acids.
The structures were drawn for these tests. The oracle reads no phane names; only their kind is looked at.
"""

import re

import pytest

pytestmark = pytest.mark.full_only

EQUAL_UNITS = {
    "amides": (
        "CC(=O)NCCN(CCNC(C)=O)CCNC(C)=O", "CC(=O)NCC(CNC(C)=O)(CNC(C)=O)CNC(C)=O", "O=CNc1cc(NC=O)c(NC=O)c(NC=O)c1NC=O",
        "CC(=O)NC1CC(NC(C)=O)CC(CC2CC(NC(C)=O)CC(NC(C)=O)C2)C1", "CC(=O)NCC(=O)NC1CCC(CC1)OC1CCC(CC1)NC(=O)CNC(C)=O"),
    "acids": (
        "OC(=O)CNC(=O)CSSCC(=O)NCC(=O)O", "OC(=O)CC(C(=O)O)CC(=O)OCC(C)OC(=O)CC(CC(=O)O)C(=O)O",
        "CCC(CC)(C(=O)O)C(=O)NCCNC(=O)C(CC)(CC)C(=O)O", "OC(=O)CSCC(C)SCC(=O)O",
        "O=C(O)c1ccc(OC(=O)[C@H](N)CSSC[C@@H](N)C(=O)Oc2ccc(cc2)C(=O)O)cc1",
        "OC(=O)CC[C@@H](C)C(=O)OCCOC(=O)[C@H](C)CCC(=O)O", "OC(=O)CC[C@@H](C)C(=O)OCCOC(=O)[C@@H](C)CCC(=O)O"),
    # The chain of the segment goes on beyond the unit: its locants are those of the whole chain.
    "substituted-segments": (
        "OC(=O)CNC(C(N)=O)CSSCC(C(N)=O)NCC(=O)O", "OC(=O)c1ccc(cc1)NC(CO)CSSCC(CO)Nc1ccc(cc1)C(=O)O",
        "OC(=O)c1ccc(cc1)NC(C(F)F)CSSCC(C(F)F)Nc1ccc(cc1)C(=O)O", "OC(=O)c1ccc(cc1)NC(Cl)CSSCC(Cl)Nc1ccc(cc1)C(=O)O"),
    "ring-ketones": ("O=C1OCCC1NC1CCOC1=O", "O=C1CCOC(=O)C1SC1C(=O)CCOC1=O", "O=C1NCC(CC2CNC(=O)CC2=O)C(=O)C1"),
}
PHANE_POLYOLS = (
    "CC(=O)OC1CC(OC2CCC(OC3CCC(OC4CCCCO4)OC3)OC2OC(=O)CC)CCO1",
    "CC(=O)Oc1cccc(Oc2cccc(Oc3cccc(Oc4cccc(OC(=O)CCC)c4)c3)c2)c1",
    "CC(=O)OC1CC(OC2CCC(OC3CCC(OC4CCCCO4)OC3)OC2OC(C)=O)CCO1")
# Each with a place for the group on phosphorus: free, methylated or bound to another alcohol.
PHOSPHATES = (
    "CC(=O)OCCOP(=O)(O{0})O{0}", "CCCC(=O)OC[C@H](COP(=O)(O{0})OCCN)OC(=O)CCC", "COC(=O)c1ccc(OP(=O)(O{0})O{0})cc1",
    "COC(=O)CCOP(=O)(O{0})OCCC(=O)OC", "CC(=O)OCC(COP(=O)(O{0})O{0})OC(C)=O", "CC(=O)OCCOP(=O)(O{0})OP(=O)(O{0})O{0}",
    "CC(=O)OCC(O)COP(=O)(O{0})OCC(O)COC(C)=O", "COS(=O)(=O)CCOP(=O)(O{0})O{0}",
    "CC(=O)OCC(COP(=O)(O{0})OCC(COC(C)=O)OC(C)=O)OC(C)=O", "CC(=O)OCC(COP(=O)(O{0})OCCNC)OC(C)=O")
SENIOR_ESTER = r"(?:oate|acetate|sulfonate|carbonate)$"
SULFATES = ("CC(=O)OCCOS(=O)(=O)O", "COC(=O)c1ccc(OS(=O)(=O)O)cc1", "CC(=O)OCC(COS(=O)(=O)O)OC(C)=O",
            "CC(=O)OC1CCC(OS(=O)(=O)O)CC1OS(=O)(=O)O")
# Two glycerol units on one chain with six heterounits: like acids, unlike acids and a free hydroxy group.
LINKED_GLYCEROLS = (
    "CCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](O)COP(=O)(O)OC[C@@H](COC(=O)CCC)OC(=O)CCC)OC(=O)CCC",
    "CCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](O)COP(=O)(O)OC[C@@H](COC(=O)CC)OC(=O)CCC)OC(=O)CCCCC",
    "CCCC(=O)OC[C@H](COP(=O)(O)OC[C@@H](O)COP(=O)(O)OC[C@@H](CO)OC(=O)CC)OC(=O)CC")
# Esters of thio and imidic acids are esters of carbon acids too; the coenzyme A chain holds seven heterounits.
THIOESTERS = (
    "CC(=O)SCCOP(=O)(O)O", "CSC(=O)[C@H](O)COP(=O)(O)O", "CC(=S)OCCOP(=O)(O)O", "CC(=N)OCCOP(=O)(O)O",
    "CC(=NOS(=O)(=O)O)SC1CCCCO1", "CC(=O)SCCNC(=O)CCNC(=O)C(O)C(C)(C)COP(=O)(O)O",
    "CCCCCCCCCCCCCCCCC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)"
    "[C@@H]1OP(=O)(O)O")
# Rings of the linker that are senior to those of the equal units, with as many hydroxy groups.
SENIOR_RINGS = ("OC1COC(Oc2ccc(C3Oc4cc(O)ccc4CC3O)cc2OC2OCC(O)CC2O)C(O)C1",
                "OC1COC(Oc2cc3c(cc2OC2OCC(O)CC2O)CC(O)C(O)O3)C(O)C1",
                "OCC1OCC(O)C(O)C1Oc1cc2c(cc1OC1C(CO)OCC(O)C1O)OC(O)C(O)C2")
PHOSPHATE_PARENTS = (
    # Classes 10 and below, and lactones, which are named as heterocycles, are junior to every ester.
    "CC(=O)NCCOP(=O)(O)O", "CC(=O)CCOP(=O)(O)O", "OCCOP(=O)(O)OC", "O=C1CCC(COP(=O)(O)O)O1",
    "CC(=O)ON=C1CCC(OP(=O)(O)O)CC1",
    # P-41, class 4: anions precede every ester.
    "CC(=O)OCCOP(=O)([O-])[O-]", "CC(=O)OCCOP(=O)(O)[O-]", "CC(=O)OCC(COC(C)=O)OP(=O)([O-])OCCN")
ACIDS = ("OC(=O)CCOP(=O)(O)O", "CC(=O)OCC(C(=O)O)OP(=O)(O)O", "CC(=O)OCCP(=O)(O)O", "CC(=O)OCCS(=O)(=O)O",
         "OP(=O)(O)CCOP(=O)(O)OC", "COC(=O)CCOP(=O)(O)OCCC(=O)O")

# Carbonic acid and its analogues keep the hydrogen atom of their own OH or SH group.
CARBONIC_ACIDS = ("O=C(O)OCCOP(=O)(O)O", "O=C(S)OCCOP(=O)(O)O", "N=C(O)OCCOP(=O)(O)O", "OC(=O)NCCOP(=O)(O)OC",
                  "O=C(O)OCC(OC(C)=O)COP(=O)(O)O", "CC(O)=CCOP(=O)(O)O")


@pytest.mark.parametrize("family", EQUAL_UNITS)
def test_equal_units_are_multiplied_and_read_back(naming, assert_roundtrips, family):
    names = naming.names(EQUAL_UNITS[family])
    assert all(re.search(r"^(?:\(.*?\)-)?(?:N|\d+),(?:N|\d+)['′]", name) for name in names), names
    assert_roundtrips(EQUAL_UNITS[family], name_batch=naming.names)


def test_ester_groups_on_a_phane_are_one_multivalent_ester(naming):
    names = naming.names(PHANE_POLYOLS)
    assert all(re.search(r"phane-[\d^,]+-diyl ", name) and "oyloxy" not in name for name in names), names


@pytest.mark.parametrize("group", ("", "C"))
def test_a_partial_phosphate_is_junior_like_a_full_one(naming, assert_roundtrips, group):
    structures = [smiles.format(group) for smiles in PHOSPHATES]
    names = naming.names(structures)
    assert all(re.search(SENIOR_ESTER, name) and " hydrogen " not in name for name in names), names
    assert_roundtrips(structures, name_batch=naming.names)


def test_a_multiplied_acid_with_a_numeral_stem_is_enclosed(naming, assert_roundtrips):
    """P-16.3.4: two hexadecanoate ions are no dihexadecanoate, nor compound units with bis."""
    structures = ["CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCCCCCCCCCC",
                  "CCCCCC(=O)OCC(COP(=O)(OC)OC)OC(=O)CCCCC", "CCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OC)OC(=O)CCCCCCCCC"]
    names = naming.names(structures)
    assert all(re.search(r" di\([a-z]+anoate\)$", name) for name in names), names
    assert_roundtrips(structures, name_batch=naming.names)


def test_a_sulfate_monoester_is_junior_to_a_carboxylic_ester(naming, assert_roundtrips):
    names = naming.names(SULFATES)
    assert all("sulfooxy" in name and re.search(SENIOR_ESTER, name) for name in names), names
    assert_roundtrips(SULFATES, name_batch=naming.names)


def test_glycerol_units_linked_by_phosphates_are_one_chain(naming, assert_roundtrips):
    names = naming.names(LINKED_GLYCEROLS)
    assert all(re.search(r"diphosphapentadecane-[\d,]+-(?:tri|tetra)yl ", name) for name in names), names
    assert_roundtrips(LINKED_GLYCEROLS[:1], name_batch=naming.names)      # the oracle reads no unlike anions


def test_a_phosphate_stays_the_parent_beside_junior_classes_and_as_anion(naming, assert_roundtrips):
    names = naming.names(PHOSPHATE_PARENTS)
    assert all(name.endswith("phosphate") for name in names), names
    assert_roundtrips(PHOSPHATE_PARENTS, name_batch=naming.names)


def test_a_free_acid_stays_the_parent(naming, assert_roundtrips):
    names = naming.names(ACIDS)
    assert all(name.endswith("acid") for name in names), names
    assert_roundtrips(ACIDS, name_batch=naming.names)


def test_a_free_carbonic_acid_keeps_its_hydrogen(naming, assert_roundtrips):
    assert_roundtrips(CARBONIC_ACIDS, name_batch=naming.names)


def test_a_thioester_or_imidate_is_senior_to_a_phosphate(naming, assert_roundtrips):
    names = naming.names(THIOESTERS)
    assert all(re.search(r" .*(?:thioate|imidate)$", name) and "phosphate" not in name for name in names), names
    assert_roundtrips(THIOESTERS, name_batch=naming.names)


def test_the_senior_ring_is_not_a_linker(naming, assert_roundtrips):
    names = naming.names(SENIOR_RINGS)
    assert all(re.search(r"benzopyran-\d,\d-diol$", name) for name in names), names
    assert_roundtrips(SENIOR_RINGS, name_batch=naming.names)
