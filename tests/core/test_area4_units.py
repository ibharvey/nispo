"""Every equal parent on one linker, and polyol esters as one multivalent ester.

Rules: P-51.3.1 with P-15.3 and P-45.2.1, and P-65.6.3.3.3 with P-52.2.5.1.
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
# Rings of the linker that are senior to those of the equal units, with as many hydroxy groups.
SENIOR_RINGS = ("OC1COC(Oc2ccc(C3Oc4cc(O)ccc4CC3O)cc2OC2OCC(O)CC2O)C(O)C1",
                "OC1COC(Oc2cc3c(cc2OC2OCC(O)CC2O)CC(O)C(O)O3)C(O)C1",
                "OCC1OCC(O)C(O)C1Oc1cc2c(cc1OC1C(CO)OCC(O)C1O)OC(O)C(O)C2")


@pytest.mark.parametrize("family", EQUAL_UNITS)
def test_equal_units_are_multiplied_and_read_back(naming, assert_roundtrips, family):
    names = naming.names(EQUAL_UNITS[family])
    assert all(re.search(r"^(?:\(.*?\)-)?(?:N|\d+),(?:N|\d+)['′]", name) for name in names), names
    assert_roundtrips(EQUAL_UNITS[family], name_batch=naming.names)


def test_ester_groups_on_a_phane_are_one_multivalent_ester(naming):
    names = naming.names(PHANE_POLYOLS)
    assert all(re.search(r"phane-[\d^,]+-diyl ", name) and "oyloxy" not in name for name in names), names


def test_the_senior_ring_is_not_a_linker(naming, assert_roundtrips):
    names = naming.names(SENIOR_RINGS)
    assert all(re.search(r"benzopyran-\d,\d-diol$", name) for name in names), names
    assert_roundtrips(SENIOR_RINGS, name_batch=naming.names)
