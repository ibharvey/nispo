"""Two ring nitrogens joined by a link keep their hydrogenation and the link's class.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("C1CC=CN1CN1CCC=C1", "C1Cc2ccccc2N1CCN1CCc2ccccc12", "C1CCc2ccccc2N1SSN1CCCc2ccccc12",
                  "C1CN=CN1CCCN1CCN=C1"), id="partly-saturated-pairs"),
    pytest.param(("O=C(N1CCCC1)N1CCOCC1", "O=C(n1ccnc1)n1ccnc1", "O=C(N1CCCCC1)N1CCC(O)CC1",
                  "N#CC1CCN(CC1)C(=O)N1CCOCC1", "O=C(O)C1CCN(CC1)C(=O)N1CCCCC1",
                  "C[C@H]1CCCN1C(=O)N1CCC(F)CC1"), id="carbonyl-between-two-rings"),
])
def test_linked_ring_nitrogens_round_trip(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


def test_ring_nitrogen_sulfides_keep_their_retained_rings(naming, assert_graphs):
    structures = ("c1ccc2c(c1)CCN2SC1COc2ccccc2O1", "c1ccc2c(c1)CCN2Sc1cc2ccccc2[nH]1")
    names = naming.names(structures)
    assert_graphs(structures, names, raw_only=True)
    assert not any("cyclo[" in name for name in names)
