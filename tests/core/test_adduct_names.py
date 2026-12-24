"""P-14.8 adduct names keep every component and its proportion."""

import pytest


@pytest.mark.full_only
def test_adducts_state_components_and_proportions(naming, assert_graphs):
    inputs = ("CCCO.c1ccoc1", "CCCO.c1ccoc1.c1ccoc1", "O.O.OC(=O)CCC(O)=O", "CN(C)C.FB(F)F", "CC#N.CCO.c1ccsc1")
    names = naming.names(inputs)
    assert all(name.count("\u2014") == name.count("/") > 0 for name in names)
    assert names[2].endswith("water (1/2)") and names[3].endswith("borane (1/1)")
    assert_graphs(inputs, names)
