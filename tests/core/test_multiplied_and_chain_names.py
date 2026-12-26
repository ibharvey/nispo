"""Multiplied units, polyesters, mixed anhydrides, 'a' chains and thioacyl prefixes must read back.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("OC(=O)CN(CC(=O)O)CCCCN(CC(=O)O)CC(=O)O", "OCc1cc(CO)cc(Oc2cc(CO)cc(CO)c2)c1",
                  "OC(=O)c1ccc(cc1)P(=S)(C)c1ccc(cc1)C(=O)O",
                  "OC(=O)c1ccc(cc1)C(c1ccc(cc1)C(=O)O)c1ccc(cc1)C(c1ccc(cc1)C(=O)O)c1ccc(cc1)C(=O)O",
                  "OC(=O)CN(CC(=O)O)CC1(CN(CC(=O)O)CC(=O)O)CC1"), id="units-joined-in-steps"),
    pytest.param(("Oc1ccc(cc1)Cc1cc(O)ccc1C(c1ccc(O)cc1)c1ccc(O)cc1",
                  "OC(=O)c1ccc(cc1)Oc1cc(C(=O)O)ccc1N(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1"),
                 id="units-nearest-the-centre"),
    pytest.param(("CCOC(=O)CCC(=O)Oc1ccc(cc1)OC(=O)CCC(=O)Oc1ccc(cc1)OC(=O)CCC(=O)OCC",
                  "CC(=O)OCCC1CCCC(CCOC(C)=O)C1CCOC=O", "COC(=O)CC(=O)O[Si](C)(C)OC(=O)CC(=O)OC",
                  "COC(=O)CCC(=O)OCCSC(=O)CCC(=O)OC", "CC(=O)OCCOC(=S)CCC(=O)OC"), id="polyesters"),
    pytest.param(("c1ccc(cc1)OCCOCCOCCOCCOCCOc1ccccc1", "OC(=O)c1ccc(cc1)OCOCCOCSCCOCCOc1ccc(cc1)C(=O)O"),
                 id="a-chains-between-units"),
    pytest.param(("COCCOCCOCCOCCC(=O)Cl", "NC(=N)CCOCCOCCOCCOCCC(N)=N", "FC(=O)CCOCCOCCOCCOCCC(=O)F",
                  "N#CCCOCCOCCOCCOCCC#N", "COCCOCCOCCOCCC(N)=O"), id="a-chains-with-a-terminal-group"),
    pytest.param(("NC(=S)C(=S)c1ccccc1C(=O)O", "ClCC(=S)c1cccc(c1)C(=O)O", "COC(=O)CC(=S)c1ccc(cc1)C(=O)O",
                  "CC(=S)C(=S)Oc1ccccc1C(=O)O"), id="thioacyl-prefixes"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
