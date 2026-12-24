"""Locants without a choice are left out (P-14.3.4) and small heterorings keep Hantzsch-Widman names (P-22.2.2)."""

import pytest


@pytest.mark.full_only
def test_only_possible_positions_have_no_locants(naming, assert_graphs):
    inputs = ("C#Cc1cccnc1", "ClC#Cc1cccnc1", "C[Si](C)(C)C#Cc1ccco1", "FC(F)(F)C(F)(F)c1ccco1",
              "BrC#CBr", "FC=Cc1ccco1", "CC#Cc1cccnc1")
    names = naming.names(inputs)
    assert not any("yn-1-yl" in name for name in names[:3])
    assert "(pentafluoroethyl)" in names[3]
    assert "2-" in names[5] and "prop-1-yn-1-yl" in names[6]
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_small_heteromonocycles_are_not_carbocycles_with_replacement_prefixes(naming, assert_graphs):
    inputs = ("O=C1C=CPC=C1", "OC1CC[Si](C)(C)C1", "NNC1=NCCO1", "NNC1CCPC1", "C[Si](C)(C)n1ccc(C)n1",
              "O=C1CCCP1c1ccccc1", "C1CC(c2cc[pH]c2)CCO1", "OCC1CC[SiH2]CC1")
    names = naming.names(inputs)
    assert not any("cyclo" in name for name in names)
    assert_graphs(inputs, names)
