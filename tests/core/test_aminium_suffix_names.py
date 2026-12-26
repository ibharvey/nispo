"""Substituent and oxylium names built on an amine must read back to the same graph.

The structures were drawn for these tests; OPSIN reads the cation and the parent separately.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("C[N+](C)(C)CCCC(=O)[O-]", "C[N+](C)(C)CC(O)CC(=O)[O-]", "C[NH2+]C(C)C(=O)[O-]",
                  "C[N+](C)(C)[C@@H](Cc1ccccc1)C(=O)[O-]", "C[N+](C)(C)CC[CH+]C"), id="on-an-ion"),
    pytest.param(("C[N+](C)(C)CCOP(=O)([O-])OCC", "CC[N+](CC)(CC)CCOP(=O)([O-])OC", "C[N+](C)(C)CCOS(=O)(=O)[O-]",
                  "C[NH+](C)CCOP(=O)([O-])OC"), id="in-an-ester-group"),
    pytest.param(("CC(C)N(C(C)C)[O+]", "C1CCCCC1N(C)[O+]", "C=CCN(C)[O+]", "CC(C)(C)N[O+]"), id="oxylium-on-an-amine"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures))
