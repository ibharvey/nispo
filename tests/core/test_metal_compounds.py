"""Names of metal salts and metallocenes must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CCC(=O)[O-].CCC(=O)[O-].CCC(=O)[O-].[Bi+3]", "CC(=O)[O-].CC(=O)[O-].[Mn+2]",
                  "[O-]S(=O)(=O)[O-].[Cu+2]", "CCCC(=O)[O-].CCCC(=O)[O-].[Pb+2]",
                  "OC(=O)CC(=O)[O-].OC(=O)CC(=O)[O-].[Sn+2]"), id="open-shell-and-lone-pair-cations"),
    pytest.param(("[Na+].[Na+].[S-2]", "[O-2].[Mg+2]", "[K+].[SH-]"), id="chalcogenides"),
    pytest.param(("[Fe+2].[cH-]1cccc1.[cH-]1cccc1", "OC(=O)CCC[c-]1cccc1.[cH-]1cccc1.[Fe+2]",
                  "CN(C)CC[c-]1cccc1.[cH-]1cccc1.[Ru+2]", "O=C(NC)[c-]1cccc1.[cH-]1cccc1.[Fe+2]",
                  "CC(=O)N(C)[c-]1cccc1.[cH-]1cccc1.[Fe+2]"), id="metallocenes-with-one-group"),
    pytest.param(("CC[c-]1cccc1.CC[c-]1cccc1.[Fe+2]", "OC(=O)[c-]1cccc1.CC[c-]1cccc1.[Fe+2]",
                  "CCC(=O)[c-]1cccc1.CCC(=O)[c-]1cccc1.[Ru+2]", "NC(=O)[c-]1cccc1.NC(=O)[c-]1cccc1.[Fe+2]",
                  "OCC[c-]1cccc1.CC[c-]1cccc1.[Fe+2]"), id="metallocenes-with-a-group-on-each-ring"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
