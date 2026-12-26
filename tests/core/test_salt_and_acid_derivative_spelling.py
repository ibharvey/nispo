"""Names of salts, acid derivatives and organic antimony halides must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CC(=O)[O-].CC(=O)[O-].[Zn+2]", "CCC(=O)[O-].CCC(=O)[O-].[Fe+2]",
                  "CC(=O)[O-].CC(=O)[O-].[Cu+2]", "CC(=O)[O-].[Cu+]", "[O-]C(=O)C(=O)[O-].[Cu+2]"),
                 id="metal-salts-of-monobasic-acids"),
    pytest.param(("CNC(=S)N", "CNC(=[Te])N", "CC(=O)NC(=S)N", "CN(C)C(=S)N", "CNC(=S)NC"),
                 id="thiourea-and-analogues"),
    pytest.param(("O=C(c1ccco1)N(C(=O)c1ccco1)c1ccccc1", "O=C(C1CCCC1)C(C(=O)C1CCCC1)C(=O)O",
                  "CC(=N)NC(=O)C", "CCC(=N)NCC(=O)O"), id="acyl-and-imidoyl-prefixes"),
    pytest.param(("C[Sb](Cl)Cl", "CC[Sb](Br)C=C", "COCC[Sb](Cl)C", "C[Bi](Cl)CC", "C[Bi](Br)Br",
                  "OC(=O)c1ccc([Sb](Cl)Cl)cc1", "Oc1ccc([Sb](Cl)Cl)cc1", "C[As](Cl)Cl", "C[Sb](Cl)N=C=O"),
                 id="organic-antimony-and-bismuth-halides"),
    pytest.param(("CCCN[N-2]", "O=C(c1ccccc1)N[N-2]", "CN(C)[N-2]", "CC(=O)N[NH-]", "CC(=O)[N-]N"),
                 id="hydrazine-anions"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
