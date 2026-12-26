"""Sulfonyl and sulfinyl prefixes, labelled sulfones and tied numberings must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("O=S(=O)(Cc1ccccc1)c1ccc(Br)cc1", "O=C(O)CCS(=O)(=O)c1ccc2ccccc2c1", "CCOc1ccc(S(=O)(=O)C2CCC2)cc1",
                  "CC(C)(C)S(=O)(=O)NCc1ccco1", "C=CCS(=O)(=O)c1ccncc1"), id="sulfonyl-from-the-acid"),
    pytest.param(("Cc1ccc(S(=O)Cc2ccccc2)cc1", "CC(C)CS(=O)CCC", "Clc1ccc(S(=O)c2ccncc2)cc1",
                  "CC(C)C[S@](=O)CCC", "Cc1ccc([S@@](=O)Cc2ccccc2)cc1"), id="sulfinyl-from-the-acid"),
    pytest.param(("CCS(=O)(=[18O])CC", "OC(=O)c1ccc(S(=O)(=[18O])CCCl)cc1", "Cc1ccc(S(=[18O])Cc2ccccc2)cc1",
                  "OCCS(=O)(=[18O])Cc1ccccc1"), id="labelled-oxygen-on-sulfur"),
    pytest.param(("CC/C=C\\CC(CCO)C/C=C/CC",
                  "C/C=C\\C(O)/C=C/C", "C/C=C\\CC(N)C/C=C/C"), id="branches-that-differ-in-configuration"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
