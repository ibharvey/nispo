"""Fusion names, multiplied prefixes and cited configurations must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("O=C1N(C)C(=O)c2cc3c(cc12)C(=O)N(C)C3=O", "c1cc2cc3[nH]ccc3cc2[nH]1", "Cc1ccc2cc3nc(C)ccc3cc2n1",
                  "c1cnc2c(n1)c1nccnc1c1nccnc12", "C1CC2CC3CCCNC3CC2NC1"), id="like-rings-on-one-benzene-ring"),
    pytest.param(("O1CC=2C=3C4=C(C5=CC=6C(N=CC=CC6)=CC5=CC4=CC2)C=CC13", "C1=C2C=CC3=CC4=CC=5C=C6C=NC=CC6=CC5C=C4C1=C23",
                  "c1ccc2c(c1)cc1ccc3coc4ccc2c1c34", "c1cc2ccc3cccc4c5c6ccoc6ccc5c(c1)c2c34"),
                 id="attached-components-kept-whole"),
    pytest.param(("O=C(c1ccc(cc1)-c1ccccc1)c1ccc(cc1)-c1ccccc1", "SSc1cc(SS)cc(SS)c1", "SSCCCCSS"),
                 id="multiplied-assemblies-and-peroxols"),
    pytest.param(("CC1=N\\CCCC\\C=C/1", "OC(=O)c1ccc(cc1)/C=C\\c1ccncc1", "O=C1NC(=O)c2cc(/C=C/Cl)ccc21"),
                 id="double-bond-descriptors"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
