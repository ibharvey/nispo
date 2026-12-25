"""Names of heteroatom rings, enynes and labelled groups must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("O=S1(=O)CCCCCCCNCCC1", "N=S1(=O)CCCCC[SH2]CCCCC1", "N=S1(=O)CCC[SH2]CC[Se]CC1",
                  "CP1CCCCCC[SH4]CCCOC1", "CN=S1(=O)CCNCCCCCCC1"), id="lambda-on-its-own-heteroatom"),
    pytest.param(("CB1CCCCSCCCOCCC1", "CC1=CCCCCOCCNCCC1", "CC1CCCCCCSCCCCNC1"),
                 id="several-elements-in-one-ring"),
    pytest.param(("C(CN1CCCCCCCCCCCCC1)N1CCCCCCCCCCCCC1", "C1CCCCCC(OC2CCCCCCCCCS2)SCCC1"),
                 id="two-heteroatom-rings-on-a-linker"),
    pytest.param(("CC=CC#CC#CCO", "C#CCC=CCC#CCCC=CCl", "C1CCC#CC=CCCC#CCC1", "CCC#CC=CC#CCCc1ccccc1"),
                 id="one-or-more-ene-with-several-yne"),
    pytest.param(("[2H]CC(C)CC1CCCCC1", "[2H]C([2H])([2H])C(CC)CCF", "[3H]CC(C)Cc1ccncc1",
                  "[2H]C([2H])[Si](C)(CC)CC", "[2H]C([2H])([2H])[Ge](C)(C)C"), id="labelled-alkyl-groups"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
