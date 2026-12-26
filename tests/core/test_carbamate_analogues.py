"""Esters and anions of carbamic acid and its chalcogen analogues must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CCSC(=S)N(C)C", "CCOC(=S)NCC", "CCSC(=O)NC", "CC[Se]C(=O)NC", "C[Se]C(=[Se])N(C)C"),
                 id="simple-esters"),
    pytest.param(("O=C(SCc1ccc(Cl)cc1)N(CC)CC", "CC(C)N(C(C)C)C(=O)SCC(Cl)=CCl", "CN(CC)C(=S)SC",
                  "CSC(=S)Nc1cccnc1", "CN(C)C(=S)Sc1ccc([N+](=O)[O-])cc1"), id="substituted-esters"),
    pytest.param(("C[C@H](CC)SC(=S)NC", "CC[C@H](C)NC(=S)OC"), id="configured-esters"),
    pytest.param(("CNC(=S)[S-]", "CCN(CC)C(=S)[S-].[Na+]"), id="dithiocarbamate-anions"),
    pytest.param(("COC(=O)N(CC)CC", "CN(C)C(=O)Oc1ccccc1", "COC(=O)N(C)CC", "CC(C)(C)OC(=O)NCCCl"),
                 id="carbamates"),
    pytest.param(("CN(C)C(=O)SCC(=O)O", "CSC(=S)N1CCCC1", "CSC(=S)NN"), id="other-parents"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
