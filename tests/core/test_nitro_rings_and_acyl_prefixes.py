"""Names of substituted acids, amides, nitro rings and tied chains must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("O=[N+]([O-])c1cnc2cc(Sc3ccccc3)ccc2c1", "O=[N+]([O-])c1ccc2cc(OC)ccc2c1",
                  "O=[N+]([O-])c1ccc2c(ccn2Cc2ccccc2)c1", "O=[N+]([O-])c1ccc2ncc(OCC)nc2c1",
                  "Fc1ccc2ccccc2c1CCc1ccc2cc([N+](=O)[O-])ccc2c1Cl"), id="nitro-group-on-a-ring-system"),
    pytest.param(("FC(CCC(CCl)CF)Cl", "ClC(CCC(CBr)CCl)Br", "CC(F)COCC(C)[37Cl]", "CCS(=O)CCSC",
                  "CSCC(C)S(=O)C"), id="tied-chain-numbering"),
    pytest.param(("C[C@H](Cl)C(=O)N1CCC[C@H]1C(=O)O", "C[C@@H](CS)C(=O)NCC(=O)O", "C[C@H](F)C(=O)Oc1ccccc1C(=O)O",
                  "CC[C@@H](C)C(=O)c1ccc(C(=O)O)cc1", "O=C(/C(C)=C/c1ccccc1)Nc1ccccc1C(=O)O",
                  "C[C@H](Cl)C(=N)NCC(=O)O"), id="configured-acyl-group"),
    pytest.param(("CC(=O)SCC(=O)O", "N#COCC(=O)O", "N#CSCC(=O)Cl", "CC(=S)OCC(=O)O", "CC(=O)SC(C(=O)O)c1ccccc1",
                  "O=S(C(=O)O)c1ccccc1"), id="senior-class-beside-a-chalcogen-group"),
    pytest.param(("[N-]=[N+]=C(C(=O)O)c1ccccc1", "[N-]=[N+]=C(C)C(=O)Cl", "S=C(C(=O)O)C(=O)O", "O=C(Cl)CC(=S)C",
                  "N#CC(=S)c1ccc(C(=O)Cl)nc1", "CC(=S)C1CCC(C(=O)Br)CC1"), id="senior-class-beside-diazo-or-thioxo"),
    pytest.param(("C[Si](C)(N(C)C(=O)CC)N(C)C(=O)CC", "C[Ge](C)(NC(=O)c1ccccc1)NC(=O)c1ccccc1",
                  "C[Si](NC(C)=O)(NC(C)=O)NC(C)=O", "C[Si](C)(NC(C)=O)CC[Si](C)(C)NC(C)=O",
                  "C[Si](C)(NC(C)=O)NC(=O)CC"), id="amides-on-silicon"),
    pytest.param(("NNN=C=O", "NNNNN=C=O", "CN(N=C=O)NNC", "O=C=NN(CCl)N", "O=C=NN(CC)[N+](=O)[O-]"),
                 id="isocyanato-nitrogen-chain"),
    pytest.param(("NC(=O)CNCC(=O)O", "NC(=O)CCc1ccccc1C(=O)NC", "CNC(=O)COc1ccccc1C(=O)O",
                  "O=C(COc1ccccc1C(=O)O)Nc1ccncc1", "NC(=O)COC(C)=O", "CC(Oc1ccccc1C(=O)O)C1CC1"),
                 id="subordinate-amide-chain"),
    pytest.param(("CNC(=O)CCc1cccc(CCC(N)=O)c1", "CCN(CC)C(=O)CN(Cc1ccccc1)CC(N)=O",
                  "CNC(=O)/C=C/c1ccc(CCC(N)=O)cc1", "N[C@@H](CCO)C(=O)NCC(=O)N[C@@H](C)C(N)=O"), id="amide-with-more-prefixes"),
    pytest.param(("CCOc1ccc2ncccc2c1N=C=O", "O=C=NCCc1ccc2cnccc2c1", "O=C=Nc1cc2occc2cc1Cl", "Clc1cc2ncccc2cc1SC#N",
                  "CCc1ccc2ccc[n+]([O-])c2c1", "Clc1cc[n+]([O-])c2ccccc12", "CCc1c[n+]([O-])c2ccccc2[n+]1[O-]"),
                 id="pseudohalogens-and-n-oxides-of-fused-rings"),
    pytest.param(("C/C=C/C(=O)OC[C@@H](CO)OC(=O)/C=C/C", "CC/C=C\\CC(=O)OCC(F)COC(=O)C/C=C\\CC",
                  "C/C=C/C(=O)Oc1ccc(OC(=O)/C=C/C)cc1", "O=C(/C=C/c1ccco1)OCCOC(=O)/C=C/c1ccco1",
                  "CC/C=C/C(=O)OCC(COC(=O)/C=C/CC)OC(=O)/C=C/CC"), id="equal-unsaturated-esters-of-a-polyol"),
    pytest.param(("NC[SiH2]C1([SiH](C)N)CCCC1O", "NC[SiH2]c1cc([SiH](C)N)cc(C(=O)O)c1"),
                 id="prefixes-with-equal-letters"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
