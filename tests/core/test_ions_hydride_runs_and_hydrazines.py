"""Configured ions, runs of one heteroatom, labelled ethers and hydrazines must read back to the same graph.

The structures were drawn for these tests. OPSIN reads no r and s descriptors, so
that the configurations here are R, S, E and Z.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CC[P@@+]1(C)CCCC(O)C1", "CC[As@@+]1(C)CCCC(O)C1", "CC[N@@+]1(C)CCc2ccccc21",
                  "C[P+]1(C)CCC[C@H](O)C1", "C[C@H](O)C[S+](C)C"), id="configured-onium-ions"),
    pytest.param(("O=C([N-]C)c1ccc(/C=C/C)cc1", "O=C([N-][n+]1ccccc1)C[C@H](C)F", "O=C([N-]C)[C@H]1CCCO1"),
                 id="configured-acyl-groups-on-an-anion"),
    pytest.param(("C[N+]1(C)CC[CH-]c2ccccc12", "C[N+]1(C)C[CH-]C=CC1", "C1[N-]Cc2ccccc12",
                  "C[P+]1(C)CC[CH-]c2ccccc12"), id="site-of-the-ring-anion"),
    pytest.param(("CC/C=C(\\CCO)CCCC", "CC/C=C(\\CCC#N)CCCC", "O=C(O)/C(=C/CC)CCCC",
                  "CC/C=C(\\CCO)CCC[C@H](C)F"), id="configured-double-bond-outside-the-chain"),
    pytest.param(("C[18O]CCCOC", "C[18O]CCCOCCCO[13CH3]", "[13CH3]C(COC(C)=O)[14CH3]",
                  "[2H]C([2H])(OO)c1ccccc1", "[2H]C(=O)c1ccccc1"), id="labelled-ethers-alkyls-and-peroxols"),
    pytest.param(("CC(CC(=O)O)SSSC", "CC(CC(=O)O)[SH2]SC", "CC(CC(=O)O)S[SH3]", "CC(CC(=O)O)OOC",
                  "CC(CC(=O)O)[PH3]PC", "[SiH3]SSSC"), id="runs-of-one-heteroatom"),
    pytest.param(("NCC(CCPP)CC", "N#CC(CCSSS)CC", "C1C[SH2]CCC1c1ccc(C(N)=O)cc1", "C1C[SH2]CCC1SCC(=O)O",
                  "c1ccncc1S[Se]c1cccnc1"), id="suffix-beside-a-hydride-prefix"),
    pytest.param(("CC=[N+](F)[O-]", "CC(CCl)=NCl", "C1CCCCC1=NI", "C/C=N/Cl"), id="halogen-on-an-imine"),
    pytest.param(("OC(=O)CN=[SiH]C", "OC(=O)CN=P(C)(C)C", "NCCN=[SiH2]", "[GeH2]=N[GeH3]"),
                 id="hydride-ylidene-on-nitrogen"),
    pytest.param(("ClNN=[SiH2]", "C[SiH2]NNC", "CN(C)N=[Si](C)C", "FN(F)N(F)c1ccccc1", "CNN=C(C)CC",
                  "C/C=N/NC", "C[C@H](F)NN=C"), id="substituted-hydrazines"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
