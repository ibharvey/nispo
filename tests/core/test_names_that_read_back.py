"""Groups that were once written so that the name described another molecule.

Every structure was drawn for these tests and must read back to the same graph.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("N#COC(=N)CCCC(=O)O", "NOC(=N)c1ccc(CC(=O)O)cc1", "COP(=O)(OC)C(=N)CCC(=O)O",
                  "FOC(=N)C1CCN(CC(=O)O)C1", "OB(O)OC(=N)CCC(=O)O", "CSC(=N)CCCC(=O)O"), id="carbonimidoyl"),
    pytest.param(("CC(N)=NCCCCC(=O)O", "CCC(N)=Nc1ccc(CC(=O)O)cc1", "NC(=NCCC(=O)O)c1ccccc1",
                  "CC(Cl)=NCCCCC(=O)O"), id="amidine-ylidene"),
    pytest.param(("CCOOSCCCC(=O)O", "CC(=O)OOSCCC#N", "COOSc1ccc(CC(=O)O)cc1"), id="sulfenyl-peroxide"),
    pytest.param(("O=C([O-])N=NC1CCCCC1", "O=C([O-])N=Nc1ccc(CO)cc1", "O=C([O-])c1ccc(CCO)cc1"),
                 id="carboxylate-anions"),
    pytest.param(("O=[N+]([O-])N=C1NCCCO1", "O=[N+]([O-])N=C1CCCC1", "O=NN(CCO)CCC", "COCCN(C)[N+](=O)[O-]",
                  "O=[N+]([O-])N=c1cc[nH]cc1", "CCCC(=O)[N+](=O)[O-]", "CCC(C)C(=O)N=O"), id="nitro-and-nitroso"),
    pytest.param(("PN(P)c1cccnc1", "CC(=O)Nc1cccc(N(P)P)c1", "OCc1ccc(cc1)N(B)B"), id="two-phosphanyl-groups"),
    pytest.param(("O=C=NCCCS(=O)(=O)O", "N#CSCCCS(N)(=O)=O", "S=C=Nc1cccc(S(=O)(=O)O)c1",
                  "CCS(=N)(=O)CC", "N#CN=S(=O)(C)CC", "N#CN=NCCOC(=N)N"), id="pseudohalides-and-sulfoximides"),
    pytest.param(("C=CCC(=S)N(C)CCO", "CCC(=S)NNC(=O)CC", "C=CCC(=S)NSc1ccncc1", "CCCC(=S)NOC(C)C"),
                 id="thioamides"),
    pytest.param(("O=P(O)(CP(=O)(O)O)OCC1COCC1O", "O=P(O)(CC)OCC(N)C(=O)O"), id="phosphonic-oxy-groups"),
])
def test_the_group_reads_back(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("structures", [
    pytest.param(("CCC(=S)CCC#N", "CCC(=O)CC(=S)CC#N", "N#CCCC(=S)OC"), id="thiocarbonyl-beside-nitrile"),
    pytest.param(("CC(C)SSC#N", "CSSC(=O)CCC(N)=O", "CSSC(=O)OCCCN", "CCSSc1cc[nH]n1"), id="disulfanyl"),
    pytest.param(("NS(=O)(=O)C(O)c1ccccc1", "NS(=O)(=O)C(F)(F)c1ccncc1", "CCN(CC)S(=O)(=O)Nc1ccccc1"),
                 id="sulfonamides"),
    pytest.param(("NC(=N)N=Cc1ccc(Cl)cc1", "CC(=O)P(=O)(O)CCC(=O)O", "O=C([O-])N=Nc1ccc(Cl)cc1"),
                 id="amidine-phosphinic-diazene"),
    pytest.param(("CC(=O)OC(=O)[C@@H](N)CC#CC1CCCO1", "C[S+](CCO)S(=O)CC", "CC[S+](C)C(=O)CC#N", "COC1=CC=C2C=CC=CC=CC=C1C=N2"),
                 id="stereo-sulfonium-bridge"),
])
def test_neighbouring_groups_read_back(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
