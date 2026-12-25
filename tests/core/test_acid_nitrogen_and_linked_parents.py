"""Names of amides, hydrazides, amidines, phosphorus and sulfur acids, and of equal units on a linker,
must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CCC(=O)NCCCNC(=O)CC", "NC(=O)NCCCNC(N)=O", "NNC(=O)c1cccc(c1)Oc1cccc(c1)C(=O)NN",
                  "NNC(=O)CCOCCC(=O)NN", "CC(=O)NNC(C)=O"), id="linked-amides"),
    pytest.param(("NC(=O)CCN[N+](=O)[O-]", "CC(=O)NCCC(N)=O", "CC(=O)N(Cl)CCC(N)=O"), id="amides-beside-other-amides"),
    pytest.param(("CC(CNN)C(=O)NN", "NNC(=O)CCC(=S)NN", "NNC(=O)CCC(=NN)NN"), id="hydrazides-beside-analogues"),
    pytest.param(("CCOC(=N)NN", "CCOC(NN)=NN", "O=CNNC", "NC(=N)NNC", "CN(C)N=NC=O"), id="nitrogen-chains"),
    pytest.param(("CCCC(=N)OOC(=N)CCC", "CN(C)CCC(=O)O", "C[N+](C)([O-])CCC(=O)O", "C[NH+]([O-])c1ccccc1"),
                 id="peroxyanhydrides-and-amine-oxides"),
    pytest.param(("CCP(=O)=NC", "OP(=O)(Cl)OCCC(=O)O", "OP(=O)(O)OP(=O)(O)OCCCCC(=O)O"), id="phosphorus-prefixes"),
    pytest.param(("OP(=O)(O)CCP(CCP(=O)(O)O)CCP(=O)(O)O", "OP(=O)(O)CP(CC)CP(=O)(O)O",
                  "OS(=O)(=O)CCP(CCS(=O)(=O)O)CCS(=O)(=O)O"), id="acids-on-phosphanes"),
    pytest.param(("CN(C)OBON(C)C", "CCN(C)O[SiH2][SiH2]ON(C)CC", "CNOBCCBONC"), id="amines-on-oxygen"),
    pytest.param(("OC(=O)c1cccc(c1)C=NN=Cc1cccc(c1)C(=O)O", "OC(=O)c1cccc(c1)C=NON=Cc1cccc(c1)C(=O)O",
                  "Oc1cccc(c1)N=CC=Nc1cccc(O)c1", "OC(=O)c1cccc(c1)N=CCCC=Nc1cccc(c1)C(=O)O"),
                 id="ylidene-linkers"),
    pytest.param(("FC([Si](F)(F)[Si](F)(F)F)[Si](F)(F)[Si](F)(F)F", "C([Ge](F)(F)[Ge](F)(F)F)[Ge](F)(F)[Ge](F)(F)F",
                  "C([Si](F)(F)[SiH2]F)[Si](F)(F)[SiH2]F"), id="fully-substituted-units"),
    pytest.param(("OS1(=O)=NCCC1C", "OS1(=O)=NCCCC1", "OS1(=O)=Nc2ccccc2C1", "O[Se]1(=O)=NCCC1", "OO[Se]O"),
                 id="hydroxy-on-chalcogens"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
