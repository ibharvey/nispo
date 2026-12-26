"""Names on heteroatom chains, their amines, nitriles and rings must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("C=[SiH][SiH]=CC", "C=PPP=CC", "C=POP=C", "C=[SiH]O[SiH2]O[SiH]=C", "C=POP(C)OP=C"),
                 id="ylidenes-on-a-hydride-chain"),
    pytest.param(("[SnH3]P=[SnH]P[SnH3]", "[SnH2]=P[SnH3]", "[SiH3]P=[SiH]P=[SiH2]"),
                 id="unsaturated-alternating-chain"),
    pytest.param(("P=NPN=P", "CP(C)N=PC", "CP(C)NP(C)C", "[SiH3]N=[SiH]N=[SiH2]", "CP(C)N(C)P(C)C",
                  "CP=NP(C)N=P"), id="nitrogen-between-like-hydrides"),
    pytest.param(("COCCOCCOCCOCCNCCF", "CN(C)COCCOCCOCCOC", "CSCCOCCSCCOCCN(C)CCC=C",
                  "COCCOCCOCCOCCN(C)CCSCCSCCSCCSC"), id="substituted-amine-on-a-replacement-chain"),
    pytest.param(("c1ccpc(c1)P(C)c1cccs1", "C1CCPC1Pc1cc2ccccc2o1", "C1CC[SiH2]C1[SiH2]c1ccc2occc2c1"),
                 id="ring-and-hydride-with-the-same-element"),
    pytest.param(("CSSC#N", "CCSS(C)(C)C#N", "C[Se][Se](C)(C)[Se]C#N", "c1ccccc1S(Cl)(Cl)SC#N", "SSSC#N"),
                 id="nitrile-on-a-chalcogen-chain"),
    pytest.param(("[SH3]CCC(CC(=O)O)CC[SH5]", "PCC(CC(=O)O)C[PH4]", "OC(=O)C(CP)(C[PH4])C[AsH2]",
                  "OC(=O)c1ccc(C[SH3])cc1"), id="lambda-prefixes-on-acids"),
    pytest.param(("OC(=O)CC[PH3]C", "C[PH3]CCO", "C[Te](C)(C)[Te]C", "CS(F)(F)SCC", "C[SeH2][Se]CC"),
                 id="lambda-centres-beside-carbon"),
    pytest.param(("C=CCCN(C)CCC", "C=CCCN(CC)CCC", "CC=CCN(C)CCC", "C=C(C)CCN(C)CC", "CC(C)=CCN(C)CCC"),
                 id="amines-with-alkenyl-groups"),
    pytest.param(("C1CC[Si]12CC1CCC(C2)CC1", "C1CC[Ge]12OC1CCC(C2)CC1", "C1CC[Si]12OCC1CCC(C2)CC1"),
                 id="spiro-heteroatom-in-a-bridged-ring"),
    pytest.param(("[C]=NOCC", "[C]=NCC(C)C"), id="divalent-carbon-imines"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
