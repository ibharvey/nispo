"""Fast-mode prefixes that share one atom must not run into each other.

'dicarboxymethyl' is one methyl group with two carboxy groups, and 'ethylmethylmethylidene' hides
where one prefix ends. The molecules were drawn for these tests.
"""

import pytest

pytestmark = pytest.mark.fast_only


@pytest.mark.parametrize("structures", [
    pytest.param((
        "CCCC(C)=NC1CCC(O)CC1", "ClCC(C)=Nc1ccccc1O", "CCC(c1ccccc1)=Nc1ccccc1O",
        "CCC(CC)=Nc1cccc(Cl)c1", "CCCC(CC)=NNC(=S)N(C)c1ccccc1",
    ), id="two-groups-on-an-imine-carbon"),
    pytest.param((
        "CC[N+](O)([O-])CCP(=O)(O)O", "CC[N+](C)([O-])CCP(=O)(O)O", "C[N+](CC)(CCC)CCS(=O)(=O)O",
    ), id="groups-on-a-cationic-nitrogen"),
    pytest.param((
        "ClCP(CCl)c1ccc(P(CCl)CCl)cc1", "FC(F)(F)P(C(F)(F)F)c1cccc(Cl)c1",
        "OC(=O)CP(CC(O)=O)c1cccc(P(CC(O)=O)CC(O)=O)c1", "O=P(CC(O)=O)(CC(O)=O)c1ccc(O)cc1",
    ), id="substituted-groups-on-phosphorus"),
    pytest.param((
        "CP(=O)(O[Si](CC)(CC)CC)O[Si](CC)(CC)CC", "COP(=O)(OCCl)OCCl", "CP(=O)(OCOC)OCOC",
        "CP(=O)(OCc1ccccc1)OCc1ccccc1", "CC(C)OP(C)(=O)OC(C)C",
    ), id="two-equal-ester-groups"),
    pytest.param((
        "[AsH4+]", "[SbH4+]", "[TeH3+]", "[IH2+].[Cl-]", "[Na+].[Cl-]",
    ), id="hydronated-hydrides"),
    pytest.param((
        "O=C1[N-]C(=O)c2ccc(Cl)cc12", "O=C1[N-]C(=O)c2cc(C)ccc12", "O=C1C=Cc2ccccc2[N-]1",
    ), id="ring-amide-anions"),
])
def test_fast_names_keep_the_structure(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
