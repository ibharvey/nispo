"""Names of fused, bridged and spiro ring systems and of ring ions must read back to the same graph.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("CC1OCc2cccc3cccc1c23", "O=C1SCc2cccc3cccc1c23", "FC1CCC2OC3CCC4CC5C6CCCC6C1C2C5C43"),
                 id="benzopyrans-as-components"),
    pytest.param(("FC1C2CCCC2CCC2CCC3CCCC1C32", "FC1CC2CCC3CC4CCCCC4CCC(N1)C23",
                  "FC1CC2CCC3C4CCCCCCC4CC1C23", "ClC1CC2CC3SCCCC3CC2C2CCCCCCC12",
                  "FC1CCCC2C1CC1CCCCCC3CCC2C31"), id="one-octagon-on-the-hexagonal-grid"),
    pytest.param(("FC1CCC2CC3CC4CC5CC6CCCC6C5C4C3C12", "FC1C2C3CCCC3CC2C2CC3C4CCCC4CC3C12"),
                 id="straight-rows-of-pentagons"),
    pytest.param(("FC1CCCC2CC3CCCCC3C3C(CCC4NC43)C12",),
                 id="a-leaning-three-membered-ring"),
    pytest.param(("C1CC[N+]2(C1)CC1CCC(C2)CC1", "C1COC[N+]12CC1CCC(C2)OC1", "C1CC[Si]12OC1CCC(C2)CC1",
                  "CC1CC[N+]2(C1)C1CCC2CC1"), id="a-shared-heteroatom-in-both-spiro-components"),
    pytest.param(("[CH+]1C=CC2=CC=CC2=C1", "[CH+]1C=CC2=CC=CC3=CC=CC1=C23"), id="fused-carbocyclic-cations"),
    pytest.param(("NC1CCCCC1C(=N)[NH3+]", "CCCC(=N)[NH2+]C", "c1cccnc1C([NH+](C)CC)=N",
                  "C[n+]1ccc(cc1)C([NH2+]C)=N", "C1=C(C=C[N+]2=CC=CC=C12)[NH+](C)C"),
                 id="amidinium-and-aminium-suffixes"),
    pytest.param(("[BH3-][NH2+][BH2-][PH2+]C", "C[S+](C)CC[S+](CC)CC", "[SiH3]CC[SiH-]C[SiH2-]",
                  "C[P+](C)(C)C[P+](C)(C)C[P+](CC)(CC)CC"), id="unlike-mononuclear-ions"),
    pytest.param(("O=C1OC(=O)C23CCCC12CC3", "CC1CCC23CC12C(=O)OC3=O", "O=C1CCOC2C1CCCO2"),
                 id="hydro-prefixes-beside-left-over-indicated-hydrogen"),
    pytest.param(("FC1CC2CCCCC2C2C(CCCC3CC4CCC4CCC32)C1",), id="levels-beside-a-four-membered-ring"),
])
def test_the_name_keeps_the_graph(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
def test_a_leaning_three_membered_ring_beside_equal_benzo_rings(naming, assert_graphs):
    """P-25.3.4.2.4: cyclopropa[3,4]benzo[1,2-c], not [5,6]; both spell one ring system with one numbering.

    OPSIN 2.10 reads both spellings alike, OPSIN 2.9 numbers only the second as P-25.3.1.3 does.
    """
    structure = "FC1CCC2CC3CCCCC3C3CCC4CC4C3C2C1"
    name, = naming.names((structure,))
    assert "cyclopropa[3,4]benzo[1,2-c]" in name, name
    assert_graphs((structure,), (name.replace("cyclopropa[3,4]", "cyclopropa[5,6]"),), raw_only=True)
