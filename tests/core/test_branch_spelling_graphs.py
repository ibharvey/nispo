"""Round trips of substituent prefixes whose own parts need a parent, a locant or a configuration.

The structures were drawn for these tests. Each places one kind of branch
beside several principal groups, so that both the branch and the choice of the
parent around it must keep the graph.
"""

import pytest

BRANCHES = {
    "amido": ("CC(=O)N{}", "CC(C)CC(=O)N{}", "O=C(c1cnccn1)N{}", "O=C(CN1CCOCC1)N{}", "O=C(C(F)(F)F)N{}"),
    "cyclic-acyl": ("O=C(N1CCCC1){}", "O=C(N1CCOCC1){}", "O=C(c1ccc2nc(C)n(C)c2c1){}", "O=S(=O)(N1CCCCC1){}",
                    "O=S(=O)(N1CCN(C)CC1){}", "O=S(=O)(c1ccc(N)cc1){}"),
    "ring-with-oxo": ("O=C1CC(C{})O1", "O=C1CCC(C{})O1", "O=C1CC(C{})N1", "O=C1CCN(C{})C1", "S=C1CCCN1C{}"),
    "alkoxycarbonyl": ("CCCCCCOC(=O){}", "CCCCCOC(=O)N{}", "CCC(C)COC(=O)N{}", "C1CCOC1COC(=O)N{}"),
    "carbamoyl": ("C1CCCCC1NC(=O)NS(=O)(=O){}", "CC(C)(C)NC(=O){}", "O=CN{}"),
}
HOSTS = ("c1ccc(C(=O)O)cc1", "c1ccc(C(=O)NC)cc1", "c1ccc(C(=O)OC)cc1", "c1ccc(C(C)=O)cc1", "c1ccc(B(O)O)cc1",
         "c1ccc2c(=O)[nH]cnc2c1")
CONFIGURED = (
    # C=N beside a senior group, on the chain and in a branch.
    "CC(=O)CC/C(C)=N/O", "CC(=O)CC/C(C)=N\\O", "CC(=O)CC/C(C)=N/OC", "CCC(=O)CCC/C(CC)=N/O", "OC(=O)CC/C(C)=N/C",
    "CCOC(=O)CCc1ccc(/C(N)=N/C(=O)OCC)cc1", "CCOC(=O)CCc1ccc(/C(N)=N\\C(=O)OCC)cc1", "OC(=O)CCc1ccc(/C(C)=N/C)cc1",
    # Configured side branches, and fused rings whose descriptors have letter locants.
    "OC(=O)c1ccc(C[C@H](C[C@@H](C)c2ccccc2)NC(C)=O)cc1", "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1ccccn1)B(O)O",
    "CC(C)(C)NC(=O)[C@@H]1C[C@@H]2CCCC[C@@H]2CN1C[C@@H](O)CNC(=O)CC(N)=O",
    # A stereogenic phosphorus atom and a configured alkoxy arm on it.
    "CCOC(=O)[C@H](C)N[P@](=O)(OCC)Oc1ccccc1", "CCOC(=O)[C@H](C)N[P@@](=O)(OCC)Oc1ccccc1",
    "CCOC(=O)[C@H](C)N[P@](=O)(OC[C@H]1CCCO1)Oc1ccccc1", "CCOC(=O)[C@H](C)N[P@@](=O)(OC[C@H]1CCCO1)Oc1ccccc1",
)
BESIDE_THIOLACTAM = ("CNC(=O)c1ccc(N2C(=S)NC(=O)C2)cc1", "CNC(=O)c1ccc(N2C(=S)NCC2)cc1", "OC(=O)c1ccc(N2C(=S)CCC2)cc1",
                     "CC(=O)CCN1C(=S)CCC1", "NC(=O)CC1CCC(=S)N1", "OCCN1C(=S)CCC1", "N#CCCN1CCCC1=S")


@pytest.mark.parametrize("branches", BRANCHES.values(), ids=BRANCHES)
def test_branch_beside_each_principal_group_round_trips(naming, assert_graphs, branches):
    structures = tuple(branch.format("%91") + "." + _open(host)
                       for branch in branches for host in HOSTS)
    assert_graphs(structures, naming.names(structures), raw_only=True)


def _open(host):
    """The host with ring-closure bond 91 on its first atom."""
    return host[0] + "%91" + host[1:]


def test_configured_branches_round_trip(naming, assert_graphs):
    assert_graphs(CONFIGURED, naming.names(CONFIGURED), raw_only=True)


def test_groups_beside_a_ring_thiocarbonyl_round_trip(naming, assert_graphs):
    assert_graphs(BESIDE_THIOLACTAM, naming.names(BESIDE_THIOLACTAM), raw_only=True)
