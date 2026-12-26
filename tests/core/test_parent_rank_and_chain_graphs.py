"""Parent ranking beside C(=S)N groups, and branch chains attached away from their ends.

The structures were drawn for these tests: each crosses one group with others
above and below it in P-41, or one attachment point with several chain arms.
"""

from itertools import combinations

import pytest

CHALCOGEN_AMIDES = {
    "thioamide": "CC(=S)N{}", "thioformamide": "S=CN{}", "ring-thioamide": "S=C(c1ccccc1)N{}",
    "reversed-thioamide": "CNC(=S)C{}", "thiourea": "NC(=S)N{}", "selenoamide": "CC(=[Se])N{}",
    "tertiary-thioamide": "CN(C(C)=S){}", "ring-nitrogen": "S=C(C)N1CCC(CC1){}",
}
OTHER_CLASSES = ("CCC(=O)O", "CCC(=O)OC", "CCNC(=O)OC", "CCOC(C)=O", "CCC(=O)Cl", "CCS(=O)(=O)O",
                 "CCC(N)=O", "CCNC(C)=O", "CCS(N)(=O)=O", "CCC#N", "CCC=O", "CCC(C)=O", "CCO", "CCN",
                 "CCNC(=O)NC")
ARMS = ("CC", "C=C", "CCO", "Cc2ccccc2", "CC2CC2", "C(=O)Nc2ccccc2", "C(=O)N2CCCC2", "CSc2ccccc2")
HOSTS = {
    "carbamate": "NC(=O)OC", "ether": "Oc1ccc(C(=O)O)cc1", "arene": "c1ccc(C(=O)O)cc1",
    "cycloalkane": "C1CCCCC1C(=O)O", "sulfide": "Sc1ccc(C(=O)O)cc1",
}


@pytest.mark.parametrize("group", CHALCOGEN_AMIDES.values(), ids=CHALCOGEN_AMIDES)
def test_chalcogen_amide_beside_each_class_round_trips(naming, assert_graphs, group):
    structures = tuple(group.format(other) for other in OTHER_CLASSES)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("host", HOSTS.values(), ids=HOSTS)
def test_chain_with_ring_bearing_arms_round_trips(naming, assert_graphs, host):
    structures = tuple(f"C({a})({b}){host}" for a, b in combinations(ARMS, 2))
    assert_graphs(structures, naming.names(structures), raw_only=True)


def test_configured_chain_with_ring_bearing_arms_round_trips(naming, assert_graphs):
    structures = ("CC(=S)NCCCC[C@@H](C(=O)Nc1ccccc1)NC(=O)OCc1ccccc1",
                  "C/C=C/[C@H](Cc1ccccc1)NC(=O)OC", "C/C=C\\[C@H](Cc1ccccc1)NC(=O)OC",
                  "CC[C@@](C)(C(=O)Nc1ccccc1)NC(=O)OC", "CC[C@H](C[C@@H](C)c1ccccc1)NC(=O)OC")
    assert_graphs(structures, naming.names(structures), raw_only=True)
