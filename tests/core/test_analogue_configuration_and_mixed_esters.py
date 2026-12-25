"""Round trips for names borrowed from a related acid, and for unlike esters.

The structures were drawn for these tests.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("N[C@@H](CSC)C(=O)S", "C[C@@H](CS)C(=O)S", "N[C@@H](CS)C(=O)SC", "N[C@@H](CO)C(=O)S",
                  "CC(C)[C@H](CS)C(=O)SCC", "N[C@@H](CS)C(=O)[Se]C", "N[C@@H](CSC)C(=S)OC"),
                 id="chalcogen-acids-keep-their-configuration"),
    pytest.param(("COC(=O)c1cc(C(=O)OCC)co1", "COC(=O)c1ccc(C(=O)OCC)nc1", "C[Si](C)(C)OC(=O)c1cc(C(=O)OC)co1",
                  "COC(=O)c1cnc(C(=O)OCC)c(C(=O)OCC)c1", "CCOC(=O)[C@@H]1CO[C@@H](C(=O)OC)C1",
                  "COC(=O)c1cc(C(=O)OC2OCCCO2)co1", "CCOC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1F"),
                 id="unlike-esters-of-ring-acids"),
    pytest.param(("O=C([O-])N=Cc1ccsc1", "OC(=O)N=C1CCCC1", "CN(CC1CC1)C(=O)O", "[O-]C(=O)Nc1ccccc1",
                  "CCN(c1ccccc1)C(=O)[O-]"),
                 id="carbamic-acids-and-anions"),
    pytest.param(("CC[C@H](N)C(=O)S(=O)(=O)NC[C@H](N)C(=O)CCO", "C[C@H](F)C(=O)CCO"),
                 id="suffix-that-reverses-the-chain"),
    pytest.param(("CC(=O)NCC12CCC(C1)C1CCCC12CNC(C)=O",), id="linker-with-a-letter-locant"),
])
def test_borrowed_and_mixed_acid_names_round_trip(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


def test_acyl_silane_never_loses_its_side_chain(naming, assert_graphs):
    structures = ["C[Si](C)(C)C(=O)[C@@H](N)CCCc1ccc2c(c1)CCC2P(=O)(O)NC(=N)N"]
    names = naming.names(structures)
    if names[0]:
        assert_graphs(structures, names, raw_only=True)


def test_no_name_mentions_a_halogen_the_molecule_lacks(naming):
    structures = ("O=C(O)C1CCN(C(=O)OF)CC1", "COOC(=O)N1CCC(C(=O)OC)CC1", "CS(=O)(=O)C(=O)N1CCC(C(=O)OC)CC1")
    for structure, name in zip(structures, naming.names(structures)):
        words = ("chlor", "brom", "iod") + (() if "F" in structure else ("fluor",))
        assert name and not any(word in name for word in words), name
