"""Chains, contractions and descriptors of compound substituent prefixes.

The inputs are chosen independently; every name must give its graph back.
"""

import re

import pytest


@pytest.mark.full_only
def test_prefix_chains_follow_length_and_unsaturation(naming, assert_graphs):
    """P-46.1: a nitro group does not end a chain, and double bonds precede triple bonds."""
    inputs = ("OC(=O)c1ccncc1C(Br)CC[N+](=O)[O-]", "C=CC(C#C)Cc1ccccn1", "CC#CC(CC#C)Cc1ccco1",
              "C=CC(CCl)Cc1ccncc1")
    names = naming.names(inputs)
    assert "nitropropyl" in names[0]
    assert "ethynylbut-3-en" in names[1]
    assert "pent-3-yn" in names[2]
    assert "but-3-en" in names[3]
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_acid_groups_in_prefixes_are_carboxy(naming, assert_graphs):
    """P-65.1.2.2.3, also in branched, unsaturated and configured prefixes."""
    inputs = ("O(c1ccc(cc1)C(C(=O)O)CC)c1ccc(cc1)C(C(=O)O)CCC", "OC(=O)C(CC)C=COC=CC(CCC)C(=O)O",
              "S(c1ccc(cc1)[C@H](C(=O)O)CC)c1ccc(cc1)C(C(=O)O)CCC", "OC(=O)CCCCNCC(=O)O")
    names = naming.names(inputs)
    assert all("carboxy" in name and "hydroxy" not in name for name in names)
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_short_ether_acids_are_not_replacement_chains(naming, assert_graphs):
    """P-51.4.1.1 needs four heterounits."""
    inputs = ("OC(=O)COCCCC(=O)O", "OC(=O)CCOCCOCCCC(=O)O", "OC(=O)CC(O)COCC(=O)O")
    names = naming.names(inputs)
    assert not any("oxa" in name for name in names)
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_substituted_alkoxy_prefixes_are_contracted_and_enclosed(naming, assert_graphs):
    """P-63.2.2.2 and P-16.5.1."""
    inputs = ("OC(=O)CCOCCC(=O)C", "OCC(CC)COCC(=O)O", "C1CC1COc1ccncc1", "N#CCOc1ccncc1C(=O)O",
              "CC1CC1Oc1ccncc1")
    names = naming.names(inputs)
    assert "oxobutoxy" in names[0]
    assert "(cyclopropylmethoxy)" in names[2] and "(cyanomethoxy)" in names[3]
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_lone_heteroatom_centres_keep_the_name_of_the_constitution(naming, assert_graphs):
    """P-93.3: silicon, phosphorus, sulfur and nitrogen centres without a locant."""
    inputs = ("CC[Si@](C)(O)CCC", "CC[P@](=O)(C)c1ccccc1", "CCC[S@](=O)c1ccccc1", "CC[S@](=O)c1ccc(CO)cc1",
              "CC[N@+](C)(CC=C)c1ccccc1.[Cl-]", "CC[P@](=O)(OC)c1ccccc1")
    flat = tuple(text.replace("@", "") for text in inputs)
    names, plain = naming.names(inputs), naming.names(flat)
    assert not any(re.search("(?:phospha|sila|azonia)(?:prop|but|pent|hex)", name) for name in names)
    for name, constitution in zip(names, plain):
        letters = str.maketrans("", "", "[](){}")
        assert name.replace("(R)-", "").replace("(S)-", "").translate(letters) == constitution.translate(letters)
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_silyl_ligands_are_separate_units(naming, assert_graphs):
    """P-16.5.1.3."""
    inputs = ("CC[Si](C)(C(C)C)CCO", "NCCP(C)CC", "CC(C)(C)[Si](C)(C)OCc1ccco1", "OC(=O)CC[Si](C)(C)OC")
    names = naming.names(inputs)
    assert "ethyl(methyl)" in names[0] and "ethyl(methyl)" in names[1]
    assert_graphs(inputs, names)


@pytest.mark.full_only
def test_long_ring_chains_are_phane_prefixes(naming):
    """P-52.2.5.3: a substituent of four rings and seven nodes is a phane; a silane stays the parent."""
    names = naming.names((
        "NC(=O)c1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1", "CC(=O)Nc1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1",
        "CC[Si](CC)(CC)c1ccc(cc1)Cc1ccc(cc1)Cc1ccc(cc1)Cc1ccccc1"))
    assert all("heptaphan" in name for name in names)
    assert names[1].startswith("N-") and names[2].endswith("silane")
