"""Acyclic molecules whose chains cross heteroatoms keep every attachment.

The controls are drawn from valence: short and long hetero chains, branched
arms, mixed chalcogens, hydride parents and functionally replaced groups.
"""
import pytest


pytestmark = pytest.mark.current_only


def test_short_hetero_chains_preserve_every_arm(naming, assert_graphs):
    inputs = ['CCCOC(C)CC(C)C', 'CCOC(CC)(OCC)CC', 'CC(C)SCC(C)OCC', 'CC[Se]CC(C)SC',
              'ClCC(OCC)CSC(C)C', 'CCOCC(COCC)COCC', 'CCC(OC)=C(C)SC', 'COCC#CCSCC',
              'FC(F)(F)COCCOC(C)C', 'CC(C)(C)SSCC(C)C', 'CCSCOC(C)CC']
    assert_graphs(inputs, naming.names(inputs), raw_only=True)


def test_long_hetero_chains_and_their_attachment_points_roundtrip(naming, assert_graphs):
    inputs = ['CCOCCOCCOCCOCCC', 'CCOCCSCCOCCSCC', 'COCCOCCOCCOCCC1CCCC1',
              'CCOCCOCCOCCOCCNC(C)=O', 'CCOCCOC(CCl)COCCOCC']
    assert_graphs(inputs, naming.names(inputs), raw_only=True)


def test_hydride_centres_and_chains_preserve_their_ligands(naming, assert_graphs):
    inputs = ['CC[Si](C)(C)O[SiH](C)CC', 'CC[SiH2][SiH2]CCl', 'CC[Ge](C)(C)OC(C)C',
              'CC[SiH2]S[SiH2]CC', 'C[Si](C)(OCC)OC(C)C', 'CCC[Sn](C)(C)Cl']
    assert_graphs(inputs, naming.names(inputs), raw_only=True)


@pytest.mark.full_only
def test_nitrogen_with_a_second_heteroatom_keeps_both_ligands(naming, assert_graphs):
    inputs = ['CC[Si](C)(C)NCC', 'CC[Si](C)(C)N(C)[SiH2]C', 'CCCNSCC', 'CC(C)N(C)SC',
              'CC[Ge](C)(C)NC', 'CCN(C)[Si](C)(C)CCl']
    results = naming.results(inputs)
    assert all(r.generation_status == 'available' for r in results)
    assert_graphs(inputs, [r.name for r in results], raw_only=True)


@pytest.mark.full_only
def test_replaced_acid_and_amide_groups_keep_their_chalcogen(naming, assert_graphs):
    inputs = ['CCC(C)CC(N)=S', 'CC(C)CC(=[Se])NC', 'NC(=[Te])C1CCCCC1', 'NNC(=S)CC(C)C',
              'Clc1ccc(cc1)C(=S)NC', 'OC(=O)c1ccc(cc1)C(=S)NCC', 'OC(=O)CC1CCC(CC1)C(N)=S',
              'NC(=O)c1cccc(c1)C(N)=S', 'CCOC(=O)c1cccc(c1)C(N)=S', 'N=C([SeH])CC(C)C',
              'NN[Se](=O)c1ccccc1', 'OC(=O)c1cccc(c1)C(=S)CC', 'NN=C(NN)C(C)C']
    results = naming.results(inputs)
    assert all(r.generation_status == 'available' for r in results)
    assert_graphs(inputs, [r.name for r in results], raw_only=True)


@pytest.mark.full_only
def test_nitrogen_chains_and_arsenic_acids_roundtrip(naming, assert_graphs):
    inputs = ['CCN=NNCC', 'Clc1ccc(cc1)N=NNC', 'CCN=NC(C)=NNC', 'OC(=O)CCN=NNC',
              'CC[As](=O)(O)O', 'OC(=O)CC[As](=O)(O)O', 'CC[Te][Te]CCC']
    results = naming.results(inputs)
    assert all(r.generation_status == 'available' for r in results)
    assert_graphs(inputs, [r.name for r in results], raw_only=True)


def test_configured_arms_and_amide_ligands_keep_their_descriptors(naming, assert_graphs):
    inputs = ['CC[C@H](C)OCCSC', 'C[C@@H](Cl)CSCOCC', 'C/C(OCC)=C(\\CSC)CC',
              'CC[C@@H](C)NC(=O)C1CCN(C)CC1', 'C[C@H](c1ccccc1)NC(=O)c1ccc(OC)cc1',
              'CO[C@H](Cl)c1ccccc1']
    assert_graphs(inputs, naming.names(inputs), raw_only=True)


def test_hetero_chain_names_do_not_depend_on_atom_order(naming):
    pairs = [('CCOC(C)CSCC', 'CCSCC(C)OCC'), ('C[SiH2]O[SiH2]CC', 'CC[SiH2]O[SiH2]C'),
             ('CC(C)OCCOC', 'COCCOC(C)C'), ('CCCNSCC', 'CCSNCCC')]
    names = naming.names([s for pair in pairs for s in pair])
    assert all(names)
    assert names[::2] == names[1::2]
