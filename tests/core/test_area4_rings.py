"""Ring parents beside diazo groups and ions, atoms of four ring bonds, phanes with double bonds at a ring."""
import re

import pytest

DIAZO = [
    '[N-]=[N+]=C1c2ccccc2-c2ccccc21',
    '[N-]=[N+]=C1C(=O)c2ccccc2C1=O',
    '[N-]=[N+]=C1C(=O)CCc2ccccc21',
    '[N-]=[N+]=C1c2ccccc2C2=C1C(=O)c1ccccc1C2=O',
    '[N-]=[N+]=C1c2cc(C)ccc2C(=O)N1C',
    '[N-]=[N+]=C1C(=O)C=Cc2c1cccc2S(=O)(=O)O',
]

ASSEMBLY_IONS = [
    'NC(=O)C1([NH+]2CCCCC2)CC[NH+](CCO)CC1',
    'C[N+]1(C)CCC(C2CC[N+](C)(C)CC2)CC1',
    'C1CC[NH+](C2CC[NH2+]CC2)CC1',
]

FOUR_RING_BONDS = [
    'C1CCC2CCC3CCC4CCCCC4C23C1',
    'C1CC2CCN3CCC4CCCCC4C23C1',
    'C1CCC2CCN3CCC4CCCC4C23C1',
]

YLIDENE_PHANES = [
    'O=C1NC(=O)SC1=Cc1ccc(OCc2ccc(-c3ccccc3)cc2)cc1',
    'C1CC(CCC1)=CC1CCC(CC1)C=C1CCC(CC1)Cc1ccccc1',
    'O=C1NN(c2ccccc2)C(=O)C1=Cc1ccc(-c2ccc(OCc3ccccc3)cc2)o1',
    'CC1CCCCCCOc2ccc(cc2)CC2NC(=O)C(=C1O)C2=O',
]

PHANE_ACIDS = [
    'O=C(O)COc1ccc2c(c1)C=CN2CCCOc1ccc(-c2ccc(-c3ccccc3)cc2)cc1',
    'O=C(O)COc1ccc2c(c1)CCN2CCCOc1ccc(Oc2ccc(-c3ccccc3)cc2)cc1',
    'O=C(O)COC1CCC(CC1)CCCOc1ccc(-c2ccc(-c3ccccc3)cc2)cc1',
    'O=C(O)COc1cnc(COc2ccc(OCc3ccccc3)cc2)c(-c2ccccc2)c1',
]

IMIDIC_ACIDS = [
    'OC(=NC1(c2ccccc2)CC1)c1c(CN2CCC(N3CCCCC3)CC2)cnc2ccccc12',
    'OC(=NC)c1c(O)c2ccccc2[nH]c1=O',
    'CC(O)=Nc1ccc2c(c1)CCC(=O)N2',
]


@pytest.mark.full_only
@pytest.mark.parametrize('structures', (DIAZO, ASSEMBLY_IONS, FOUR_RING_BONDS, IMIDIC_ACIDS), ids=lambda rows: rows[0])
def test_names_read_back(structures, naming, assert_graphs):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
def test_phanes_with_a_double_bond_at_a_ring_read_back(naming, assert_graphs):
    assert_graphs(YLIDENE_PHANES, naming.names(YLIDENE_PHANES))


@pytest.mark.full_only
def test_diazo_groups_leave_the_ring_its_fused_name(naming):
    names = naming.names(DIAZO)
    assert all('diazo' in name and 'cyclo[' not in name for name in names)
    assert all(re.search(r'(?:fluorene|one|sulfonic acid)$', name) for name in names)


@pytest.mark.full_only
def test_cations_of_an_assembly_are_named_on_the_assembly(naming):
    for name in naming.names(ASSEMBLY_IONS):
        assert 'bipiperidin' in name and name.endswith('-diium')


@pytest.mark.full_only
def test_a_heterocycle_is_senior_to_benzene(naming):
    for name in naming.names(['[N-]=[N+]=Nc1ccc(CN2CCC(CCOC(c3ccccc3)c3ccccc3)CC2)cc1',
                              '[N-]=[N+]=Nc1ccc(CN2CCCCC2)cc1']):
        assert name.endswith('piperidine')


@pytest.mark.full_only
def test_angular_fusion_at_a_fusion_atom_gives_a_fused_name(naming):
    for name in naming.names([*FOUR_RING_BONDS, 'C1CCC2CCN3CCc4ccccc4C23C1']):
        assert 'cyclo[' not in name


@pytest.mark.full_only
def test_indicated_hydrogen_avoids_fusion_atoms(naming):
    name, = naming.names(['CC12C(=O)c3ccccc3C(=O)C1=Cc1ccccc12'])
    assert not re.search(r'(?:^|-)\d+[a-z]H-', name)


@pytest.mark.full_only
def test_a_double_bond_at_a_ring_is_part_of_a_phane(naming):
    for name in naming.names(YLIDENE_PHANES):
        assert re.search(r'phan(?:e-.*di|-.*)en', name) and 'ylidene' not in name
    porphyrin = 'C1=Cc2cc3ccc([nH]3)cc3nc(cc4ccc(cc1n2)[nH]4)C=C3'
    assert 'phan' not in naming.name(porphyrin)     # a mancude ring has no double bond to the chain
    configured = [f'O=C1NC(=O)S/C1=C{bond}c1ccc(OCc2ccc(-c3ccccc3)cc2)cc1' for bond in '/\\']
    assert [name[:9] for name in naming.names(configured)] == ['[6(7^5)E]', '[6(7^5)Z]']


@pytest.mark.full_only
def test_a_phane_is_a_prefix_whatever_ring_bears_the_acid(naming):
    for name in naming.names(PHANE_ACIDS):
        assert re.search(r'phan-\d+\^?.*-yl\]oxy\}acetic acid$', name)


@pytest.mark.full_only
def test_imidic_acids_precede_hydroxy_and_oxo_compounds(naming):
    assert all(name.endswith('imidic acid') for name in naming.names(IMIDIC_ACIDS))


@pytest.mark.full_only
def test_composite_bridge_with_a_double_bond_from_nitrogen(naming):
    # OPSIN has no rule for 'azeno' in a composite bridge.
    ansa = 'C1(=O)CCCCCCCCCCCOC2CC3=CC=C4C=CC(=N1)C1=NCNC1=C4C3O2'
    chain = 'C1=CC2=CC=C3C=CC(=NCCCCCCCC2)C2=NCNC1=C32'
    first, second = naming.names([ansa, chain])
    assert '(epoxydodecanoazeno)' in first and '(azenooctano)' in second
