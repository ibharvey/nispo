"""Hydrogenation, hydrogen locants and parents of ring units, checked by a graph round trip.

Every example here was drawn for this file.
"""
import pytest


STRUCTURES = {
    'triple-bond heteromonocycle': (
        'C1#CC=COC=C1', 'C1#CCCNCC1', 'C1#COCCCC1', 'C1#CSCCNC1', 'N1CC#CCC1', 'O1CC#CCOC1'),
    'partly saturated fused diones': (
        'C1CC(=O)c2ccccc2C1=O', 'O=C1CC2CCCC2C(=O)c2ccccc12', 'O=C1C=Cc2cccc3c2N1CC(=O)C3',
        'O=C1CC2C(=O)Nc3cccc1c32', 'O=C1CC2=CC=CCC2C(=O)N1'),
    'large rings joined directly': (
        'C1CCCCCOCCCCC1C1CCCCCCSCCCC1', 'C1CCCCCCCCCCC1C1CCCCCOCCCCC1'),
    'chains on a two-ring assembly': (
        'OC(=O)CCCOc1ccc(cc1)-c1ccc(cc1)OCCCC(=O)O', 'OCCSc1ccc(cc1)-c1ccc(cc1)SCCO',
        'OC(=O)CCOc1ccc(nc1)-c1ccc(cn1)OCCC(=O)O'),
    'hydrogenated units on a multiplying link': (
        'C1CCc2ccccc2C1SSC1CCCc2ccccc12', 'c1ccc2c(c1)CCC2SSC1CCc2ccccc12',
        'C1=Cc2ccccc2C1SSC1C=Cc2ccccc12', 'c1ccc2c(c1)CNC2SSC1NCc2ccccc12',
        'C1OCc2cc(SSc3ccc4c(c3)COC4)ccc12', 'c1c[nH]cc1SSc1c[nH]cc1', 'C1=COCC1SSC1C=COC1',
        'C1=COC=CC1SSC1C=COC=C1', 'C1C=CCN1SSN1CC=CC1'),
    'cycloalkenes on a multiplying link': (
        'C1C=CCC1SSC1CC=CC1', 'C1CC=CCC1S(=O)(=O)C1CC=CCC1', 'C1C=CC(C1)COCC1C=CCC1',
        'C1CC(C)=CCC1OC1CC=C(C)CC1', 'C1CCC=CCCC1SSC1CCCC=CCC1'),
    'fused systems without a settled orientation': (
        'c1ccc2cocc2c2ncccc2cnc1', 'C1=CC=COC=Cc2ccccc2-c2cocc2C=CC=C1',
        'C1=CSC=Cc2ccccc2-c2cocc2C=CN=C1'),
    'mirrored fused chains and unlike fused rings': (
        's1ccc2c1oc1cc3c(cc12)oc1sccc13', 's1ccc2c1sc1cc3c(cc12)sc1sccc13',
        'c1cnc2cc3sc(cc3cc2c1)-c1cc2cc3ccncc3cc2s1'),
    'saturated rings in a chain': (
        'C1CCCCC1CC1CCC(CC1)CC1CCC(CC1)CC1CCCCC1', 'C1CCCCC1OC1CCC(CC1)SC1CCC(CC1)OC1CCCCC1'),
}


@pytest.mark.parametrize('structures', STRUCTURES.values(), ids=STRUCTURES)
def test_ring_unit_names_return_the_same_graph(structures, naming, assert_graphs):
    assert_graphs(structures, naming.names(structures), raw_only=True)


def test_annulene_between_two_benzene_rings_keeps_its_graph(naming, assert_graphs):
    """OPSIN draws the mancude name with the other set of double bonds; both are one compound."""
    name, = naming.names(('C1=CC=Cc2ccccc2-c2ccccc2C=CC=C1',))
    drawn = 'C1=CC=CC=c2ccccc2=c2ccccc2=CC=C1' if name.endswith('annulene') else 'C1=CC=Cc2ccccc2-c2ccccc2C=CC=C1'
    assert_graphs((drawn,), (name,), raw_only=True)
