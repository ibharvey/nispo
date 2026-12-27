"""Ring names whose hydrogen, components or cationic suffix need more than one step to decide."""
import re

import pytest

INTERIOR = [
    'O=C1CC2CCCN3CCCC1C23',
    'O=C1CCC2CCCC3CCCC1C23',
    'OC(=O)C12CCCC3CCCC(CCC1)C23',
    'O=C1CC2CC3CCCC4CCC1C2C34',
]

POLYKETONES = [
    'O=C1OC=CC2=C1C(=O)C1CC(=O)CC(=O)C1O2',
    'O=C1OC(C)=CC2=C1C(=O)C1CC3CC(=O)CC(=O)C3CC1O2',
    'O=C1CC(=O)c2ccc3c(c2O1)CCCO3',
    'O=C1NC(=O)C2C(=O)C3C(=O)CCCC3OC2N1',
    'O=C1c2ccccc2C(=O)C2C1C(=O)C1CCCC(=O)C1C2=O',
    'O=C1CN2CC=Cc3ccc(=O)c(c32)=C1',
]

IMINIUM = [
    'CC[NH+]=C1CCCc2ccccc21',
    'CC/[NH+]=C1/CCCc2ccccc21',
    'C[NH+]=C1C=CC(=[NH+]C)c2ccccc21',
    'C[N+](C)=C1CCCc2sccc21',
    'C[NH+]=C1CCc2ccc3c(c21)CCC3',
    'CN1C=CC(=[N+](C)C)C=C1',
    'C[N+](C)=C1NC=CS1',
    'C[N+](C)=c1ccc2nc3ccccc3sc-2c1',
    'CC[N+](CC)=c1ccc2nc3ccccc3oc-2c1',
    'CNc1ccc2cc3ccc(=[NH+]C)cc-3oc2c1',
    'C[N+](C)=c1ccc2c(-c3ccccc3C(=O)O)c3ccccc3oc-2c1',
    'C[N+](C)=c1ccc2c(-c3ccccc3C(=O)OC)c3ccccc3oc-2c1',
    '[NH2+]=C1C=CC(=C(c2ccc(N)cc2)c2ccccc2)C=C1',
    'C/C=[NH+]/CCO',
]

ZWITTERIONS = [
    '[NH2+]=c1ccc2c(CC(=O)[O-])c3ccccc3oc-2c1',
    '[NH2+]=c1ccc2c(-c3ccccc3C(=O)[O-])c3ccc(N)cc3oc-2c1',
    '[NH2+]=c1ccn(CC(=O)[O-])cc1',
    '[NH2+]=c1ccn(CCC(=O)[O-])c(N)n1',
]

PERI = [
    'CN1C(=O)c2ccc3c4ccc5C(=O)N(C)C(=O)c6ccc(c7ccc(C1=O)c2c37)c4c56',
    'O=C1c2cccc3c2c2c4c5c3ccc(O)c5C(=O)c3cccc(c43)c3cccc1c32',
    'c1cc2ccc3ccc4[nH+]cc5ccc6ccc1c1c2c3c4c5c61',
    'Cc1cc(=O)n2c3c(cc4ccc(=O)n(C)c4c13)OC2',
]

LARGE_PERI = [   # OPSIN cannot read the first.
    'c1cc2ccc3cc4cc5ccc6ccc7ccc8cc9cc%10ccc1c1c2c3c2c4c3c5c6c7c8c3c9c2c%101',
    'c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61',
]


@pytest.mark.full_only
@pytest.mark.parametrize('structures', (INTERIOR, POLYKETONES, IMINIUM, ZWITTERIONS, PERI), ids=lambda rows: rows[0])
def test_names_keep_the_structure(structures, naming, assert_graphs):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
def test_added_hydrogen_is_peripheral(naming):
    """P-58.2.2.2: a superscript locant, that of an interior atom, is not in the brackets beside a suffix locant."""
    structures = INTERIOR + [f'{atom}=C1CC2CCCN3CCc4c5ccccc5n1c4C23' for atom in 'OSN']
    for name in naming.names(structures):
        assert name and not re.search(r'\([^()]*\^\d+H[^()]*\)-', name), name


@pytest.mark.full_only
def test_iminium_is_the_suffix(naming):
    """P-62.3.1.1 and P-73.1.2.1: with the added hydrogen that 'one' would have, and no von Baeyer ring."""
    for name in naming.names(IMINIUM):
        assert name.endswith('iminium') and 'cyclo[' not in name, name


@pytest.mark.full_only
def test_fused_ring_has_a_fusion_name(naming):
    """P-52.2.4.4: no von Baeyer name where fusion nomenclature serves; square brackets for the descriptors."""
    for name in naming.names(ZWITTERIONS + PERI + LARGE_PERI):
        assert name and 'cyclo[' not in name and not re.search(r'\(\d[\d,]*-[a-z]{2,}\)', name), name
