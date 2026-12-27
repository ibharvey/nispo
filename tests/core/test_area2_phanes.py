"""Cyclic phanes with rings of every kind, phanes with ring cations, and equal parents beside other groups.

Rules: P-52.2.5.1 (1) (two rings or ring systems that are not fused to the large ring, one of them mancude),
P-52.2.5.2, P-73.3.1 with P-26.1.6, P-45.1.1, P-51.3.1 and P-51.3.2.1. The structures were drawn for these tests.
Multiplicative names on chains and rings are read back. The name oracle does not read phanes, so that these are
looked at for the kind of parent, the suffix and the number of multiplied units only.
"""

import re

import pytest

CYCLOPHANES = {
    "with-a-ring-fused-to-the-large-one": (
        "C1CCc2cccc(c2)OCc2ccccc2COc2cccc(c2)CCO1",
        "C1CC2OC2CCc2cccc(c2)CNCc2ccc(o2)CO1",
        "O=C1NCc2cccc(c2)COCc2cccnc2C(=O)NCc2ccc1cc2",
    ),
    "drawn-as-one-aromatic-circuit": (
        "c1cc2cc(c1)-c1cccc(c1)-c1cccc(c1)-c1cccc(c1)-c1cccc(c1)-c1cccc-2c1",
        "C1=Cc2ccc(o2)C=Cc2ccc(o2)C=Cc2ccc1o2",
    ),
    "with-several-large-rings": (
        "C1OCc2cc3cc(c2)COCc2cc(cc(c2)COC3)CO1",
        "C1CCc2cc3cc(c2)CCCCc2cc(CCC1)cc(c2)CCCC3",
    ),
    "with-a-bridged-unit": (
        "C1OCCOCC23CCC(CC2)(CC3)COCCOCc2cccc1c2",
        "C1OCCOCC23CCC(CC2)(O3)COCCOCc2cccc1c2",
    ),
}
# Fewer than two rings that are not fused to the large ring, or no mancude one among them.
OTHER_LARGE_RINGS = (
    "C1CCCCCOc2ccccc2OCCCCCc2cccc1c2",
    "C1COCc2cccc3cccc(c23)COCCOCc2cccc(c2)CO1",
    "C1CC2CCCC(C2)OCCC2CCC(CC2)CO1",
)
RING_CATIONS = (
    "c1ccc(COc2cccc(COc3ccc(COc4ccccc4)[o+]c3)c2)cc1",
    "C1CCC(OC2CCCC(OC3CCCC(Oc4cc5ccccc5[o+]c4-c4ccccc4)O3)O2)OC1",
    "C[n+]1cccc(COc2cccc(OCc3cccc(OCc4ccccc4)c3)c2)c1",
)
BESIDE_OTHERS = (
    # The linker carries one more group of the class of the units.
    ("O=C(NCCCC(C(=O)NCC1CC1)NC(=O)c1ccncc1)c1ccncc1", "carboxamide"),
    ("O=C(NCC(CCNC(C)=O)NC(=O)C1CCC1)C1CCC1", "carboxamide"),
    ("O=C(Nc1cc(CCC(N)=O)cc(NC(=O)c2cccs2)c1)c1cccs1", "carboxamide"),
    ("O=S(=O)(NCCC(CNS(C)(=O)=O)NS(=O)(=O)c1ccccc1)c1ccccc1", "benzenesulfonamide"),
    ("NC(=O)c1cccc(CC(CCC(N)=O)c2cccc(C(N)=O)c2)c1", "benzamide"),
    ("Oc1cccc(CCC(CO)c2cccc(O)c2)c1", "phenol"),
    ("Nc1cccc(CC(CCCN)c2cccc(N)c2)c1", "aniline"),
    ("OC(=O)c1cccc(CC(CC(=O)O)c2cccc(C(=O)O)c2)c1", "benzoic acid"),
    ("OC(=O)c1cccc(OC[C@H](CCC(=O)O)Oc2cccc(C(=O)O)c2)c1", "benzoic acid"),
    ("O=C(NCCC[C@@H](CNC(C)=O)NC(=O)c1ccccc1)c1ccccc1", "benzamide"),
)
UNLIKE_UNITS = (
    "O=C(NCCCC(C(=O)NCC1CC1)NC(=O)c1cccnc1)c1ccncc1",
    "OC(=O)c1cccc(CC(CC(=O)O)c2ccc(C(=O)O)cc2)c1",
)
AMIDE_PHANES = (
    ("CC(=O)NC1COCC(OC2CCOC(OC3CCC(OC4CCCOC4NC(C)=O)CC3)C2)C1", 2),
    ("CC(=O)NC1COCC(OC2CC(NC(C)=O)OC(OC3CCC(OC4CCCOC4NC(C)=O)CC3)C2)C1", 3),
    ("CC(=O)N[C@H]1COC[C@@H](O[C@@H]2CCO[C@@H](OC3CCC(O[C@H]4CCCO[C@@H]4NC(C)=O)CC3)C2)C1", 2),
)

pytestmark = pytest.mark.full_only


@pytest.mark.parametrize("family", CYCLOPHANES)
def test_large_rings_with_two_free_rings_are_phanes(naming, family):
    names = {smiles: naming.name(smiles) for smiles in CYCLOPHANES[family]}
    assert all(re.search(r"cyclo\S*[a-z]pha(?:ne|n-)", name) for name in names.values()), names


def test_large_rings_without_two_free_rings_are_no_phanes(naming):
    names = {smiles: naming.name(smiles) for smiles in OTHER_LARGE_RINGS}
    assert all(name and "phan" not in name for name in names.values()), names


@pytest.mark.parametrize("smiles", RING_CATIONS)
def test_a_ring_cation_is_a_suffix_of_the_phane(naming, smiles):
    name = naming.name(smiles)
    assert re.search(r"phan-\d+\^\d+-(?:yl)?ium$", name), name


@pytest.mark.parametrize("smiles, parent", BESIDE_OTHERS)
def test_equal_parents_are_multiplied_beside_other_groups(naming, assert_roundtrips, smiles, parent):
    name = naming.name(smiles)
    assert re.match(r"[N\d][^-]*′-[\[({]", name) and name.rstrip(")").endswith(parent), name
    assert_roundtrips([smiles], name_batch=naming.names)


def test_unlike_parents_are_not_multiplied(naming, assert_roundtrips):
    names = {smiles: naming.name(smiles) for smiles in UNLIKE_UNITS}
    assert all(name and "′" not in name for name in names.values()), names
    assert_roundtrips(UNLIKE_UNITS, name_batch=naming.names)


@pytest.mark.parametrize("smiles, count", AMIDE_PHANES)
def test_a_phane_joins_all_equal_amides_on_its_rings(naming, smiles, count):
    name = naming.name(smiles)
    multiplier = {2: "di", 3: "tri"}[count]
    assert name.endswith(f"-{multiplier}yl]{multiplier}acetamide") and "phane-" in name, name
