"""Bridged fused systems, spiro components with hydrogen, and primed fusion locants.

The structures were drawn for these tests. Names are not recorded: the tests
read the graph back where OPSIN knows the bridge, and otherwise check the one
feature that the rule fixes.
"""

import re

import pytest

pytestmark = pytest.mark.full_only

# A partly hydrogenated component beside a second ring: as parent, in a prefix, an ester and an amide.
SPIRO_READ = (
    "C1CCC2(CC1)CC1CCC2c2ccccc21", "OC1C2(CC2)C2CC1c1cc(O)ccc1C2", "C1CCC2(C1)C1Cc3ccccc3C2Cc2ccccc21",
    "O=C(O)CCC1CC2(CCC1)C1CCC2c2ccccc21", "NC1C2(CCCC2)C2CCC1c1ccccc12", "C1CCC2(CC1)CC13CCC2C(=O)N1CCc1ccccc13",
    "C1C2(OCCO2)C2Cc3cc4ccccc4cc3C1CO2", "C1COC2(O1)C1CCC2c2ccncc21", "OCC(O)COC1CCC2(CC1)Cc1ccccc1O2",
    "CC(=O)OC1CC2(CCC1)OCc1ccccc12", "O=C(Oc1ccc2c(c1)CC1(CCCC1)O2)c1ccccc1", "O=C(CN1CCC2(CC1)OCc1ccccc12)Nc1ccccc1",
    "O=C(O)CCNC1CCC2(CC1)OC(=O)c1ccccc12", "COP(=O)(OC)OC1CC2(CCC1)CC1CCC2C1", "OCC1OC2(CS1)CN1CCC2CC1")
# Double bonds of a saturated component stand behind the brackets, which OPSIN does not read.
SPIRO_ENES = (
    "COC(=O)C1=CC(=O)C=C(CC)C12Oc1cc(C)cc(O)c1C2=O", "COC(=O)C1=CC(=O)CCC12Cc1ccccc1C2=O",
    "CC(=O)Oc1ccc2c(c1)CC1(C=CC(=O)C=C1)C2", "CS(=O)(=O)Nc1ccc2c(c1)C1(CCC=C1)OC2=O", "CC(=O)NC1CCC2(C=C1)OCc1ccccc12")
# Bridge locants with letters or several bridges belong to one component.
SPIRO_BRIDGES = (
    "C1CC1C1C2OC3CC2(C12CO2)c1ccccc1C3", "O=C1OC2(CCC1)CC1c3ccccc3C2O1", "C1CCC2(CC1)C1NC2c2ccc(Cl)cc21",
    "CC1=CC2OC3C(O)CC(C)(N2C(O)C1O)C31CO1", "CC12CC3CC(C(=O)O3)C1(O)C1OC1C21CO1", "O=C(O)CC1OC2(CCC1)C1CCC2c2ccccc21",
    "CC(=O)NC1C2C3c4ccccc4C(c4ccccc43)C2C12CCCC2")
# Fusion atoms in the second component or in the second of two equal units.
PRIMED = (
    "C1CC2(CCC3CCCCC3C2)OC2CCCCC12", "CC12CCCCC1C1(CC2)COC2(C)CCCCC12", "C1CCC2C(C1)CCC(C2)C1CCC2CCCCC2C1",
    "O=C1CC2CCCCC2C12Cc1ccccc1C2", "C1COC2(O1)C1CCC2C2C=CCC21", "OC1CCC2CC3(CCC2C1)OCCCO3", "C1CC2CC1C1C2C2(CCCC2)CO1",
    "C1CCC2(CC1)C1C3CCC(C3)C1c1ccccc12", "c1ccc2c(c1)CC1(C2)C2Cc3ccccc3C21",
    "C[C@@]12CCCC[C@@H]1CC1(CC2)OCCO1", "O=C(CC1CCC2CCCCC2C1O)CC1CCC2CCCCC2C1O", "OC1CCC2CC(CCC2C1)OC1CCC2CC(O)CCC2C1")
# A heteroatom and a carbon chain with a double bond to a bridgehead.
COMPOSITE = (
    ("C1CC2OC=C1c1ccccc12", "(epoxymetheno)naphthalene"), ("C1CC2SC=C1c1ccccc12", "(sulfanometheno)naphthalene"),
    ("C1CC2NC=C1c1ccccc12", "(azanometheno)naphthalene"),
    ("C1CC2OC=C1c1cc(O)ccc12", "(epoxymetheno)naphthalen"),
    ("c1ccc2c(c1)CC1OC3=C(C2)CCCCC13", "(epoxymethanediylylidene)"),
    ("c1ccc2c(c1)CC1SC3=C(C2)CCCCC13", "(sulfanomethanediylylidene)"),
    ("c1ccc2c(c1)CC1NC3=C(C2)CCCCC13", "(azanomethanediylylidene)"),
    ("c1ccc2c(c1)CC1OCC3=C(C2)CCCCC13", "(epoxyethan[1,2]diyl[2]ylidene)"),
    ("c1ccc2c(c1)CC1OC3C(C2)CCCCC13", "(epoxymethanetriyl)"),
    ("CC1CC(C)C(=O)C2=C3ON4C(C)CC3(OC2=O)C(C=CC1=O)C4O", "(epoxymethanediylylidene)"))
# Two fused pairs of rings on both sides of a six- to eight-membered ring, with lactam and bridgehead nitrogen.
LACTAMS = (
    "O=C1C=CCC2C3CNC4CCCCC4C(C3)CN12", "O=C1CCCC2C3CC(CN12)C1CCCC(O)N1C3", "O=C1CCCC2C3CC(CN12)C1CCCCN1C3",
    "OC1CCCC2C3CC(CN12)C1CC(=O)CCN1C3", "O=C1CCCC2C3CC(CN12)C1CCCN1C3", "O=C1C=CC=C2C3CC(CN12)C1CCCCN1C3",
    "OC1CCCN2CC3CC(C12)CN1C(=O)CCCC31", "O=C1CCC2C3CC(CN12)C1CCCCN1C3", "C1CCN2CC3CC(C2C1)C1CCCCN1C3",
    "CC1CCCC2C3CC(CN12)C1CCOC(=O)N1C3", "OC1NC2CC(CN3C2CCCC3=O)C1", "O=C1CSCC2C3CC(CN12)C1CCCCN1C3")


def _components(name):
    """The text between the brackets of 'spiro[...]', with nested groups removed."""
    inside = name[re.search(r"spiro\[", name).end():]
    depth, kept = 1, ""
    for char in inside:
        depth -= char in ")]}"
        if not depth:
            break
        kept += char if depth == 1 and char not in ")]}([{" else ""
        depth += char in "([{"
    return kept


def test_hydrogen_and_double_bonds_stand_outside_the_spiro_brackets(naming):
    """P-24.3.2, P-31.2.3.3.3, for parents and for prefixes, esters and amides."""
    structures = SPIRO_READ + SPIRO_ENES + SPIRO_BRIDGES
    for structure, name in zip(structures, naming.order_invariant_names(structures), strict=True):
        inside = _components(name)
        assert not re.search(r"hydro|\d[a-z]?′*H|-(?:di)?ene?\b|cyclo(?:pent|hex)ene", inside), (structure, name)


def test_spiro_names_with_hydrogen_round_trip(naming, assert_graphs):
    names = naming.names(SPIRO_READ)
    assert_graphs(SPIRO_READ, names, raw_only=True)


def _double_bonds_inside(name):
    """The double bonds of a monocyclic component moved into the brackets, where OPSIN reads them."""
    ending = re.search(r"\]-(\d+(′?)(?:,\d+′?)*)-(di)?en(?:e(?=-)|(?=-))", name)
    ring = r"-cyclo([a-z]+)an(e?)\]" if ending[2] else r"\[cyclo([a-z]+)an(e?)-"
    moved = name[:ending.start() + 1] + name[ending.end():]
    unit = f"{ending[3] and 'a' or ''}-{ending[1].replace('′', '')}-{ending[3] or ''}ene"
    return re.sub(ring, lambda m: m[0].replace(f"cyclo{m[1]}an{m[2]}", f"cyclo{m[1]}{unit}"), moved)


def test_double_bonds_behind_the_spiro_brackets_keep_the_graph(naming, assert_graphs):
    """P-31.2.3.3.3: spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene."""
    names = naming.names(SPIRO_ENES)
    assert all(re.search(r"\]-[\d′,]+-(?:di)?ene?-", name) for name in names), names
    assert_graphs(SPIRO_ENES, map(_double_bonds_inside, names), raw_only=True)


def test_locants_of_a_spiro_component_stand_in_brackets(naming):
    """P-24.5.1: only the locants of the spiro atoms stand free beside the hyphens."""
    for name in naming.names(SPIRO_READ + SPIRO_ENES + SPIRO_BRIDGES):
        assert not re.search(r"spiro\[\d|\d′,\d+′*-\d|,\d+′+-\d", name), name


def test_primes_precede_the_letter_of_a_fusion_locant(naming, assert_graphs):
    """P-14.3.5: 4′a, not 4a′, and 4′ before 4a before 4′a in every ascending list."""
    from nispo.ring_frames import locant_key

    names = naming.order_invariant_names(PRIMED)
    # OPSIN reads the primed locant of a descriptor only with the letter first.
    assert_graphs(PRIMED, (re.sub(r"(\d)(′)([a-z])(?=[RS][,)])", r"\1\3\2", name) for name in names), raw_only=True)
    assert any(re.search(r"\d′[a-z]", name) for name in names)
    for name in names:
        assert not re.search(r"\d[a-z]′", name), name
        for cited in re.findall(r"((?:\d+′*[a-z]?,)+\d+′*[a-z]?)-(?:di|tri|tetra|hexa|octa|deca|dodeca)[a-z]*hydro", name):
            keys = [locant_key(locant.replace("′", "'")) for locant in cited.split(",")]
            assert keys == sorted(keys), name


@pytest.mark.parametrize("structure, bridge", COMPOSITE)
def test_heteroatom_and_carbon_chain_are_one_composite_bridge(naming, structure, bridge):
    """P-25.4.1.9: what one composite bridge can hold is no dependent bridge. OPSIN lacks most of these words."""
    name, = naming.order_invariant_names((structure,))
    assert bridge in name and not re.search(r"-(?:epoxy|sulfano|azano)-", name), name


def test_dipyrido_systems_with_a_bridge_have_names(naming, assert_graphs):
    """P-25.4.1.1: rings with a common path of three atoms are bridged, not fused."""
    names = naming.order_invariant_names(LACTAMS)
    assert_graphs(LACTAMS, names, raw_only=True)


