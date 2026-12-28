"""Marks, order and locants of the units inside a name.

The structures were drawn for these tests. Each rule is tried where it acts and
beside a unit of the same look where it must not act.
"""

import re

import pytest

BENZOIC = "OC(=O)c1ccccc1"
COMPOUND_OXYCARBONYL = ("OCCOC", "OCCl", "OCC(C)C", "OCCCC(=O)N", "OC(C)C", "Oc2ccc(Cl)cc2", "OCc2ccccc2", "O[C@H](C)c2ccccc2")
SIMPLE_OXYCARBONYL = ("OC", "OCC", "OCCC", "Oc2ccccc2", "OC(C)(C)C")
ONE_NITROGEN = ("NC(=O)N(C)N=O", "NC(=O)N(C)CCCl", "NC(=S)N(C)O", "OC(=O)N(CC)c2ccccc2", "S(=O)(=O)N(C)CCCl", "NC(=O)N(CC)C2CC2")
ONE_CARBON = ("[C@H](O)c2ccccc2", "O[C@H](C#N)c2ccccc2", "[C@@H](Cl)[C@H]2CCCO2", "O[C@@H](C2CC2)c2ccccc2", "[C@H](F)C2CC2")
MORE_CARBON = ("O[C@H](C)C#N", "[C@H](C)c2ccccc2", "C[C@H](O)c2ccccc2")
# (structures, the word of the prefix that is cited first and must have the lower locant)
SYMMETRIC_RINGS = (
    ("[O-]c1ccccc1Oc1cccc(O)c1[O-]", "hydroxy", "oxidophen"), ("[O-]c1ccccc1Oc1cccc(OC)c1[O-]", "methoxy", "oxidophen"),
    ("[O-]c1ccccc1Cc1cccc(O)c1[O-]", "hydroxy", "oxidophen"), ("[O-]c1ccccc1Oc1cccc(Cl)c1[O-]", "chloro", "oxidophen"),
    ("OC(=O)Cc1c(OC)cccc1O", "hydroxy", "methoxy"),
    ("OC(=O)CC1C(Br)CCCC1Cl", "bromo", "chloro"), ("OC(=O)Cc1c(C)cncc1Br", "bromo", "methyl"),
)
YLIDENE_UNITS = tuple(parent.format(unit) for unit in ("/C(=C2/CCCOC2)c2ccccc2", "/C(=C2/C(=O)Nc3ccccc32)c2ccccc2", "/C(=C2/CCCOC2)C#N")
                      for parent in ("OC(=O)c1ccc(N{})cc1", "OC(=O)Cc1ccc(O{})cc1", "CCOC(=O)c1ccc(N{})cc1",
                                     "NC(=O)c1ccc(S{})cc1", "O=C1CCCCC1N{}"))
POLYOL_ESTERS = (
    "O=C(CC)Oc1c(OC(C)=O)c(-c2ccccc2)c(OC(C)=O)c(OC(C)=O)c1-c1ccccc1",
    "O=C(CC)Oc1c(OC(C)=O)c(-c2ccc(O)cc2)c(OC(C)=O)c(OC(=O)CC)c1-c1ccc(O)cc1",
    "O=C(CC)Oc1cc(OC(C)=O)cc(OC(=O)C)c1", "CCC(=O)OCC(COC(=O)CC)OC(C)=O", "CCC(=O)OCC(COC(C)=O)OC(C)=O",
)


def _locant(name, word):
    """The locant of the prefix at depth zero that holds ``word``."""
    depth, found = 0, None
    for match in re.finditer(rf"[(\[{{]|[)\]}}]|(?<![\w,^])(\d+)-|{word}", name):
        text = match[0]
        if text in "([{":
            depth += 1
        elif text in ")]}":
            depth -= 1
        elif match[1]:
            found = int(match[1]) if not depth else found
        else:
            return found
    raise AssertionError((name, word))


@pytest.mark.full_only
def test_compound_oxy_prefix_is_enclosed_before_carbonyl(naming, assert_graphs):
    """P-16.5.1.1 and P-63.2.2.2: (2-methoxyethoxy)carbonyl, but tert-butoxycarbonyl."""
    compound = tuple(f"{BENZOIC}C(=O){end}" for end in COMPOUND_OXYCARBONYL)
    simple = tuple(f"{BENZOIC}C(=O){end}" for end in SIMPLE_OXYCARBONYL)
    names = naming.names(compound + simple)
    assert all(re.search(r"[)\]]carbonyl", name) for name in names[:len(compound)]), names
    assert not any(re.search(r"[)\]]carbonyl", name) for name in names[len(compound):]), names
    assert_graphs(compound + simple, names, raw_only=True)


@pytest.mark.full_only
def test_long_substituted_chain_is_enclosed_before_oxy(naming, assert_graphs):
    """P-63.2.2.1.1 against P-63.2.2.2: only methoxy to butoxy and phenoxy are contracted."""
    long = tuple(f"{BENZOIC}O{'C' * size}C(C)C" for size in (3, 4, 7, 12))
    short = (f"{BENZOIC}OCC(C)C", f"{BENZOIC}OCCC(C)C", f"{BENZOIC}OCCc2ccccc2", f"{BENZOIC}OC(C2CC2)c2ccccc2")
    names = naming.names(long + short)
    assert all("yl)oxy]" in name for name in names[:len(long)]), names
    assert not any("yl)oxy" in name or "yl]oxy" in name for name in names[len(long):]), names
    assert_graphs(long + short, names, raw_only=True)


@pytest.mark.full_only
def test_carbamoyl_needs_no_nitrogen_locant(naming, assert_graphs):
    """P-66.1.1.4.1.1; carbamimidoyl has two nitrogen atoms and keeps the locants."""
    structures = tuple(BENZOIC + end for end in ONE_NITROGEN)
    names = naming.names(structures)
    assert not any("N-" in name for name in names), names
    assert_graphs(structures, names, raw_only=True)
    amidine = (f"{BENZOIC}NC(=NC)N(C)C",)
    names = naming.names(amidine)
    assert "N,N" in names[0], names
    assert_graphs(amidine, names, raw_only=True)
    names = naming.names(("CNS(=O)(=O)Cl", "CN(CC)S(=O)(=O)Cl"))     # P-67.1.2.5.1: no prefix
    assert all("N-" in name for name in names), names


@pytest.mark.full_only
def test_descriptor_of_a_one_carbon_centre_has_no_locant(naming, assert_graphs):
    """P-14.3.4.1: only a longer chain numbers its centre."""
    one, more = (tuple(BENZOIC + end for end in ends) for ends in (ONE_CARBON, MORE_CARBON))
    names = naming.names(one + more)
    assert all(re.search(r"\([RS]\)-", name) for name in names[:len(one)]), names
    assert all(re.search(r"\([12][RS]\)-", name) for name in names[len(one):]), names
    assert_graphs(one + more, names, raw_only=True)


@pytest.mark.full_only
def test_first_cited_prefix_takes_the_lower_locant(naming, assert_graphs):
    """P-14.4 (g), with P-14.5 for what is cited first."""
    structures = tuple(row[0] for row in SYMMETRIC_RINGS)
    names = naming.names(structures)
    for name, (_structure, first, second) in zip(names, SYMMETRIC_RINGS, strict=True):
        inner = name if name.endswith(("late", "ate")) else name[1:name.index("yl)")]
        assert _locant(inner, first) < _locant(inner, second), name
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_bond_descriptor_stands_before_its_own_unit(naming, assert_graphs):
    """P-93.4.1: never before the parent or the ester words, which have no such bond."""
    names = naming.names(YLIDENE_UNITS)
    for name in names:
        assert not re.match(r"\([EZ]\)-", name) and " (E)-" not in name and " (Z)-" not in name, name
        assert re.search(r"\((?:\d+)?[EZ]\)-", name), name
    assert_graphs(YLIDENE_UNITS, names, raw_only=True)


@pytest.mark.full_only
def test_first_cited_anion_takes_the_lowest_locant(naming):
    """P-65.6.3.3.3.2 over every symmetry of the polyol."""
    names = naming.names(POLYOL_ESTERS)
    ring = [name for name in names if "terphenyl" in name]
    assert len(ring) == 2 and all(re.search(r"yl 2\^2(?:,2\^\d)*-(?:di|tri)?acetate", name) for name in ring), names
    assert "1,3-diacetate" in names[2] and "2-acetate" in names[3] and "1,2-diacetate" in names[4], names


@pytest.mark.full_only
def test_located_anion_is_enclosed_after_the_polyol_locant(naming):
    """P-16.5.1.2: two locants of different units do not meet."""
    names = naming.names(("O=C(c1cccnc1)OCC(C)OC(C)=O", "O=C(C=C)OCC(C)OC(C)=O", "O=C(C1CC1)OCC(C)OC(C)=O"))
    assert not any(re.search(r" \d+-[a-z]+-\d", name) for name in names), names
    assert "(" not in names[2], names


@pytest.mark.full_only
@pytest.mark.parametrize("count", (4, 12, 14, 15, 19))
def test_substituted_prefix_takes_a_kis_multiplier(naming, assert_graphs, count):
    """P-16.3.5 (a) has no upper limit; P-16.3.4 (a) for simple prefixes."""
    structures = (f"NC(=O){'C(CO)' * count}C", f"NC(=O){'C(Cl)' * count}C")
    names = naming.names(structures)
    assert re.search(r"(?:tris|kis)\(hydroxymethyl\)", names[0]), names
    assert "kis" not in names[1] and "chloro" in names[1], names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_ligand_and_hydroxy_on_phosphorus_are_in_alphabetical_order(naming, assert_graphs):
    """P-14.5.2, and the same for the words of an ester (P-65.6.3.2)."""
    structures = tuple(f"OC(=O)c1ccccc1OP(=O)(O)O{end}" for end in ("CCBr", "CC", "CC(C)C", "c2ccccc2", "CCCCCC"))
    names = naming.names(structures)
    before = [name.index("hydroxy") for name in names]
    other = [name.index(word) for name, word in zip(names, ("bromo", "ethoxy", "methylprop", "phenoxy", "hexyl"), strict=True)]
    assert [a < b for a, b in zip(before, other, strict=True)] == [False, False, True, True, False], names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_sulfonamide_cites_nitrogen_and_ring_prefixes_in_one_order(naming, assert_graphs):
    """P-14.5 and P-31.1.4: the ring suffix keeps its locant when the ring is substituted."""
    structures = tuple(f"O=S(=O)(NC1CCNCC1)c1cc({end})ccc1C" for end in ("S(=O)(=O)c2ccccc2", "S(C)(=O)=O", "Cl", "OC(F)(F)F"))
    names = naming.names(structures)
    assert all(name.endswith("benzene-1-sulfonamide") for name in names), names
    assert not any(name.startswith("N-") for name in names), names
    assert_graphs(structures, names, raw_only=True)


def test_isotope_labels_stay_with_their_group(naming, assert_graphs):
    """P-82.2: a label such as (2H5) belongs to the name after it and is not sorted as a prefix."""
    structures = ("[2H]c1c([2H])c([2H])c(-c2cnn(CCOC)c2)c([2H])c1[2H]", "[2H]C([2H])([2H])c1ccc(Oc2ccccc2C)cc1Cl",
                  "COc1cc(C([2H])([2H])C([2H])([2H])[2H])ccc1O", "Oc1c([13CH3])cccc1Cl")
    assert_graphs(structures, naming.names(structures))
