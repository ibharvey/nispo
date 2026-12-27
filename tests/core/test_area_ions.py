"""The parent of ions and zwitterions (P-41, P-72.6, P-72.7, P-73.1.2, P-73.6, P-73.7, P-74.1.3, P-69.2.3).

The structures were drawn for these tests. An anion is combined with every
kind of cationic group over chains, rings and amides, so the anion must stay
the suffix wherever the cation sits. Ring cations carry sugars and esters,
and amidinium groups stand beside acids, esters and amides.
"""

import re

import pytest

ANIONS = {"carboxylate": ("C(=O)[O-]", r"ate$"), "sulfonate": ("S(=O)(=O)[O-]", r"sulfonate$"),
          "sulfinate": ("S(=O)[O-]", r"sulfinate$"), "phosphonate": ("P(=O)([O-])[O-]", r"phosphonate$"),
          "hydrogen-phosphonate": ("P(=O)(O)[O-]", r"^hydrogen .*phosphonate$"),
          "phosphate": ("OP(=O)([O-])[O-]", r" phosphate$"), "sulfate": ("OS(=O)(=O)[O-]", r" sulfate$"),
          "phenoxide": ("c9ccc([O-])cc9", r"(?:phenoxide|olate)$")}
CATIONS = ("[NH3+]", "NC(=[NH2+])N", "NC(=[NH2+])", "C8CCCC[NH+]8", "c8[nH]c[nH+]c8", "c8cccc[n+]8")
LINKERS = ("{}CC{}", "{}CCCCC{}", "{}C7CCC({})CC7", "{}c7ccc({})cc7", "{}CC(=O)NCC{}", "{}c7ccc(C(=O)NCCC{})cc7")
N_ALKYL = ("C[NH2+]CC{}", "C[NH+](C)CCCC{}", "C[N+](C)(C)c7ccc({})cc7", "CC[N+](C)(C)CC(=O)NCC{}")
FAMILIES = {
    "configured-zwitterions": (
        "[NH3+][C@@H](CC(=O)NC)C(=O)[O-]", "[O-]S(=O)(=O)C[C@@H]([NH3+])CO", "OC[C@H](C[NH3+])CP(=O)([O-])[O-]",
        "C/C(=C\\C[NH3+])C(=O)[O-]", "NC(=[NH2+])[C@@H](C)[C@H](O)CC(=O)[O-]", "NC(=[NH2+])N[C@@H](CS)C(=O)[O-]",
        "[NH3+]CCCC[C@H](NC(=O)CNC(=O)[C@@H]([NH3+])CO)C(=O)[O-]",
        "NC(=[NH2+])NCCC[C@H](NC(=O)[C@@H]([NH3+])CC(=O)[O-])C(=O)[O-]",
        "[NH3+][C@@H](CSSC[C@H]([NH3+])C(=O)NCC(=O)[O-])C(=O)[O-]", "[O-]C(=O)CCC(=O)NCCCC[C@H]([NH3+])C(=O)[O-]"),
    "several-anions": (
        "[NH3+]Cc1cc(Oc2ccc(C(=O)[O-])c(C[NH3+])c2)ccc1C(=O)[O-]", "[O-]C(=O)C(=O)/C=C\\c1cccnc1C(=O)[O-]",
        "[O-]S(=O)(=O)c1ccc(C(=O)[O-])cc1C[NH3+]", "[NH3+]CC(O)c1ccc([O-])c(C(=O)[O-])c1",
        "[NH3+]C(Cc1ccc(OS(=O)(=O)[O-])cc1)C(=O)[O-]", "[O-]C(=O)C(CP(=O)([O-])[O-])CP(=O)([O-])[O-]"),
    "ring-azolium-arms": (
        "Cn1cc[n+](C)c1CCC(=O)[O-]", "Cn1cc[nH+]c1CCC(=O)[O-]", "c1ccc2c(c1)[nH]c([nH+]2)CCC(=O)[O-]",
        "c1[nH][nH+]cc1CCC(=O)[O-]", "C[n+]1ccn(c1)CCS(=O)(=O)[O-]", "C[n+]1cc(CCC(=O)[O-])n([C@@H]2CCCO2)c1"),
}
PHOSPHONATES = ("O=P([O-])([O-])CCP(=O)([O-])[O-]", "O=P([O-])(O)CCP(=O)(O)[O-]", "[NH3+]CCC(O)(P(=O)(O)[O-])P(=O)(O)[O-]",
                "O=P([O-])(O)c1ccc(P(=O)([O-])O)cc1", "O=P([O-])(O)CN(CP(=O)(O)[O-])CP(=O)(O)[O-]")
ONE_PHOSPHONATE = ("O=P([O-])(O)CCP(=O)(O)O", "OC(Cc1ccc[nH+]c1)(P(=O)(O)[O-])P(=O)(O)O", "O=P([O-])(O)[C@H](F)CC(=O)O")
AMIDINIUMS = (
    "CC(N)=[NH2+]", "NC=[NH2+]", "NC(=[NH2+])c1ccccc1", "NC(=[NH2+])CCC(=O)O", "CNC(C)=[NH+]C", "CC(=[N+](C)C)N", "NC(=[NH2+])CCN",
    "NC(=[NH2+])c1ccc(C(=O)OC)cc1", "NC(=[NH2+])CC(N)=[NH2+]", "NC(=[NH2+])CCC[NH3+]", "NC(=[NH2+])C1CCCCC1",
    "NC(=[NH2+])CCc1ccncc1", "NC(=[NH2+])c1ccc(OCCCOc2ccc(cc2)C(N)=[NH2+])cc1", "CC(N)=[NH+]CC(=O)O",
    "NC(=[NH2+])[C@@H](N)CC(=O)NC", "NC(=[NH2+])c1cccc(C[C@H](NC(=O)C)C(=O)N2CCCCC2)c1", "NC=[NH+]c1ccccc1")
SUGAR = "C8OC(CO)C(O)C(O)C8O"
COUMAROYL = "C8OC(COC(=O)C=Cc7ccc(O)cc7)C(O)C(O)C8O"
MALONYL = "C8OC(COC(=O)CC(=O)O)C(O)C(O)C8O"
DISACCHARIDE = "C8OC(COC(=O)C=Cc7ccc(O)c(OC)c7)C(O)C(O)C8OC6OC(CO)C(O)C(O)C6O"
RING_CATIONS = (
    f"c1cc(O)ccc1-c1[o+]c2cc(O)cc(O{SUGAR})c2cc1O{COUMAROYL}", f"c1cc(O)ccc1-c1[o+]c2cc(O)cc(O{SUGAR})c2cc1O{DISACCHARIDE}",
    f"c1cc(O)c(O)cc1-c1[o+]c2cc(O)cc(O{MALONYL})c2cc1O{DISACCHARIDE}", f"C[n+]1ccc(O{COUMAROYL})cc1",
    f"C[n+]1c2ccccc2ccc1O{DISACCHARIDE}", f"c1cc(O)ccc1-c1[s+]c2ccccc2cc1O{MALONYL}",
    f"c1ccccc1-c1cc(O{COUMAROYL})cc(-c2ccccc2)[o+]1", f"COC(=O)CCc1ccc2c(c1)[o+]c1cc(O{SUGAR})ccc1c2-c1ccccc1",
    "c1cc(O)c(O)cc1-c1[o+]c2cc(O)cc(O[C@@H]3O[C@H](COC(=O)CC(=O)O)[C@@H](O)[C@H](O)[C@H]3O)c2cc1O[C@@H]1O[C@H]"
    "(COC(=O)/C=C\\c2ccc(O)c(O)c2)[C@@H](O)[C@H](O)[C@H]1O", "CC(=O)OCC(OC(C)=O)COc1c[o+]c2ccccc2c1")
RADICALS = ("C/C=C/CC[CH2]", "C[C@H](O)CC[S]", "C[C@H](O)C[NH]", "C/C=C/[C]=O", "[CH2][C@H]1CC[C@@H](C)CC1", "C[C@H](O)C[NH2+]",
            "OC(=O)C[C@H](N)c1ccc([OH+])cc1", "C[C@H](Cl)[CH]CC", "[S]C[C@H](N)CC(=O)O")
ORGANOMETALS = ("OC(=O)c1cccc([Hg]Cl)c1", "CC[Hg]Cl", "C[Hg]c1ccc(O)cc1", "CC[Zn]CC", "C[Ti](Cl)(Cl)Cl", "OC(=O)CC[Hg]CCC(=O)O",
                "NCC[C@H](O)C[Hg]Br")

LINKED_CATIONS = (
    "C[n+]1cccc(COCCOCc2ccc[n+](C)c2)c1", "C[n+]1ccc(cc1)NCCCNc1cc[n+](C)cc1", "C[n+]1cccc(CNC(=O)CCC(=O)NCc2ccc[n+](C)c2)c1",
    "CC[N+](CC)(CC)CCCNC(=O)CCC(=O)NCCC[N+](CC)(CC)CC", "C[N+]1(CCOCCOCC[N+]2(C)CCCCC2)CCCCC1")
CHAIN_CATIONS = (
    "C[NH2+]CCCCC[NH3+]", "OCC[N+](C)(C)CCCC[N+](C)(C)CCO", "C[N+](C)(C)CC(O)C[N+](C)(C)C", "[NH3+]CCC[NH2+]CCCC[NH2+]CCC[NH3+]",
    "O[C@H](C[NH+](C)C)C[NH3+]")
FUNCTIONAL_ARMS = (
    "[NH3+]CC(=O)NCC[NH3+]", "[NH3+]CC(=O)NCCC[N+](C)(C)C", "[NH3+]CCNC(=O)c1ccc[nH+]c1", "C[n+]1ccc(cc1)C(=O)NCC[NH3+]",
    "[NH3+]Cc1ccc(cc1)C(=O)OCC[NH3+]", "[NH3+][C@@H](C)C(=O)N[C@@H](C[NH3+])CO", "C[N+](C)(C)CCNC(=O)NCC[NH3+]",
    "[NH3+]CC(=O)N(C)CCC[NH3+]", "C[S+](C)CCCC(=O)OCC[S+](C)C")


@pytest.mark.full_only
@pytest.mark.parametrize("structures", (LINKED_CATIONS, CHAIN_CATIONS, FUNCTIONAL_ARMS), ids=("linked", "chains", "arms"))
def test_several_cations_keep_a_cationic_suffix(naming, assert_graphs, structures):
    """P-73.1.2 and P-73.6: cationic suffixes and prefixes, not a chain with 'azonia' or 'aza' prefixes."""
    names = naming.names(structures)
    for name in names:
        assert re.search(r"(?:ium|ium\)|ium\])$", name) and not re.search(r"azonia|\d-aza-", name), name
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_configured_acylamino_arm_is_an_amido_prefix(naming, assert_graphs):
    """P-66.1.1.4.3: descriptors in the acyl group do not turn it into an oxoalkyl prefix."""
    structures = ("C[C@H](CC[NH3+])[C@@H]([NH3+])C(=O)Nc1ccc(C(=O)[O-])cc1", "C/C(CC[NH3+])=C/C(=O)Nc1ccc(C(=O)[O-])cc1",
                  "C[C@@H]([NH3+])C(=O)NCCCC(=O)[O-]", "C[C@H](CC[NH3+])[C@@H]([NH3+])C(=O)NCCCS(=O)(=O)[O-]")
    names = naming.names(structures)
    for name in names:
        assert "amido]" in name and "oxo" not in name and "azanyl" not in name, name
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_repeated_cationic_arm_is_named_as_the_cation_it_is(naming):
    """P-73.6: the arm is 'methanaminiumyl', in every pass over the same graph."""
    ester = "C[N+](C)(C)CCOC(=O)C=CC(=O)OCC[N+](C)(C)C"
    first, second = naming.names((ester, "O=C(OCC[N+](C)(C)C)C=CC(=O)OCC[N+](C)(C)C"))
    assert first == second and "methanaminiumyl" in first and "trimethylaminiumyl" not in first


@pytest.mark.full_only
@pytest.mark.parametrize("anion", sorted(ANIONS))
def test_anion_is_the_suffix_beside_every_cation(naming, assert_graphs, anion):
    """P-41 and P-74.1.3: the cationic group is a prefix, whatever joins it to the anion."""
    group, ending = ANIONS[anion]
    structures = tuple(link.format(cation, group) for cation in CATIONS for link in LINKERS)
    names = naming.names(structures)
    for name in names:
        assert re.search(ending, name) and "azonia" not in name, name
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("anion", sorted(ANIONS))
def test_substituted_ammonium_is_a_prefix_of_its_amine_cation(naming, anion):
    """P-73.6: the prefix adds 'yl' to the name of the aminium ion. OPSIN does not read these prefixes."""
    group, ending = ANIONS[anion]
    for name in naming.names(tuple(link.format(group) for link in N_ALKYL)):
        assert re.search(ending, name) and "aminiumyl" in name and "azaniumyl" not in name, name


@pytest.mark.full_only
@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_ion_round_trips(naming, assert_graphs, family):
    names = naming.names(FAMILIES[family])
    for name in names:
        assert name.endswith(("ate", "ate)", "ate]")) and "azonia" not in name, name
        assert not re.search(r"(?<![\w])(\d+)-oxido-(?:\d+,)*\1(?:,\d+)*-(?:di|tri)?oxo", name), name
    assert_graphs(FAMILIES[family], names, raw_only=True)


@pytest.mark.full_only
def test_phosphonate_ions(naming, assert_graphs):
    """P-51.3.1: equal ionized groups are multiplied; beside a neutral group the ionized one is the parent."""
    names = naming.names(PHOSPHONATES + ONE_PHOSPHONATE)
    for name in names[:len(PHOSPHONATES)]:
        assert re.search(r"(?:bis|tris)\((?:hydrogen )?phosphonate\)$", name), name
    for name in names[len(PHOSPHONATES):]:
        assert re.search(r"^hydrogen .*[)\]}]phosphonate$", name), name
    assert_graphs(PHOSPHONATES + ONE_PHOSPHONATE, names, raw_only=True)


@pytest.mark.full_only
def test_amidinium_ion_is_the_parent(naming, assert_graphs):
    """P-73.1.2.1 and P-41: acids, esters, amides and ammonium groups are prefixes of the imidamidium ion."""
    names = naming.names(AMIDINIUMS)
    for name in names:
        assert re.search(r"imidamidium\)?$", name), name
    # The name covers both tautomers; OPSIN draws it as C(=N)[NH3+].
    rows = [(structure.replace("C(N)=[NH2+]", "C(=N)[NH3+]").replace("NC(=[NH2+])", "[NH3+]C(=N)"), name)
            for structure, name in zip(AMIDINIUMS, names) if "[NH2+]" in structure and "NC=" not in structure]
    assert_graphs(*zip(*rows), raw_only=True)


@pytest.mark.full_only
def test_ring_cation_is_the_parent_of_its_glycosides(naming, assert_graphs):
    """P-41 and P-73.3.2: the cation is senior to the esters and acids of its sugars."""
    names = naming.names(RING_CATIONS)
    for name in names:
        assert re.search(r"(?:ylium|-ium)$", name) and "flavylium" not in name, name
    # P-52.2.5.1: the larger ones are linear phanes, which the oracle cannot read.
    read = [(s, n) for s, n in zip(RING_CATIONS, names) if "phan-" not in n]
    assert len(read) == 5
    assert_graphs(*zip(*read), raw_only=True)


@pytest.mark.full_only
def test_configured_radicals_have_their_descriptors(naming):
    """P-71 and P-91.3: a configured radical takes the parent of its constitution. OPSIN reads no radicals."""
    plain = tuple(re.sub(r"\[C@+H\]", "C", s).replace("/", "").replace("\\", "") for s in RADICALS)
    for name, flat in zip(naming.names(RADICALS), naming.names(plain)):
        assert re.search(r"\((?:\d*[RSEZrs],?)+\)-", name), name
        bare = re.sub(r"\((?:\d*[RSEZrs],?)+\)-", "", name)
        assert re.sub(r"[()\[\]{}]", "", bare) == re.sub(r"[()\[\]{}]", "", flat), name


@pytest.mark.full_only
def test_metal_is_the_centre_of_an_organometallic_compound(naming):
    """P-69.2.3: ligands before the name of the metal, never a chain with the metal as an 'a' atom."""
    for name in naming.names(ORGANOMETALS):
        assert name.endswith(("mercury", "zinc", "titanium")) and " " not in name, name
