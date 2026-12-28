"""Choice of the parent: senior suffixes, rings against chains, equal units and names that the Blue Book does not list."""
import re

import pytest


ENDINGS = {
    # P-65.1.2.2.1: three or more acid groups on an 'a' chain are its suffixes.
    "polyacid 'a' chains": ("carboxylic acid", (
        "OC(=O)CNCCC(C(=O)O)NCCC(C(=O)O)NCCNCC(=O)O",)),
    # P-44.1.1: the longest chain that ends in the acid group.
    "acids of long chains": ("oic acid", (
        "CC(CC(O)C(=O)O)NC(=O)C(C)NC(=O)C(C)N", "OC(CCO)CC(C)=CC(=O)O")),
    # P-68.3.1.1.2: a ring keeps its fusion name in the N-hydroxy imine.
    "oximes of fused rings": ("imine", (
        "CC12CCC3C(CCc4ccccc43)C1CCC2=NO", "CON=C1CC2C3CCc4ccccc4C3CCC2(C)C1=NOC",
        "C[C@]12CC[C@H]3[C@@H](CCc4ccccc43)[C@@H]1CC/C2=N/O", "C[C@]12CC[C@H]3[C@@H](CCc4ccccc43)[C@@H]1CC/C2=N\\O",
        "C[C@]12CC[C@H]3[C@@H](CCc4ccccc43)[C@@H]1CC/C2=N/OCc1ccccc1")),
    # P-41: a carboxylic acid is senior to sulfamic and sulfuric acid.
    "acids beside sulfo groups": ("carboxylic acid", (
        "O=C(O)C1OC(OC2CCOC(CO)C2NS(=O)(=O)O)CCC1", "O=C(O)C1OC(OC2CCOC(COS(=O)(=O)O)C2NS(=O)(=O)O)CCC1",
        "OC(=O)C1OC(Oc2ccccc2)CCC1OC1OC(CO)C(OC2OC(C(=O)O)C(OC3OC(CO)CCC3OS(=O)(=O)O)CC2)CC1NS(=O)(=O)O")),
    # P-61.5.3: the azinic group is a prefix beside the acid.
    "acids beside azinic groups": ("acid", (
        "CO/[N+]([O-])=C/C(=O)O", "CO/[N+]([O-])=C\\C(=O)O", "CO/[N+]([O-])=C/C(=O)N[C@@H](C)C(=O)O",
        "CO/[N+]([O-])=C/C[C@H](O)C(=O)O", "O/[N+]([O-])=C/C(=O)NCC(=O)O")),
    # P-44.1.2.2: the amide of a ring is senior to that of a chain.
    "amides of phanes": ("-carboxamide", (
        "C=C(NC(=O)C(=C)NC(=O)c1ccc2nc1C(=O)NCc1csc(n1)CNC2=O)C(N)=O", "CCC(=O)NCCNC(=O)c1ccc2nc1C(=O)NCc1csc(n1)CNC2=O")),
    # P-66.1.4.1.1 and P-51.3.1.
    "thioamides of rings": ("carbothioamide)", (
        "c1ccccc1C(=S)NCCNC(=S)c1ccccc1", "Oc1ccc(C(=S)NCCOCCNC(=S)c2ccc(O)cc2)cc1",
        "c1ccccc1C(=S)NCCC(=S)NCCC(=S)NCCCNC(=S)CCNC(=S)CCNC(=S)c1ccccc1")),
    "one thioamide of a ring": ("carbothioamide", (
        "c1ccccc1C(=S)NCCC(=S)NCCC(=S)NCCC(=S)NCCC(=S)NCC", "c1ccncc1C(=S)NCCOCCOCCOCCOCCNC(=S)c1ccncc1")),
    # P-41, P-66.4.1.2: guanidine is senior to the ring lactams.
    "two guanidines": ("diguanidine", (
        "NC(N)=NCCCC1NC(=O)C(CCCN=C(N)N)NC1=O", "NC(N)=NCCC[C@@H]1NC(=O)CNC(=O)[C@H](CCCN=C(N)N)NC1=O",
        "NC(N)=NCCOCCN=C(N)N", "NC(=N)NCCC[C@@H]1NC(=O)[C@H](CCCNC(=N)N)NC1=O")),
    # P-51.4.1.1: the nitrogen atom beside the acid carbon atom is a heterounit.
    "carbamic esters on 'a' chains": ("-1-oate", (
        "COC(=O)NCCNCCNCCNCC", "CC(C)(C)OC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NC", "COC(=O)N(C)CCNCCNCCNCC",
        "CC(C)(C)OC(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(N)=O")),
    "shorter carbamic esters": ("carbamate", ("COC(=O)NCCNCCOCC", "COC(=O)NCCNCCNCCNc1ccccc1")),
    # P-67.1.2.6.3.
    "hydrazides of nitrous and nitric acid": ("hydrazide", ("CCC=NNN=O", "CC/C=C/C=C/C=N/NN=O", "CCC=NN[N+](=O)[O-]")),
    # P-41, class 10, and P-67.1.2.5.1: an acid halide is senior to amides, hydroxy compounds and hydrides.
    "sulfamoyl halides": ("sulfamoyl chloride", (
        "ClCCN(C)S(=O)(=O)Cl", "OCCN(C)S(=O)(=O)Cl", "NC(=O)CCN(C)S(=O)(=O)Cl", "C[C@H](F)CN(C)S(=O)(=O)Cl")),
    "halides on ring nitrogen and carbon": ("yl chloride", (
        "O=S(=O)(Cl)N1CCCCC1", "O=S(=O)(Cl)N1CC[C@H](Cl)C1", "O=C(Cl)N1CCCCC1", "O=C(Cl)CCN(C)S(=O)(=O)Cl")),
    "senior classes beside sulfamoyl halides": ("etic acid", ("OC(=O)CN(C)S(=O)(=O)Cl",)),
    # P-41 and P-93.4.2.1: a configured ylidene arm on nitrogen leaves the hydroxy group its suffix.
    "alcohols beside ylidene arms": ("methanol", (
        "OCc1ccc(N/C(=C2/CCCOC2)c2ccccc2)cc1", "OCc1ccc(N/C(=C2\\CCCOC2)c2ccccc2)cc1", "OCc1ccc(N/C=C2/CCCOC2)cc1",
        "OCc1ccc(NC/C(=C2/CCCOC2)c2ccccc2)cc1", "OCc1ccc(NC(=C2CCCCC2)C)cc1")),
    "ketones with a hetero group on the ylidene carbon": ("one", (
        "O=C1Nc2ccccc2/C1=C(/Oc1ccccc1)c1ccccc1", "O=C1CCCC1=C(OC1CCCCC1)C1CC1", "O=C1CCCC1=C(Sc1ccccc1)c1ccccc1",
        "O=C1CCCC1=C(OCc1ccccc1)c1ccccc1", "O=C1CCCC1=C(N(C)CC)C1CC1", "O=C1CCCC1=C(N(C)c1ccccc1)c1ccccc1")),
    # P-91.3: the ester keeps the descriptor of the ylidene bond in its organyl group.
    "esters with a configured ylidene bond": ("acetate", (
        "CC(=O)OCC#C/C(C)=C/C=C2/C=C(/C=C/[C@@]34O[C@]3(C)C[C@@H](O)CC4(C)C)C(=O)O2",)),
    # P-64.2.1.1.
    "chalcones": ("chalcone", ("COc1ccc(/C=C/C(=O)c2ccccc2)cc1",)),
}
CAPPED_AMIDES = ("CC(=O)NCCOCCNC(=O)C", "c1ccccc1C(=O)NCCCNCCNCCNCCNCCCNC(=O)c1ccccc1",
                 "c1ccccc1C(=O)NCCC(=O)NCCC(=O)NCCCNC(=O)CCNC(=O)CCNC(=O)c1ccccc1", "CC(=O)N1CCN(C(C)=O)CC1")
ISOCYANIDES = ("[C-]#[N+]S", "[C-]#[N+][Si](C)(C)C")
YLIDENES = ("CC1(C)CCCCC1=CC=CC(C)=CC=CC=C(C)C=CC=CC(C)=CC=CC1OC(C)(C)CCC1", "OC1CCOC1=CC=CC=CC=CC=CC=CC=CCCCC")
UNLISTED = ("CC(C)CCCC(C)CCCC(C)CCCC(C)C", "C=N", "O=C1C=CN=CO1", "O=C1NC(=O)C1=O", "C1=NN1", "NC(=O)N1CO1")
UNLISTED_WORDS = re.compile("pristane|methyleneimine|azapyrone|azepinone|diazirinone|epoxyurea|furoxan|oxazinone|"
                            "oxalimide|selenazolium|thiapyrone")


@pytest.mark.full_only
@pytest.mark.parametrize("family", ENDINGS)
def test_names_end_with_the_senior_class(assert_graphs, naming, family):
    ending, structures = ENDINGS[family]
    names = naming.names(structures)
    readable = [(structure, name) for structure, name in zip(structures, names) if "phane-" not in name]
    if readable:                # the parser has no superscript locants of phanes
        assert_graphs(*zip(*readable), raw_only=True)
    for structure, name in zip(structures, names):
        assert name.endswith(ending) and not re.search("1-(?:oxa|thia|aza)[a-z]+an-1-yl", name), (structure, name)


@pytest.mark.full_only
@pytest.mark.parametrize("structures", (CAPPED_AMIDES, ISOCYANIDES, YLIDENES), ids=("amides", "isocyanides", "ylidenes"))
def test_other_parents_round_trip(assert_roundtrips, structures):
    assert_roundtrips(structures)


@pytest.mark.full_only
def test_equal_amides_are_multiplied(naming):
    """P-51.3.1: both amides are parents, on a short linking group and on an 'a' chain."""
    for structure, name in zip(CAPPED_AMIDES[:3], naming.names(CAPPED_AMIDES[:3])):
        assert name.startswith("N,N′-") and re.search("di(?:acet|benz)amide$", name), (structure, name)


@pytest.mark.full_only
def test_isocyano_is_a_prefix_on_heteroatoms(naming):
    """P-61.9."""
    for structure, name in zip(ISOCYANIDES, naming.names(ISOCYANIDES)):
        assert "isocyano" in name and "isocyanide" not in name, (structure, name)


def test_unlisted_trivial_names_are_not_written(naming):
    """A trivial name is preferred only when the recommendations list it."""
    for structure, name in zip(UNLISTED, naming.names(UNLISTED)):
        assert not name or not UNLISTED_WORDS.search(name), (structure, name)


@pytest.mark.full_only
def test_configured_acyl_arms_stay_amido_prefixes(naming):
    """P-66.1.1.4.3: the descriptor of an ylidene bond does not turn an amido prefix into acylamino."""
    for structure in ("OC(=O)CNC(=O)C/C=C1/CCCOC1", "OC(=O)C(C)NC(=O)/C=C1/CCCOC1"):
        assert "amido" in naming.name(structure), structure
