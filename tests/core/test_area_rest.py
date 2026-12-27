"""Round trips around long 'a' chains, polybasic esters, ring prefixes and one-carbon classes.

The structures were drawn for these tests, each family around one point where a
parent or a prefix could be chosen wrongly: a chain with four or more
heterounits that ends in an amide or acid group, two equal acid residues on one
linker, a double bond between a chain and a ring, an oxime beside a group that
is only a prefix, and molecules with one or two carbon atoms.
"""
import re

import pytest

FAMILIES = {
    "amides-on-replacement-chains": (
        "COCCOCCOCCOCC(=O)NC1CCCCC1", "COCCOCCOCCOCC(=O)N(C)CC", "CSCCSCCSCCSCC(=O)NC(C)C",
        "CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NC", "CN(C)CCOCCOCCOCCC(=O)Nc1ccccc1",
        "CC(=O)N[C@@H](C)C(=O)N[C@@H](CC(C)C)C(=O)N(C)[C@@H](C)C(=O)N[C@@H](CO)C(=O)NC1CCCCC1",
        "CS/C=C/C(=O)N(C)[C@@H](C)C(=O)N(C)[C@@H](C)C(=O)NCC(=O)NC",
        "CC(C)C(NC(=O)COCCOCCOCCOC)C(=O)NC1CC1", "O=C(CCOCCOCCOCCOCCN=[N+]=[N-])NC1CCCCC1",
        "CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)Nc1ccc([N+](=O)[O-])cc1"),
    "acids-on-replacement-chains": (
        "CSCCC(N)C(=O)NCC(=O)NCC(=O)NC(CC(=O)O)C(=O)NC(C=O)Cc1ccccc1",
        "CSCCNC(=O)CNC(=O)CNC(CC(=O)O)C(=O)NC(C=O)Cc1ccccc1", "CC(=O)NCC(=O)OCC(=O)NCC(=O)NCCC(=O)O"),
    "other-groups-beside-long-chains": (
        "O=C(NCCOCCOCCOCCO)c1ccccc1", "CC(=O)NCCOCCOCCOCCOC", "COCCOCCOCCOCC(=O)Nc1ccc(C(=O)O)cc1",
        "CC(=O)NC(CC(N)=O)C(=O)NC(CC(C)C)C(=O)N(C)C(C)C(=O)NC(CO)C(=O)NC1CCCCC1",
        "COCCOCCOCCOCC(=O)NCCS(N)(=O)=O", "CC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)N1CCCC1"),
    "oximes-and-hydrazones-beside-prefixes": (
        "O=[N+]([O-])c1ccc(C=NO)o1", "O=[N+]([O-])c1ccc(C(C)=NO)s1", "O=[N+]([O-])c1ccc(C=NOC)cc1",
        "[N-]=[N+]=Nc1ccc(C=NO)cc1", "O=[N+]([O-])c1ccc(C=NN)o1", "O=[N+]([O-])c1ccc(C=NNC(N)=O)o1",
        "[O-][n+]1ccccc1C=NO", "CC(C)=NN=C(C)C", "CCC(C)=NN=C(C)CC"),
    "one-and-two-carbon-classes": (
        "C=S", "C=[Se]", "O=C=S", "S=C=S", "COC(=O)Cl", "CSC(=O)Cl", "FC(F)=S", "ClC(Cl)=Nc1ccccc1", "CN=C(SC)SC",
        "C=C=S", "O=C=C(c1ccccc1)c1ccccc1", "CSC(=NC#N)SC"),
    "substituted-amido-prefixes": (
        "OC(=O)C(N)CCCCN(O)C=O", "OC(=O)c1ccc(N(O)C(C)=O)cc1", "OC(=O)c1ccc(N(OC)C(C)=O)cc1",
        "OC(=O)c1ccc(N(O)S(C)(=O)=O)cc1"),
    "ring-acyl-and-assembly-prefixes": (
        "OC(=O)CCSC(=O)C1CCCCC1=O", "CC(=O)NCc1cc(OC)cc(-c2ccccn2)n1", "CC(=O)NCc1ccc(-c2ccccc2)cc1",
        "CC(=O)NCc1ccc(-c2cccs2)s1"),
    "chains-with-ring-ylidenes": (
        "CC(=O)OC1CCC(C#C/C=C/C=C2/C=CC(=O)O2)CC1", "CC(=O)OCC/C=C/C=C1/CCCC(=O)C1",
        "CC(=O)OCC#C/C=C1/CCCC(Cl)C1"),
}


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_area_round_trips(naming, assert_graphs, family):
    assert_graphs(FAMILIES[family], naming.names(FAMILIES[family]), raw_only=True)


@pytest.mark.full_only
def test_amide_ends_a_replacement_chain(naming):
    """P-51.4.1.1: four heterounits beside the amide group give an 'a' name."""
    for name in naming.names(FAMILIES["amides-on-replacement-chains"]):
        assert re.search(r"(?:oxa|thia|aza)[a-z]+(?:-\d+-en)?(?:an)?-\d+-amide$", name), name


@pytest.mark.full_only
def test_acyl_group_of_a_replacement_chain(naming, assert_graphs):
    """P-65.1.7.4.1: the acyl prefix is made from the acid of the whole 'a' chain."""
    structures = tuple("COCCOCCOCCOCCC(=O)" + arm for arm in (
        "c1ccc(C(=O)O)cc1", "Oc1ccc(C(=O)O)cc1", "Sc1ccc(C(=O)O)cc1", "N(C)c1ccc(C(=O)O)cc1", "N1CCCC1C(=O)O"))
    names = naming.names(structures)
    assert all(re.search(r"-14-(?:oyl|amido)\)", name) for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_equal_phosphates_on_one_linker(naming, assert_graphs):
    """P-65.6.3.3.4.1: two equal ester residues are cited together, the linker last."""
    structures = ("CCOP(=O)(O)OCCCOP(=O)(O)OCC", "CCOP(=O)([O-])OCC(O)COP(=O)([O-])OCC",
                  "CC(=O)OC[C@@H](C)OP(=O)([O-])OCC(O)COP(=O)([O-])O[C@H](C)COC(C)=O")
    names = naming.names(structures)
    assert all(name.endswith("diyl bis(phosphate)") or name.endswith("diyl bis(hydrogen phosphate)") for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_phosphate_beside_a_ring_phosphate(naming, assert_graphs):
    """P-41: the ester of phosphoric acid is senior to a heterocycle with ring phosphorus."""
    structures = ("OP(=O)(O)OCC1COP(=O)(O)O1", "OP(=O)(O)OC1CCOP(=O)(O)OC1")
    names = naming.names(structures)
    assert all(name.endswith("dihydrogen phosphate") for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_pseudoketones_beside_prefix_only_groups(naming, assert_graphs):
    """P-64.3.2 and P-61: an azido group beside an N-acyl ring leaves the ketone suffix in place."""
    structures = ("O=C(C1CCCCC1)N1CCC(N=[N+]=[N-])CC1", "O=C(CCN=[N+]=[N-])N1CCCCC1", "O=C(c1ccccc1)N1CCC(OCN=[N+]=[N-])CC1",
                  "O=C([C@H]1C[C@@H](N=[N+]=[N-])CC1)N1CCCCC1", "O=C(c1ccccc1)N1CCOC(CN=[N+]=[N-])C1",
                  "S=C(c1ccc(N=[N+]=[N-])cc1)N1CCCCC1")
    names = naming.names(structures)
    assert all(re.search(r"(?:-1-one|methanone|methanethione)$", name) for name in names), names
    assert_graphs(structures, names, raw_only=True)
