"""Round trips of long chains whose principal group, heteroatoms or ionic centres must stay in one parent.

The structures were drawn for these tests: peptide chains without a free acid
end, oligoethers, oligoesters and polyamines that carry each class of suffix
group, substituent chains that go on beyond their point of attachment, and
carbon chains with a cationic carbon atom and an anionic group.
"""

import re

import pytest

RESIDUES = ("NCC(=O)", "NC(C)C(=O)", "N(C)CC(=O)", "NC(CO)C(=O)", "NC(CC(C)C)C(=O)", "N1CCCC1C(=O)", "NC(CCSC)C(=O)")
PEPTIDE_ENDS = ("N", "NCC", "N(C)C", "NCC=O", "NC(C)CO", "N1CCCC1", "NCc1ccccc1")
CHAINS = ("CCOCCOCCOCCOCC", "c1ccccc1COCCOCCOCCOCC", "CCOC[C@H](C)OCCOCCOCC", "CCOCC(C1CCCC1)OCCOCCOCC",
          "CCOCCN(C)CCOCCOCC", "C=CCOCCSCCOCCOCC", "ClCCOCCOCCOCCOCC", "[N-]=[N+]=NCCOCCOCCOCCOCC")
GROUPS = {
    "sulfonic acid": "S(=O)(=O)O", "sulfonamide": "S(=O)(=O)NC", "carbothioic acid": "C(=O)SC", "ester": "CC(=O)OCC",
    "amide": "CC(=O)NC", "acyl chloride": "CC(=O)Cl", "nitrile": "CC#N", "amidine": "CC(=N)N", "hydrazide": "CC(=O)NN",
    "aldehyde": "CC=O", "ketone": "CC(C)=O", "alcohol": "O", "thiol": "S", "peroxol": "OO", "amine": "NC", "imine": "CC=N",
    "boronic acid": "B(O)O"}
FAMILIES = {
    "two-suffixes-on-one-chain": (
        "NC(CCC(N)=O)C(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(N)=O", "CC(=O)NC(CC(N)=O)C(=O)NCC(=O)NC(C)C(=O)NCC(=O)NCC(=O)NC",
        "NCCOCCNCCOCCOCCN", "CNCCOCCN(C)CCOCCOCCNCC", "NCC(N)COCCOCCOCCOCC", "NCCN(CCN)CCNCCNCCN(CCN)CCN",
        "SCCOCCOCCOCCOCCS", "O=CCOCCOCCOCCOCC=O", "CC(=O)CCOCCOCCOCCOCC(C)=O", "C[N+](C)(C)CCOCCOCCOCCOCC[N+](C)(C)C"),
    "unsaturated-chain-ends": (
        "C#CCCCC(=O)NCC(=O)NC(C)C(=O)NCC(=O)NCC(=O)NCC(N)=O", "C=CCCC(=O)NCC(=O)NC(C)C(=O)NCC(=O)NCC(=O)NCCC",
        "C/C=C/C(=O)NCC(=O)NC(C)C(=O)NCC(=O)NCC(=O)NC", "C=CCOCCOCCOCCOCCC(=O)OCC", "C#CCOCCOCCOCCOCCO",
        "N#CCCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)NC", "C/C=C(/NC(=O)CC)C(=O)NCC(=O)NCC(=O)NCC(=O)NCC(N)=O"),
    "oligoesters": (
        "CC(O)C(=O)OC(C)C(=O)OC(C)C(=O)OC(C)C(=O)OC(C)C(=O)OC", "CCC(=O)OCC(=O)OCC(=O)OCC(=O)OCC(=O)OCC",
        "OCCCC(=O)OCCCC(=O)OCCCC(=O)OCCCC(=O)OCCCC(=O)OC(C)C", "CC(=O)OCCOCCOCCOCC(=O)OC", "CC(=O)OCCOCCOCCOCCOC(=O)CC",
        "O=C(c1ccccc1)OCC(=O)OCC(=O)OCC(=O)OCC(=O)OCC(=O)OC"),
    "chains-beyond-the-attachment": (
        "CCOCCOCC(OCCOCC)C1CCCC1C(=O)O", "CCOCCOCC(COCCOCC)c1ccccc1C(=O)O", "O=C(O)C1CCCCC1C(C)OCCOCCOCCOC",
        "CC(=O)NCC(=O)NCC(=O)NC(CC)C(=O)NCC(=O)NCC1CCCC1C(=O)O", "OP(=O)(O)CC(OCCOCC)COCCOCC"),
    "two-groups-on-one-carbon": (
        "CC(S(=O)(=O)O)(S(=O)(=O)O)CCOCCOCCOCCOC", "OC(O)CCOCCOCCOCCOC", "NC(N)CCOCCOCCOCCOC", "CN(C)C(N(C)C)CCOCCOCCOCCOC",
        "CC(CC)(c1ccc(O)cc1)c1ccc(O)cc1", "CCNCNCC", "NC(=O)NCC1CCC(CNC(N)=O)CC1", "OS(=O)(=O)C(CC)S(=O)(=O)O"),
    "rings-inside-peptides": (
        "CC(=O)NCC(=O)NCC(=O)N1CCCC1C(=O)NCC(=O)NCC(=O)NCC(=O)NCC(N)=O", "O=C(NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC=O)C1CCCN1",
        "CC(=O)NCC(=O)NCC(=O)NCC(=O)N1CCCC1C(=O)NCC(=O)NC(C)CO"),
}
ZWITTERIONS = (
    "C[CH+]CC[O-]", "C[CH+]CC[S-]", "C[C+](C)CC([O-])CC[O-]", "C=C[CH+]C=CC([O-])=CC", "CC(C)=CC=C[CH+]C=C(C)C([O-])=CC(C)=O",
    "CC(C)=C/C=C/C(C)=C/[CH+]/C=C(C)/C=C/C(=O)CC[O-]", "c1ccccc1C[CH+]CC([O-])=CC(C)=O", "C[C+](CCCO)CCC[O-]",
    "FC(F)(F)[CH+]CCCC[O-]", "O=[N+]([O-])CC[CH+]CC[O-]", "C[CH+]CC(C)CC(=O)[O-]", "[O-]C(=O)CC[CH+]CC(CC)C(=O)[O-]")


@pytest.mark.parametrize("end", PEPTIDE_ENDS)
def test_peptide_without_acid_end_round_trips(naming, assert_graphs, end):
    structures = tuple("CCC(=O)" + "".join(RESIDUES[(start + 2 * k) % len(RESIDUES)] for k in range(length)) + end
                       for start, length in enumerate((4, 5, 6, 8)))
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("group", GROUPS.values(), ids=GROUPS)
def test_group_on_hetero_chain_round_trips(naming, assert_graphs, group):
    structures = tuple(chain + group for chain in CHAINS)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("structures", FAMILIES.values(), ids=FAMILIES)
def test_long_chain_round_trips(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
def test_zwitterion_on_a_carbon_chain_round_trips(naming, assert_graphs):
    names = naming.names(ZWITTERIONS)
    assert_graphs(ZWITTERIONS, names, raw_only=True)
    assert all(re.search(r"-\d+-ylium-[\d,]+-(?:di)?(?:ol|thiol|o)ate$", name) for name in names)


@pytest.mark.full_only
@pytest.mark.parametrize("group", ("O", "S", "N", "CC(C)=O", "CC(=O)NC", "S(=O)(=O)O", "CC=O"))
def test_configuration_keeps_the_hetero_chain(naming, group):
    """A stereocentre in the chain adds descriptors and changes no other part of the name."""
    configured, plain = naming.names(("CCOC[C@H](C)OCCOCCOCC" + group, "CCOCC(C)OCCOCCOCC" + group))
    assert configured and re.sub(r"\(\d+[RS]\)-", "", configured) == plain
