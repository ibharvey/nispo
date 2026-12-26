"""Round trips of names whose principal group must stay a suffix.

The structures were drawn for these tests. Each family puts one kind of
senior group where a writer could lose it: on a ring with a raised bonding
number, on ring nitrogen, on a chain with four or more heterounits, beside a
thiocarbonic ester or a configured imine, or beside a nitro, azido or nitrooxy
group. Azole arms, whose indicated hydrogen is cited, are drawn on such chains.
"""

import pytest

RINGS = ("c1ccc2c(c1)S(=O)(=O)NCN2", "c1ccc2c(c1)S(=O)(=O)CC2", "C1CCS(=O)(=O)CC1", "c1cnc2ccccc2c1",
         "C1Cc2ccccc2O1", "C1CC12CCCC2", "c1cnccn1", "C1CC2CCC1C2")
ON_CARBON = ("CNC(=O)", "CCN(C)C(=O)", "NC(N)=NC(=O)", "NS(=O)(=O)", "CC(C)N(CCO)S(=O)(=O)", "OS(=O)(=O)",
             "C[C@H](CC)NC(=O)")
RING_NITROGEN = ("N1c2ccccc2C=Cc2ccccc12", "N1CCc2ccccc21", "N1c2ccccc2Sc2ccccc12", "N1CCC2(CC1)OCCO2",
                 "N1c2ccccc2CCc2cc(Cl)ccc12", "N1CC2CCC1C2")
ON_NITROGEN = ("NC(=O)", "CNC(=O)", "CC(C)N(C)C(=O)")
MONOCYCLE_NITROGEN = ("N1CCOCC1", "N1CCC(O)CC1", "N1CCC(=O)CC1", "N1CCC(C#N)CC1", "N1CC(C)C1", "N1CCC[C@H]1C",
                      "n1ccnc1")
ACID_ON_NITROGEN = ("CNC(=O)", "O=C(NCC7CC7)", "CNC(=S)", "S=C(Nc7ccccc7)", "OS(=O)(=O)")
AMINE_CHAINS = ("CNCC{}", "CN(C)CC{}", "CCNC(C)C{}", "CNC=C{}", "CNCCOCC{}", "CN(CC=C)CC{}", "OCC(NC)C{}")
NEUTRAL_CHARGED = ("[N+](=O)[O-]", "O[N+](=O)[O-]", "N=[N+]=[N-]", "c8ccc([N+](=O)[O-])cc8")
AZOLES = ("n1cccc1", "n1cncn1", "n1nccn1", "n1cnnn1", "n1ncnn1", "n1c(C)ncc1", "c1cncn1C", "c1c(C)[nH]cn1",
          "c1c(C)nc[nH]1", "c1ccn[nH]1", "c1nnn(C)n1", "c1cc(C)nn1C")
AZOLE_CHAINS = ("CC(=O)NC{}", "OC(=O)CC{}", "CNCC{}", "OCC{}")
FAMILIES = {
    "ring-thiones": ("S=C1CCc2ccccc2N1", "S=c1[nH]c2ccccc2o1", "CN1C(=S)c2ccccc2C1=S", "Cc1cc2c(=S)[nH]cnc2s1",
                     "S=C1OCc2ccccc21", "OCC1Cc2ccccc2C(=S)N1", "S=C1NCC2(CCCCC2)N1", "NCc1ccc2[nH]c(=S)[nH]c2c1",
                     "S=c1[nH]nc2ccccn12"),
    "sulfinyl-and-sulfonyl": ("O=S(CCCl)c1nc2ccccc2[nH]1", "O=S(Cc1ccccn1)c1ccccc1", "O=S(=O)(CC(C)C)c1ccccn1",
                              "O=S(=O)(Cc1ccccn1)c1cccs1", "OC(=O)c1cccc(c1)S(=O)(=O)CC1CC1",
                              "CS(=O)(=O)c1ccc2c(c1)S(=O)(=O)NCN2"),
    "replacement-chains": ("COC(=O)NCCOCCOCCCNC(=O)OC", "CCOC(=O)CNCCNCCNCCNCC(=O)OC",
                           "COC(=O)OCCSCCN(C)COCC(=O)OC", "OC(=O)N(C)CCNCCNCCN(C)C(=O)O",
                           "COC(=O)NCC(=O)NNCC(C)NC(=O)CNC(=O)OC",
                           "CC(C)(C)OC(=O)N[C@@H](C)COCCN(Cc1ccccc1)C[C@H](O)CNC(=O)OC"),
    "beside-thiocarbonic-esters": ("CSC(=S)NCC(=O)O", "CCOC(=S)SCC(=O)O", "COC(=S)NCC(=O)O", "CSC(=O)NCC(=O)O",
                                   "CCSC(=S)NC(C)CS(=O)(=O)O"),
    "beside-configured-imines": ("OC(=O)CC/C=N/CC=C", "OC(=O)CC/C=N\\CC=C", "NC(=O)CC/C(C)=N/CCO",
                                 "COC(=O)CCC/C=N\\[C@@H](C)CC"),
    "acylguanidines": ("NC(N)=NC(=O)CC", "CNC(N)=NC(=O)c1ccccc1", "CNC(NC)=NC(=O)c1cnccn1",
                       "NC(N)=NC(=O)c1nc(Cl)ccc1N"),
    "nitrates-and-nitrites": ("OCCCO[N+](=O)[O-]", "CC(=O)CO[N+](=O)[O-]", "O=C(NCCO[N+](=O)[O-])c1ccco1",
                              "N#CCCCO[N+](=O)[O-]", "C[C@H](CO)O[N+](=O)[O-]", "OC(=O)CCCO[N+](=O)[O-]",
                              "CCC(=O)OCCO[N+](=O)[O-]", "CNCCON=O"),
    "sulfonylguanidines-and-amidines": ("NC(N)=NS(=O)(=O)c1cccs1", "CNC(N)=NS(=O)(=O)C1CC1",
                                        "CC(N)=NS(=O)(=O)c1ccco1", "CN(C)C=NS(=O)(=O)CC", "CCC(N)=NS(N)(=O)=O",
                                        "CCC(N)=NC(=O)c1ccncc1"),
    "sulfamoyl-and-sulfo": ("CC(=O)NS(=O)(=O)N(C)CC", "CCOC(=O)NS(=O)(=O)NC1CC1", "CCC(=O)NS(=O)(=O)Nc1ccccc1",
                            "OC(=O)C1CCN1S(=O)(=O)O", "CC1C(N)C(=O)N1S(=O)(=O)O", "O=C1CCC(=O)N1S(=O)(=O)O"),
    "repeated-azoles": ("O=C(O)C(n1cccn1)n1cccn1", "S=C(n1cccc1)n1cccc1", "OC(c1c[nH]cn1)c1c[nH]cn1"),
}


@pytest.mark.parametrize("ring", RINGS)
def test_suffix_on_ring_carbon_round_trips(naming, assert_graphs, ring):
    structures = tuple(group + ring for group in ON_CARBON)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("ring", RING_NITROGEN)
def test_carboxamide_on_ring_nitrogen_round_trips(naming, assert_graphs, ring):
    structures = tuple(group + ring for group in ON_NITROGEN)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("ring", MONOCYCLE_NITROGEN)
def test_acid_on_simple_ring_nitrogen_round_trips(naming, assert_graphs, ring):
    structures = tuple(group + ring for group in ACID_ON_NITROGEN)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("group", NEUTRAL_CHARGED)
def test_amine_beside_neutral_charged_group_round_trips(naming, assert_graphs, group):
    structures = tuple(chain.format(group) for chain in AMINE_CHAINS)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("azole", AZOLES)
def test_azole_arm_round_trips(naming, assert_graphs, azole):
    structures = tuple(chain.format(azole) for chain in AZOLE_CHAINS)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("structures", FAMILIES.values(), ids=FAMILIES)
def test_senior_group_round_trips(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
