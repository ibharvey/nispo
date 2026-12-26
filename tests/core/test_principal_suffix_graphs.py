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
    "hydrogenated-fused-arms": ("CC(=O)OC1CCC2C(CCC3CCCCC32)C1", "CC(=O)SC1CCC2C1CCC1CCCCC12", "CCC(=O)NC1CCC2CCCCC2C1",
                                "CC(=O)C1CCC2C1CCC1CC(NC)CCC12", "OC(=O)CC1CCC2C1CCC1CCCCC12"),
    "configured-steroid-arms": (
        "CCC(=O)O[C@H]1CC[C@H]2[C@@H]3CCc4cc(O)ccc4[C@H]3CC[C@]12C",
        "CC(=O)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](OC)CC[C@]4(C)[C@H]3CC[C@]12C",
        "CC(=O)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](NC)CC[C@]4(C)[C@H]3CC[C@]12C",
        "CCO[C@H]1CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C"),
    "spiro-lactone-arms": ("CCC(=O)SC1CCC2(CC1)CCC(=O)O2", "CC(=O)OC1CCC2(CC1)OCCO2",
                           "CCC(=O)S[C@@H]1CC2=CC(=O)CC[C@]2(C)[C@H]2CC[C@@]3(C)[C@@H](CC[C@@]34CCC(=O)O4)[C@H]12",
                           "OC(=O)CCC1CC2=CC(=O)CCC2(C)C2CCC3(C)C(CCC34CCC(=O)O4)C12"),
    "esters-beside-lactones-and-lactams": ("CC(=O)SCC1CCC(=O)O1", "CCC(=S)OC1CCNC1=O", "CCC(=O)SCC1COC(=O)O1"),
    "biguanides-and-ylidene-guanidines": ("CCN(CC)C(=N)NC(N)=N", "CC(C)NC(=N)NC(=N)Nc1ccc(F)cc1", "CCN(C)C(=N)N=C(N)N",
                                          "CCNC(=N)N=C(N)Nc1ccc(Cl)cc1", "N=C(NCCc1ccccc1)NC(N)=N"),
    "sulfamic-acids": ("CCC(=O)NS(=O)(=O)O", "CC(=O)N(CC)S(=O)(=O)O", "O=C(NS(=O)(=O)O)c1ccccc1",
                       "OCCCNS(=O)(=O)O", "OC(=O)CCNS(=O)(=O)O"),
    "acylsulfonamides-on-ring-nitrogen": ("CCC(=O)NS(=O)(=O)N1CCCC1", "O=C(NS(=O)(=O)N1CCOCC1)c1ccccc1",
                                          "CC(=O)N(C)S(=O)(=O)N1CCCCC1", "CC(=O)NS(=O)(=O)N1CCN(C)CC1"),
    "ethynyl-prefixes": ("C#CC1CCCCC1CC", "OC(=O)c1cc(C#C)cc(C#C)c1", "CCC(=O)Nc1ccc(C#C)cc1", "CC(=O)N(C#C)c1ccccc1"),
    "linked-ureas-and-guanidines": ("NC(=O)NCCCNC(N)=O", "CCNC(=O)NCCCNC(=O)NCC", "NC(=S)NCC(C)NC(N)=S", "NC(=N)NCCCNC(N)=N",
                                    "CCNC(=N)NCCOCCNC(=N)NCC", "CNC(=O)Nc1ccc(cc1)NC(=O)NC"),
    "condensed-guanidines-on-rings-and-chains": (
        "NC(=N)NC(=N)N1CCCCC1", "NC(=O)NC(=O)N1CCCC1", "OC(=O)CCNC(=N)NC(N)=N", "OCCCNC(=N)NC(N)=N",
        "N=C(NCCCCNC(=N)NC(=N)Nc1ccccc1)NC(=N)Nc1ccccc1", "CNC(=O)NC(=O)NCCCCNC(=O)NC(=O)NC"),
    "sulfonyl-on-any-ring-nitrogen": (
        "CCNS(=O)(=O)n1cccn1", "CCC(=O)NS(=O)(=O)n1cccc1", "NNS(=O)(=O)N1CCOCC1", "CC(=O)NNS(=O)(=O)n1cccc1",
        "NC(=O)NS(=O)(=O)N1CCOCC1", "NS(=O)(=O)N1CCc2ccccc2C1", "Nc1ccc(cc1)S(=O)(=O)n1cccn1", "CCS(=O)(=O)n1ccc2ccccc21"),
    "cyclopentanaphthalenes": ("OCCC1CCC2C1CCC1CC(O)CCC12", "OCC1CCC2CC3CC(O)CCC3CC12", "NCc1ccc2c(ccc3c2CCC3)c1"),
    "mandelanilides-and-benzimidazolethiones": ("CCC(=O)NC(C(=O)Nc1ccccc1)c1ccccc1", "OC(C(=O)Nc1ccccc1)C1CCC1",
                                                "CNC(=O)c1ccc2[nH]c(=S)[nH]c2c1"),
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
