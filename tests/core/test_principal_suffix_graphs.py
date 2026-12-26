"""Round trips of names whose principal group must stay a suffix.

The structures were drawn for these tests. Each family puts one kind of
senior group where a writer could lose it: on a ring with a raised bonding
number, on ring nitrogen, on a chain with four or more heterounits, or beside
a thiocarbonic ester or a configured imine.
"""

import pytest

RINGS = ("c1ccc2c(c1)S(=O)(=O)NCN2", "c1ccc2c(c1)S(=O)(=O)CC2", "C1CCS(=O)(=O)CC1", "c1cnc2ccccc2c1",
         "C1Cc2ccccc2O1", "C1CC12CCCC2", "c1cnccn1", "C1CC2CCC1C2")
ON_CARBON = ("CNC(=O)", "CCN(C)C(=O)", "NC(N)=NC(=O)", "NS(=O)(=O)", "CC(C)N(CCO)S(=O)(=O)", "OS(=O)(=O)",
             "C[C@H](CC)NC(=O)")
RING_NITROGEN = ("N1c2ccccc2C=Cc2ccccc12", "N1CCc2ccccc21", "N1c2ccccc2Sc2ccccc12", "N1CCC2(CC1)OCCO2",
                 "N1c2ccccc2CCc2cc(Cl)ccc12", "N1CC2CCC1C2")
ON_NITROGEN = ("NC(=O)", "CNC(=O)", "CC(C)N(C)C(=O)")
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
}


@pytest.mark.parametrize("ring", RINGS)
def test_suffix_on_ring_carbon_round_trips(naming, assert_graphs, ring):
    structures = tuple(group + ring for group in ON_CARBON)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("ring", RING_NITROGEN)
def test_carboxamide_on_ring_nitrogen_round_trips(naming, assert_graphs, ring):
    structures = tuple(group + ring for group in ON_NITROGEN)
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.parametrize("structures", FAMILIES.values(), ids=FAMILIES)
def test_senior_group_round_trips(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
