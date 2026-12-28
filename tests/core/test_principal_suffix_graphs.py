"""Round trips of names whose principal group must stay a suffix.

The structures were drawn for these tests. Each family puts one kind of
senior group where a writer could lose it: on a ring with a raised bonding
number, on ring nitrogen, on a chain with four or more heterounits, beside a
thiocarbonic ester or a configured imine, or beside a nitro, azido or nitrooxy
group. Azole arms, whose indicated hydrogen is cited, are drawn on such chains.
"""

import re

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
    "large-rings-in-fused-systems": (
        "CCN1CC(=O)Nc2ccccc2C(=O)Nc2ccccc2C(=O)O[C@H](Cc2ccccc2)C1=O", "CCC1CCCC(O)C(C)C(=O)C2=CC3C(C=CC4CC(O)CC43)C2CC(=O)O1",
        "C[C@@H]1CC(=O)O[C@H](C)Cc2cc(O)cc(O)c2C(=O)O[C@H](C)CC(=O)O[C@H](C)Cc2cc(O)cc(O)c2C(=O)O1",
        "C[C@@H]1CC(=O)O[C@@H](C)CC(=O)O[C@H](C)Cc2cc(O)cc(O)c2C(=O)O[C@H](C)CC(=O)O[C@H](C)Cc2cc(O)cc(O)c2C(=O)O[C@@H](C)CC(=O)O1",
        "CC1/C=C(\\C)C2C=CC3C(O)C(C)CC(C)C3C2(C)C(O)=C2C(=O)OC3(CC(CC)C=CC3/C=C(\\C)C1O)C2=O"),
    "senior-parent-components-of-fused-systems": (
        "CC1(C)CCc2c(O)cc3c(c2O1)CN(c1ccccc1)C3=O", "CC(C)=CCC[C@]1(C)Oc2c(c(O)cc3c2CN(c2ccccc2)C3=O)C[C@@H]1O",
        "COc1cc2c(cc1O)C1Cc3ccc(OC)c(O)c3C[N+]1(C)CC2", "C1CN2Cc3ccccc3CC2c2ccccc21", "O=C1c2ccccc2CC2c3ccccc3CCN12",
        "C[N+]12CCCCC1Cc1ccccc1C2", "C[n+]1cc2c3c(ccc2c2ccc4cc5c(cc4c21)OCO5)OCO3"),
    "one-indicated-hydrogen-beside-several-suffixes": (
        "OC12CCCCC1(O)C(O)CC1(O)CCCC12", "OC12CCCCC1=CCC1CCCC21O", "OC1CCC2(O)C(CCC3(O)CCCCC32)C1", "O=C1CCC2(O)CCCCC2(O)C1",
        "CC(C)C1CCC2C3=CC(O)C4(O)CC(O)CCC4(C)C3(O)CCC21C"),
    "hydrogen-in-ring-arms": (
        "OCCN1CCN(CCCN2c3ccccc3Sc3ccc(Cl)cc32)CC1", "OCCN1CCN(CCn2c3ccccc3c3ccc(Cl)cc32)CC1",
        "COC(=O)NCCc1cccc(=O)o1", "O=c1ccc(C2CCCCC2C=O)co1", "CCOC(=O)COCc1cc(=O)c(O)co1",
        "CCOP(=S)(OCC)Oc1ccc(=O)n(C)n1", "O=C1CCc2ccccc2N1COC(C)=O", "O=C1C(CCOC(C)=O)=C(O)C(=O)c2ccccc12",
        "CC(=O)OCCn1c(=O)c2ccccc2n(C)c1=O", "OCCN1CCN(CCN2CCc3sccc3C2)CC1", "OCCN1CCN(CCC2=Cc3ccccc3C2)CC1",
        "CC(=O)OC1CCN2CCc3ccccc3C2C1", "OCCN1CCN(C[C@H]2Oc3ccccc3C=C2)CC1",
        "OC(=O)CNS(=O)(=O)N1CCc2ccccc2C1", "OC(=O)CNC(=O)N1c2ccccc2Sc2ccccc21", "OC(=O)CNC(=O)n1ccccc1=O"),
    "low-locant-for-free-valence": (
        "O=C(O)CSc1nnc(C)s1", "O=C(O)CSc1nnc(C)n1C", "O=C(O)CCSc1nnc(C)s1", "O=C(O)CSc1nnc(C)o1",
        "O=C1OC(CNC(C)=O)CC=CCCCCCCC=C1", "O=C1OC(CNC(C)=O)C/C=C/CCCCCC/C=C/1"),
    "ring-heterones-beside-lower-groups": (
        "Nc1ncnc2n(cnc12)[C@@H]1O[C@@H]2COP(O)(=O)O[C@H]2[C@H]1O", "Nc1nc2n(cnc2c(=O)[nH]1)C1OC2COP(O)(=O)OC2C1O",
        "O=P1(O)OCC2OC(n3cnc4ccccc43)CC2O1", "CP1(=O)OCC(n2cnc3c(O)ncnc32)CO1", "OP1(=O)OCC2CCCCC2O1",
        "COP1(=O)OCC2OCCC2O1", "CC(=O)CN1CCCCS1(=O)=O", "OCCN1CCCCS1(=O)=O", "O=S1(=O)CCCN1c1ccc(O)cc1",
        "Cc1cc(=O)[nH]s(=O)(=O)o1", "OCCN1CCN(CCCN2c3ccccc3S(=O)c3ccc(Cl)cc32)CC1"),
    "isothiocyanates-beside-suffixes": (
        "OCC1CCCC(N=C=S)C1", "OCc1ccc(N=C=S)cc1", "OCC1CCCC(N=C=O)C1", "S=C=NCCc1ccccc1", "O=C=NCC1CCC(CO)CC1"),
    "bridged-arms": (
        "CC(=O)OCC1CN2CCC1CC2", "CC(=O)OCC1CC2CCC1C2", "CC(=O)OC[C@H]1C[C@@H]2CC[C@H]1C2", "OC(=O)CCN=C1CN2CCC1CC2",
        "OC(=O)c1ccc(CC2CN3CCC2CC3)cc1"),
    "sulfur-on-ring-nitrogen": (
        "O=S(n1ccnc1)n1cccc1", "O=S(c1ccccc1)n1ccnc1", "c1ccc2c(c1)CCN2SC1COc2ccccc2O1",
        "ClC(Cl)(Cl)SN1C(=O)C2CC=CCC2C1=O"),
    "multiplied-noncarbon-esters": (
        "CCOP(=O)(OCC)CP(=O)(OCC)OCC", "CCOP(=O)(O)OCCOP(=O)(O)OCC", "CP(=O)(OC)OCCOP(C)(=O)OC",
        "CCOP(=S)(OCC)SCSP(=S)(OCC)OCC", "CCOP(=O)(OCC)O[C@H]1COCC[C@@H]1OP(=O)(OCC)OCC",
        "CCOP(=O)(OCC)OCC(COP(=O)(OCC)OCC)OP(=O)(OCC)OCC",
        "CCOP(OCC)OCCOP(OCC)OCC",
        "CCOP(=O)(OCC)C(Cl)P(=O)(OCC)OCC", "CCOP(=O)(OCC)C(C)(O)P(=O)(OCC)OCC", "CCOP(=O)(OCC)CN(C)CP(=O)(OCC)OCC",
        "CNP(=O)(OC)OCCOP(=O)(NC)OC"),
    "ring-nitrogen-phosphonic-acids": (
        "CCOP(=O)(OCC)N1CCCCC1", "O=P(O)(O)N1CCCCC1", "CCOP(=O)(SCC)N1CCSC1=O", "O=P(Cl)(OCC)N1CCCCC1",
        "O=P(N1CCOCC1)(N1CCOCC1)OCC", "CCOP(=S)(OCC)n1cccc1", "CCOP(OCC)N1CCCC1",
        "CCOP(=O)(OCC)N1CCN(P(=O)(OCC)OCC)CC1", "COP(=O)(NC(C)=O)SC", "CC(=O)NP(=O)(O)O"),
    "multiplied-carbonic-esters": (
        "COC(=O)OCCOC(=O)OC", "CCOC(=O)Oc1ccc(OC(=O)OCC)cc1", "CN(C)C(=S)SCCSC(=S)N(C)C",
        "NC(=O)OCCOCCOC(N)=O", "COC(=O)OCC(COC(=O)OC)OC(=O)OC", "NC(=N)SCc1ccc(CSC(N)=N)cc1",
        "CC(C)OC(=O)OCOP(C)(=O)OCOC(=O)OC(C)C",
        "CC(=O)OC(OC(C)=O)OC(C)=O", "CC(=O)OC(OC(C)=O)(OC(C)=O)c1ccccc1", "CC(=O)OC(OC(C)=O)c1ccc(Cl)cc1"),
    "esters-on-ring-nitrogen": (
        "O=C1CCC(=O)N1OC(=O)ON1C(=O)CCC1=O", "O=C(OCC1c2ccccc2-c2ccccc21)ON1C(=O)CCC1=O", "CC(C)(C)OC(=O)On1nnc2ccccc21",
        "CCOP(=O)(OCC)ON1C(=O)CCC1=O", "O=P(O)(O)ON1CCCCC1", "CS(=O)(=O)ON1C(=O)CCC1=O",
        "O=S(=O)(ON1C(=O)c2ccccc2C1=O)c1ccccc1"),
    "acids-joined-through-phosphorus": (
        "CC(C)OC(=O)OCOP(=O)(COC(C)Cn1cnc2c(N)ncnc21)OCOC(=O)OC(C)C",
        "CC(C)(C)C(=O)OCOP(=O)(COCCn1cnc2c(N)ncnc21)OCOC(=O)C(C)(C)C"),
    "ring-before-chain-of-one-class": (
        "O=CCC1CCC2C1(C)CCC1C2CCC2=CC(C=O)CCC21C",
        "CC(=O)C1CCC2C1(C)CCC1C2CCC2=CC(=O)CCC21C", "O=C1C=C2CCC3C4CCCC4(C(=O)CO)CCC3C2(C)CC1",
        "CC(=O)C12OCOC1CC1C2CCC2=CC(=O)CCC12", "OCC1CCC2C1(C)CCC1C2CCC2=CC(O)CCC21C",
        "OC(=O)CC1CCC2C1(C)CCC1C2CCC2=CC(C(=O)O)CCC21C", "NC(=O)CC1CCC2C1(C)CCC1C2CCC2=CC(C(=O)N)CCC21C",
        "N#CCC1CCC2C1(C)CCC1C2CCC2=CC(C#N)CCC21C", "O=P(O)(O)OCC1OC(n2cccc2)CC1OP(=O)(O)O",
        "O=P(O)(O)OCC1CC(Cl)CC1OP(=O)(O)O"),
    "ylidenes-on-conjugated-rings": (
        "CC1=C(CC(=O)O)c2ccccc2/C1=C\\c1ccccc1", "CC1=C(CC(=O)O)c2ccccc2/C1=C/c1ccccc1", "CC1=C(C)c2ccccc2/C1=C\\c1ccccc1",
        "CC1=C(CC(=O)O)c2cc(F)ccc2/C1=C\\c1ccc(S(C)=O)cc1", "OC(=O)CC1=C(C)/C(=C/C)c2ccccc21",
        "OC(=O)CCc1ccc2c(c1)/C(=C/C)C=C2"),
    "carbamic-esters-of-oximes": (
        "CNC(=O)ON=CC", "CC(C)(SC)C=NOC(=O)NC", "CCN(C)C(=O)ON=C(C)C", "CN(C)SN(C)C(=O)ON=CC"),
    "esters-on-separate-parents": (
        "CC(=O)OC[C@H]1OC[C@@H](O)[C@H]2OC(=O)C(=C)[C@H]12", "CC(=O)OCC1CC2(OC(=O)CC)CCC1O2",
        "[H][C@@]12C[C@H](C)[C@](OC(=O)CC)(C(=O)COC(=O)CC)[C@@]1(C)C[C@H](O)[C@@]1(Cl)[C@@]2([H])CCC2=CC(=O)C=C[C@@]21C"),
    "imidic-esters": (
        "CSC(C)=NOC(=O)NC", "CSC(C(=O)N(C)C)=NOC(=O)NC", "CS/C(C(=O)N(C)C)=N\\OC(=O)NC", "CCOC(C)=NOC(=O)OC",
        "CC(=O)ON=C(SC)c1ccccc1", "CNC(=O)OCCN=C(C)OC", "C/C(SC)=N\\OC", "CO/N=C(/SC)c1ccccc1",
        "C[C@H](O)/C(OC)=N\\OC", "C/C=C/C(SC)=N/OC", "COC(C(=O)N)=NC",
        "NCC(=NOC)OC", "COCC(=NC)OC", "NC(c1ccccc1)C(=NC)OC", "CSC(=O)C(=O)N(C)C", "COOC(=O)C(N)=O"),
    "acyloxyimino-prefixes": (
        "CCC(=NOC(=O)NC)C(=O)OC", "CSC(=NOC(=O)NC)C(=O)O", "CC/C(=N\\OC(=O)C)C(=O)O", "CC(=O)ON=C1CCCC(C(=O)O)C1",
        "O=C(O)c1ccc(C=NOC(=O)c2ccccc2)cc1", "CC(=O)ON=C(C)CCC(C)=O"),
    "multiplied-nitrogen-esters": (
        "CSC(C)=NOC(=O)NSNC(=O)ON=C(C)SC", "CS/C(C)=N/OC(=O)N(C)SN(C)C(=O)O/N=C(\\C)SC", "COC(C)=NCCN=C(C)OC",
        "CCCCOC(=O)N(C)SN(C)C(=O)Oc1cccc2c1OC(C)(C)C2", "CCOC(=O)Nc1ccc(NC(=O)OC)cc1", "COC(=O)NCC(C)NC(=O)OC",
        "COC(=O)NCC(C)NC(=O)OCC"),
    "polyol-carbamates-phosphates-sulfonates": (
        "CNC(=O)OCCOC(=O)NC", "NC(=O)OCC(C)(CCC)COC(N)=O", "O=P(O)(O)OC[C@@H](O)[C@H](O)COP(=O)(O)O",
        "O=P(O)(O)O[C@H]1CCCC[C@@H]1OP(=O)(O)O", "O=P(O)(O)OC[C@H]1OC[C@H](O)[C@@H]1OP(=O)(O)O",
        "O=S(=O)(O)O[C@H]1CCCC[C@@H]1OS(=O)(=O)O", "C[C@@H](OS(C)(=O)=O)[C@@H](C)OS(C)(=O)=O",
        "Cc1ccc(S(=O)(=O)OCCOS(=O)(=O)c2ccc(C)cc2)cc1"),
    "zwitterions-of-ring-acids": ("CC(=O)NC1C(=O)N2C(C(=O)[O-])=C(C[n+]3ccccc3)CSC12",
                                  "O=C([O-])c1cccc(C[n+]2ccccc2)c1", "CCC(=O)NC1C(=O)N2C(C(=O)[O-])=C(C[N+]3(C)CCCC3)CSC12"),
    "acyl-chains-with-acid-groups": ("OC(=O)C(=O)CCCC(=O)NC1CCCC(C(=O)O)C1", "OC(=O)C(N)CCC(=O)NC1CSCC1C(=O)O",
                                     "CC(O)(CC(=O)O)CC(=O)NC1CCC(C(=O)O)C1", "CCC(=O)C(=O)OC1CCCCC1C(=O)O"),
    "linked-ring-sulfones": ("O=S1(=O)CCN(CN2CCS(=O)(=O)NC2)CN1", "O=S1(=O)CN(CN2CNCS(=O)(=O)C2)CNC1",
                             "O=S1(=O)CCN(CCN2CCS(=O)(=O)CC2)CC1", "O=S1(=O)CCC(OC2CCS(=O)(=O)C2)C1"),
    "sulfonyl-between-ring-nitrogens": ("Cc1cn(S(=O)(=O)n2cncn2)c2ccccc12", "O=S(=O)(n1cncn1)n1cncn1",
                                        "CC(=O)c1ccn(S(=O)(=O)n2cncn2)c1", "O=S(=O)(N1CCC(N)CC1)N1CCOCC1",
                                        "OC(=O)c1cn(S(=O)(=O)n2cncn2)c2ccccc12"),
    "hydrazinylidene-prefixes": ("O=[N+]([O-])N1CCNC1=NN=Cc1ccccc1", "CC(=NNC(N)=S)c1ccc(C(=O)O)cc1",
                                 "CNC(=S)NN=C1CCCC(C(=O)O)C1", "OC(=O)C1CC/C(=N\\N=C/c2ccccc2)CC1"),
    "branched-ylidene-chains": ("CC(=CC(C)=Cc1ccc([N+](=O)[O-])cc1)C=C1CCOC1", "CC(=CC(=O)N)C=C1CCCC1C(=O)O",
                                "C/C(=C\\C(C)=C\\c1ccc([N+](=O)[O-])cc1)/C=C1/CCOC1"),
    "heteroaryl-ketones-and-aroyl": ("O=C(c1cc(C)co1)c1cc(C)cs1", "O=C(c1cc(C)cs1)c1cc(C)cs1",
                                     "O=C1CCCC(=O)C1C(=O)c1ccc(S(C)(=O)=O)cc1"),
    "isocyanates-beside-ethers-and-sulfides": ("CSCCCCCCN=C=S", "COCCCN=C=S", "OCCCN=C=O", "COc1ccc(N=C=O)cc1"),
    "isoindoline-arms": ("O=C(Cn1cnc(C#N)n1)N1Cc2ccc(-c3cccnc3)cc2C1", "O=C(Cn1cnc(C#N)n1)N1CCc2ccc(-c3cccnc3)cc21"),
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
    "configured-exocyclic-double-bonds": (
        "OC(=O)CCC/C=C1/CC2CCCC2O1", "CC/C(NC)=C1\\C(=O)Nc2ccc(C(C)=O)cc21", "O[C@H]1CCC(=C)/C(=C\\C=C2/CCCCC2C)C1",
        "CC/C(NN(C)C)=C1\\C(=O)Nc2ccccc21"),
    "bridgehead-nitrogen": ("O[C@@H]1CN2CCC1CC2", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccccc12"),
    "polycycles-named-by-von-baeyer": (
        "OC1CC2CC3CCC2(C1)C1CCCC31", "N#CC1CC2CC3CCC2(C1)C1CCCC31"),
    "senior-esters-beside-junior-groups": (
        "O=C1CCCC1OC(=O)OCC", "CC(=O)NCCOS(C)(=O)=O", "NC(=O)C1CCCN1OS(=O)(=O)O",
        "CCCCN(CCCC)SN(C)C(=O)OC1CCCC1"),
    "carboxylic-beside-boronic-acids": ("OC(=O)C1CNCC1CB(O)O", "OC(=O)CCCB(O)O", "OB(O)c1cccc(c1)C(=O)O"),
    "amides-on-n-amino-heterocycles": ("O=C(NN1CCS(=O)(=O)CC1)c1ccccc1", "Cc1c(C(=O)NN2CCS(=O)(=O)CC2)nn(-c2ccccc2)c1-c1ccccc1",
                                       "O=C(NN1CCCCC1)c1cc[nH]n1"),
    "benzopyran-and-benzofuran-arms": ("CCC(=O)NC1CCOc2ccccc21", "CNC(=O)Oc1cccc2c1OC(C)(C)C2", "OC(=O)CCc1ccc2c(c1)CCCO2",
                                       "CC(O)Cn1c2ccccc2c2ccccc21", "O=C1CCCCN1Nc1ccccc1"),
    "carboxyalkanoylamino-arms": ("OC(=O)C(N)CCCC(=O)NC1CSCC1C(=O)O", "OC(=O)[C@@H](N)CCC(=O)NC(CS)C(=O)NCC(=O)O"),
    "ylidene-chains-of-two-and-three-carbons": (
        "O[C@H]1COC(=O)/C1=C/C[C@H]1C(=C)CC[C@H]2C1(C)CCCC2", "O=C1OCC/C1=C/C[C@H]1C(=C)CC[C@H]2C1CCCC2",
        "O=C1CNC(=O)N1N=CC=Cc1ccc([N+](=O)[O-])o1"),
    "configured-carbon-nitrogen-double-bonds": (
        "O=C1CNC(=O)N1/N=C/C=C/c1ccc([N+](=O)[O-])o1", "O=C1CNC(=O)N1/N=C(C)/C=C/c1ccccc1", "O=C1CNC(=O)N1/N=C/[C@H](C)Cl",
        "O=C1CNC(=O)N1/N=C/C(C)Cl", "OC(=O)CN/N=C/C=C/C", "CC(=O)N/N=C/C(C)Cl"),
    "enehydrazides": ("CC=CC(=O)NNc1cnccn1", "O=C(/C=C\\CCC)NN(C)c1ccccc1", "CC(C)=CC(=O)NNC", "C#CCC(=O)NNC1CCC1"),
    "hydrazinylidene-and-hydrazinecarbonyl-arms": (
        "OC(=O)c1ccccc1/C=N/Nc1nccs1", "CN(C)N=C1CCCC(C(=O)O)C1", "NNC(=O)c1ccc(C(=O)O)cc1", "CNNC(=O)c1ccc(C(=O)O)cc1",
        "CC=NN=C1NCC(C)CN1", "CCC(C)=NN=C1CCC(C(=O)O)CC1"),
    "acids-beside-ring-thiones": ("OC(=O)c1ccc(=S)[nH]c1", "OC(=O)c1cc(=S)[nH]c(=S)[nH]1", "OC(=O)CCn1c(=S)sc2ccccc21",
                                  "OC(=O)CN1C(=O)/C(=C/c2ccco2)SC1=S"),
    "cyclic-amidine-amines": ("CCNC1=NCCO1", "CCCNC1=NCCS1", "CN(C)C1=NCCCN1C", "CC1=NC(NC2CCCC2)=NC1",
                              "CCNC1=Nc2ccccc2NC12CCNCC2", "CNc1ccc(NC2=NCCS2)cc1", "c1ccc(Nc2ncnc3ccc(NC4=NCCO4)cc23)cc1"),
    "ylidenecyanamides": ("N#CN=C1CCCC1", "N#C/N=C1\\SCCN1Cc1ccncc1", "N#CN=C(SCC)SCC", "N#CN=C1CCCC(=O)C1", "N#CN=C(C)CCO"),
    "imines-beside-ring-suffixes": ("CC(C)N=C1CCC(C#N)CC1", "OCCN=C1CCCC(C#N)C1", "N#CN=C1CCCC(C#N)C1"),
    "sulfonyl-azoles-beside-suffixes": (
        "CCN(CC)S(=O)(=O)c1ncn(S(C)(=O)=O)n1", "OS(=O)(=O)c1cnn(S(=O)(=O)CC)c1", "OCCc1ccn(S(=O)(=O)c2ccccc2)c1",
        "CN(C)S(=O)(=O)n1cnc(S(=O)(=O)N2CCCC2)n1", "NS(=O)(=O)c1ccc(S(=O)(=O)n2cccc2)cc1"),
    "oxo-and-hydro-fused-arms": (
        "O=c1cc(-c2ccccc2)oc2cc(OCCC(=O)O)ccc12", "OC(=O)CCc1ccc2c(c1)C(=O)c1ccccc1C2=O", "OC(=O)CCc1cc(Cl)cc2c1-c1ccccc1C2",
        "OC(=O)CCC=C1c2ccccc2Sc2ccc(Cl)cc21"),
    "ring-alcohols-beside-branched-chains": (
        "CC[C@@H](O)CC/C=C(C)/CCc1cc(O)ccc1", "O[C@@H](CC/C=C(C)/CCc1cc(O)ccc1)CC1CCCCC1"),
    "esters-placed-on-condensed-acids": (
        "CCCOP(=O)(O)OP(=O)(O)OCC", "CCCOP(=O)(OCC)OP(=O)(O)O", "CCOP(=O)(O)OP(=O)(O)OCC", "CCOP(=O)(OCC)OP(=O)(O)O",
        "CCOP(=O)(OCC)OP(=O)(O)OCC", "CCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "CC(C)=CCOP(=O)(O)OP(=O)(O)OC[C@H](O)CO",
        "CCOP(=O)(O)NP(=O)(O)OC"),
    "repeated-azoles": ("O=C(O)C(n1cccn1)n1cccn1", "S=C(n1cccc1)n1cccc1", "OC(c1c[nH]cn1)c1c[nH]cn1"),
    "acylimino-groups-beside-ring-acids": (
        "CCOP(=O)(N=C1Nc2cccc(C(=O)O)c2N1)OCC", "CP(C)(=O)N=C1Nc2cccc(C(=O)OC)c2N1", "CCOP(=O)(N=C1CC(C(=O)OC)CCC1)OCC",
        "COP(=S)(CCl)N=C1CCCC(C(=O)O)C1", "O=S(c1ccccc1)N=C1CCCC(C(=O)O)C1"),
    "ring-acids-beside-chain-acids": (
        "CC1OC2(C)CC(=O)C3CCOC2(O3)C1C(=O)OC", "COC(=O)C12C(O)=C(C)C(=O)C1(C)C(C)=CC1C2(C)CCC2C1(C)CCC(=O)C2(C)C"),
    "ring-amine-oxides": ("[O-][N+]12CCCC1CCC2", "OC(=O)c1cc[n+]([O-])c(C)c1", "CCOC(=O)c1c[n+]([O-])ccc1Cl",
                          "CC[N+]1([O-])CCN(C)CC1", "C1CC[N+]2([O-])CCCC1C2", "NC(=O)c1cc[n+]([O-])cc1",
                          "O=C1CC[N+](C)([O-])CC1", "CC1=[N+]([O-])CCC1C(=O)O",
                          "NC(=O)c1c[n+]([O-])c2ccccc2[n+]1[O-]", "C1C[N+]2([O-])CC[N+]1([O-])CC2"),
    "ylidene-sulfamic-acids-and-sulfates": (
        "CCC(C)=NS(=O)(=O)O", "CCC(SC)=NOS(=O)(=O)O", "C1CCCC1=NOS(=O)(=O)CC", "OC(=O)CC(C)=NOS(=O)(=O)O",
        "C=CC/C(S[C@@H]1OCC[C@H](O)[C@H]1O)=N/OS(=O)(=O)O"),
    "acyloxy-prefixes-of-alkenoic-acids": ("CC=CC(=O)OCC1CCCC1C(=O)O", "CC(CO)C(=O)Oc1ccc(C(=O)O)cc1",
                                           "O=C(CC1CC1)OCCC(=O)O"),
    "configured-ylidene-diones": ("C[C@H](Cl)/C(O)=C1/C(=O)NCC1=O", "CC[C@@H](F)/C(C)=C1/C(=O)OCC1=O"),
    "diazo-esters": ("[N-]=[N+]=CC(=O)CNC(=O)CNC(=O)OCC", "[N-]=[N+]=CC(=O)[C@H](C)NC(=O)OCc1ccccc1"),
    "configured-links-of-ureas-and-guanidines": (
        "NC(=O)NC1C(O)C(C)C(O)C(NC(=O)N)C1O", "NC(=O)N[C@H]1CC[C@@H](NC(=O)N)[C@@H](C)C1",
        "NC(=N)NC[C@@H](O)CCCNC(=N)N", "NC(=N)N[C@@H]1C[C@H](NC(=N)N)[C@@H](OC2CCCO2)[C@H](O)C1",
        "NC(=N)Nc1ccc(NC(=N)N)cc1C=O"),
    "linked-amidines": ("CC(=N)NCC(O)CCNC(C)=N", "CCC(=N)NCC(=O)CNC(=N)CC", "c1ccccc1C(=N)NCCCNC(=N)c1ccccc1"),
    "bridged-ring-imines": ("O=C1NCCCCCCC2=NC1CO2", "O=C1CC2=NC(CCCC1)CS2", "OC(=O)C1CCCC2=NC(CO2)CC1",
                            "OCCC1CCCC2=NC(CS2)CC1", "OC(=O)CCC1=CC2=CC3=NC(=CC4=NC(=CC5=NC(=CC1=N2)C=C5)C=C4)C=C3"),
    "macrocyclic-dilactones": ("C12C3=CCN1CCC2OC(=O)CCC1OC1C(=O)OC3", "C12C3=CCN1CCC2OC(=O)CCC1OC1CC(=O)OC3"),
    "groups-on-fused-systems": (
        "CC(=O)OC1CCC23CC2CCCC3C1", "O=C(OC1CCC23CC2CCCC3C1)c1ccccc1", "OC(=O)CC1CCC23CC2CCCC3C1",
        "NC(=O)OCC1CCC23CC2CCCC3C1", "COC(=O)C1CCC23OC2CCCC3C1", "O=C(NC1CCC23CC2CCCC3C1)Nc1ccccc1",
        "CC(=O)OC1CCC2CCC3CCCCC34OC4C2C1"),
    "three-rings-at-one-atom": (
        "OC1CC2CC3CCCC34CCCCC4C2C1", "OC1CC2CCC3CC34CC4C2C1", "OC1CCC2CC3OC34CCCCC4C2C1",
        "COC1=CC23CCCN2CCc2cc4OCOc4cc2C3C1OC(C)=O", "O=C1CC23CCCN2CC=NC3C1", "C1CC23CCCN2CCc2ccccc2C3C1"),
    "rings-around-a-heptagon": ("Oc1ccc2c(c1)Cc1ccccc1-c1ccccc1-2", "Oc1ccc2c(c1)Oc1ccccc1-c1ccccc1-2",
                                "c1ccc2c(c1)Cc1ccccc1C1CCCC21"),
    "sulfonyl-between-rings": ("O=S(=O)(c1cccc2cnccc12)N1CCNCC1", "O=S(=O)(c1cccc2ncccc12)N1CCCCC1",
                               "O=S(=O)(c1ccc2occc2c1)N1CCCCC1", "O=S(=O)(c1cccnc1)N1CCNCC1"),
    "spiro-on-bridged-fused-systems": ("C1CC2OC1C1CCCC3(CCCC3)C21", "C1CC2CC1C1CC3(CCCC3)CCC21"),
    "configured-purine-arms": (
        "CCC(=O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)C[C@@H]1O",
        "CC[S+](CCC(=O)[O-])C[C@@H]1CC[C@H](n2cnc3c(N)ncnc32)O1",
        "C[C@H](Cn1cnc2c(N)ncnc21)OP(=O)(O)OC(C)=O"),
    "configured-esters-of-polyols": (
        "CCC(=O)O[C@@H]1CCC[C@H]1OC(=O)CC", "CC(=O)O[C@H]1CC2OC(=O)CC2[C@H](OC(C)=O)CCCCCC1",
        "O=P(O)(O)O[C@H]1CCC[C@@H]1OP(=O)(O)O", "O=P(O)(O)OC[C@@H](O)[C@H](O)COP(=O)(O)O",
        "COC(=O)C[C@@H]1CCC[C@H]1OC(=O)/C(C)=C/C"),
    "configured-unlike-ester-groups": (
        "CCOC(=O)C1=C(C)NC(C)=C(C(=O)OC)[C@@H]1c1ccccc1", "CCOC(=O)[C@H](CCC(=O)OC)c1ccccc1",
        "C[Si](C)(C)OC(=O)/C=C/c1ccco1", "CCNP(=S)(OCC)O/C(C)=C/C(=O)OCC"),
    "configured-multiplied-parents": (
        "C[C@@H]1[C@H](C)[C@@H](c2ccc(N)cc2)O[C@@H]1c1ccc(N)cc1", "C[C@H](Cc1ccc(O)cc1)[C@H](C)Cc1ccc(O)cc1",
        "O=C(O)c1ccc(O[C@H]2CC[C@@H](Oc3ccc(C(=O)O)cc3)[C@@H]2C)cc1",
        "Oc1ccc([C@@H]2OC[C@@H]3[C@H]2CO[C@H]3c2ccc(O)cc2)cc1"),
    "configured-diazenyl": (
        "OS(=O)(=O)c1cccc(/N=N/c2ccccc2)c1", "Nc1ccc(/N=N/c2ccccc2)c(N)n1", "CC[C@@H](C)c1ccc(/N=N/c2ccccc2)cc1",
        "OS(=O)(=O)c1ccc(/N=N/c2ccc(/N=N/c3ccccc3)cc2)cc1"),
    "configured-ylidenes": (
        "OC(=O)CC1=C(C)/C(=C/c2ccccc2)c2ccc(F)cc21", "OC(=O)c1ccc(CO/N=C(/C2CC2)c2ccccc2)cc1",
        "C[N+]1=C(/C=C/C=C2/N(CCCS(=O)(=O)[O-])c3ccccc3C2(C)C)C(C)(C)c2ccccc21"),
    "configured-ring-acyls": (
        "OC(=O)Cc1ccccc1OC(=O)[C@H]1CC[C@H](C)CC1", "OC(=O)Cc1ccccc1NC(=O)[C@H]1CC[C@H](CN)CC1"),
    "configured-chains-on-oxygen": (
        "OC(=O)c1ccccc1OC[C@@H](CO)C", "OC(=O)c1ccccc1OC[C@@H](O)CNC(C)C", "OC(=O)c1ccccc1OC[C@@H](C)C(=O)O"),
    "steroids-with-oxo-groups": (
        "O=C1C=C[C@]2(C)C(=C1)CC[C@@H]1[C@@H]2CC[C@]2(C)[C@@H](C(=O)CO)CC[C@@H]12",
        "C[C@H](CCC(=O)O)[C@H]1CC[C@H]2[C@@H]3CC[C@@H]4C[C@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"),
    "onium-arms-beside-carboxylates": (
        "O=C([O-])C1=C(C[n+]2ccc(C(N)=O)cc2)CSC2C(NC(=O)C)C(=O)N12",
        "O=C([O-])C1=C(C[n+]2ccccc2)CS[C@@H]2[C@H](NC(=O)C)C(=O)N12", "C[n+]1ccccc1C(=O)[O-]"),
    "amido-prefixes-with-acid-or-amide-ends": (
        "O=C(O)CCC(=O)NC1CCC(C(=O)O)CC1", "O=C(O)CNC(=O)C1CCCC1", "O=C(CCC(=O)NC)Nc1ccccc1C(=O)O",
        "OC(=O)CNC(=O)C(C)CC(N)=O", "O=C(NC1CCCCC1C(O)=O)C(=CCC(=O)O)c1ccccc1", "NC(CCCC(=O)NC1CCCCC1C(=O)O)C(=O)O",
        "O=C(NCC(=O)O)N1CCCC1", "COC(=O)CCC(=O)NCC(=O)O", "O=CNCC(=O)O", "O=C(NCC(=O)O)C1CCCCC1"),
    "configured-amido-prefixes": (
        "C[C@H](CC(=O)O)C(=O)NC1CCC(C(=O)O)CC1", "O=C(O)CO/N=C(\\C(=O)NCC(=O)O)c1cscn1",
        "OC(=O)/C=C/C(=O)Nc1ccccc1C(=O)O", "CC(=O)N[C@@H](CCC(=O)O)C(=O)Nc1ccccc1C(=O)O"),
    "substituted-acetamido-prefixes": (
        "OC(=O)c1cccc(NC(=O)CNC(=O)C=C)c1", "CC(NC(=O)C(NC(=O)N1CCCC1)c1ccccc1)C(=O)O", "O=C(C(Cl)Cl)NCC(=O)O",
        "CC(NC(=O)C(NC(C)=O)C1CCCCC1)C(=O)O", "O=C(C(F)(F)F)NCC(=O)O"),
    "nitrogen-substituted-amido-prefixes": (
        "O=C(O)c1ccccc1N(C)S(=O)(=O)c1ccccc1", "OC(=O)CN(C1CC1)S(C)(=O)=O", "OC(=O)CN(C)S(=O)(=O)c1ccc(C)cc1",
        "CC(=O)N(C(C)=O)CC(=O)O", "CC(=O)N(C(=O)c1ccccc1)CC(=O)O", "O=C(CS(=O)(=O)O)N(C)c1ccccc1"),
    "biphenyl-amides": ("NC(=O)CNC(=O)c1ccccc1-c1ccccc1", "O=C(O)CCNC(=O)c1ccccc1-c1ccccc1",
                        "OC(=O)c1ccc(cc1)NC(=O)c1ccc(cc1)-c1ccc(O)cc1", "O=C(O)CCN(C)C(=O)c1ccccc1-c1ccccc1"),
    "zwitterions-with-an-acid-anion": (
        "[NH3+]CC(=O)NC1CCCCC1C(=O)[O-]", "[NH3+]CC(=O)NC1=C(C(=O)[O-])CCCC1",
        "C[n+]1ccccc1CC(=O)NC1C2SCC=C(C(=O)[O-])N2C1=O", "C[n+]1cccc(CC2=C(C(=O)[O-])N3CCC3SC2)c1",
        "CON=C(C)C(=O)NC1C2SCC(C[n+]3ccccc3)=C(C(=O)[O-])N2C1=O",
        "C[C@H]([NH3+])C(=O)N[C@@H]1CCCC[C@H]1C(=O)[O-]", "[O-]C(=O)c1ccccc1NC(=O)C[n+]1ccccc1"),
    "polyacids-with-unlike-arms": (
        "O=C(O)CN(CCNCC(=O)O)CC(=O)O", "OCCN(CC(=O)O)CCN(CC(=O)O)CC(=O)O", "O=C(O)CNCCN(CCNCC(=O)O)CC(=O)O",
        "O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CCN(CC(=O)O)CC(=O)O",
        "OC(=O)CN(CC(=O)O)Cc1cc2c(cc1O)Oc1cc(O)c(CN(CC(=O)O)CC(=O)O)cc1C2"),
    "linked-anilines-and-lactams": (
        "Nc1ccc(C(=C2CCCCC2)c2ccc(N)cc2)cc1", "Nc1ccc(C(=C2C=CC(=N)C=C2)c2ccc(N)cc2)cc1",
        "Nc1ccc(C(c2ccc(N)cc2)c2ccccc2)cc1", "C(c1ccc(Nc2ccccc2)cc1)c1ccc(Nc2ccccc2)cc1",
        "Nc1ccc(cc1)C1(c2ccccc2-c2ccccc12)c1ccc(N)cc1", "CC(CN1CC(=O)NC(=O)C1)N1CC(=O)NC(=O)C1",
        "CN(C)Cc1ccc(CN(C)C)cc1", "O=C1CCCN1CCN1CCCC1=O"),
    "azo-links-beside-suffixes": (
        "Nc1ccc(cc1)N=Nc1cccc(c1)N=Nc1ccc(N)cc1", "Nc1ccc(N=Nc2cccc(N=Nc3ccc(N)cc3N)c2)c(N)c1",
        "O=C(O)CCNC(=O)c1ccc(/N=N/c2ccccc2)cc1", "O=C(O)CCNC(=O)c1ccc(/N=N/c2ccc(O)c(C(=O)O)c2)cc1"),
    "disulfanediyl-links": ("Cc1occc1SSc1ccoc1C", "Cc1ccc(cc1)SSc1ccc(C)cc1", "C1CCC(CC1)SSC1CCCCC1"),
    "isocyanates-beside-suffixes": ("OCCN=C=S", "OCCCN=C=O", "NCCN=C=S", "CC(=O)CN=C=S", "S=C=NCC1CCCO1"),
    "organylsulfonimidoyl-prefixes": ("CS(=N)(=O)CCC(=O)O", "CCS(=N)(=O)c1ccc(cc1)C(=O)O", "CS(=NC)(=O)CCC(=O)O"),
    "sulfonyl-links-of-heterocycles": ("CC1CNCCN1S(=O)(=O)c1cccc2cnccc12", "C1CNCCN1S(=O)(=O)c1cccc2cnccc12",
                                       "O=S(=O)(c1ccco1)N1CCOCC1"),
    "anionic-phosphates": (
        "O=P([O-])([O-])OCCCOP(=O)([O-])[O-]", "OC(=O)CCOP(=O)([O-])[O-]", "[O-]P(=O)([O-])Oc1ccc(OP(=O)([O-])[O-])cc1",
        "Cc1c(CCOP(=O)([O-])OP(=O)([O-])[O-])sc[n+]1CC1CCCO1", "O[C@@H]1CO[C@H](COP(=O)([O-])[O-])[C@H]1O"),
    "guanidinium-cations": ("NC(=[NH2+])NCCC[C@H]([NH3+])C(=O)O", "NC(=[NH2+])NCCC", "NC(=[NH2+])NCCCO"),
    "most-principal-groups": (
        "CC(CC(O)C(CO)CO)C1CCC(O)C1", "OCC(CO)C(O)CCC1CCC2CC(O)CCC2C1"),
    "esters-on-ring-assemblies": (
        "COC(=O)C1CCN(CC1)N1CCCCC1", "COC(=O)c1ccc(nc1)-c1ccccn1", "CCOC(=O)c1cnc(nc1)-c1ncccn1",
        "O=C(OC1CCCC1)N1CCC(CC1)N1CCCCC1"),
    "equal-alkanones-on-one-ring-parent": (
        "CC(=O)c1cccc(-c2cccc(C(C)=O)c2)c1", "CC(=O)c1ccc2cc(C(C)=O)ccc2c1", "CCC(=O)c1ccc(-c2ccc(C(=O)CC)cc2)cc1",
        "CC(=O)c1cc(O)c2cc(C(C)=O)c(O)cc2c1", "CC(=O)c1ccc(-c2ccc(C(=O)CC)cc2)cc1"),
    "acids-chosen-by-substituents": (
        "OC(=O)/C=C/C(=O)OCC/C(C)=C/CCOC(=O)/C(C)=C/C(=O)O", "OC(=O)/C=C/C(=O)OCC/C=C/COC(=O)/C(C)=C/C(=O)O"),
    "long-configured-ylidenes": ("O=C1C=CC(=CC[C@@H](O)CCCCCCCCC=C)O1", "O=C1OCCC1=CCCCCCCCC[C@@H](O)CC"),
    "ylides-and-diazo-groups-beside-suffixes": (
        "NC(=O)NC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "CC(=O)NC(=O)C=P(C)(C)C", "OC(=O)C1=CC=CC(=[N+]=[N-])C1=O"),
    "fused-systems-with-four-ring-bonds-at-an-atom": (
        "CC(C)(C)C1(O)CC2OC(=O)CC23C(=O)OC2OC(=O)C(O)C213",
        "CC(C)(C)[C@]1(O)C[C@@H]2OC(=O)C[C@@]23C(=O)O[C@@H]2OC(=O)[C@H](O)[C@]213",
        "OC1C=CC(=O)C2C13OC3CC1C3CCCC3CCC12",
    ),
    # P-25.3.2.3: no regular drawing gives these systems, and the book leaves them a permitted one.
    "fused-systems-around-small-or-wide-rings": (
        "C1CCC23CCCC2CC2CCCC123", "OC1CCC23CCCC2CC2CCCC123", "CC12CCCC1CC1CCCC12C", "C1CCC23CCCCC2CC2CCCC123",
        "CC(=CCC[C@H](C)C1=CC[C@]2(C)C[C@@H]3C(C)=CC(=O)[C@@]34C(CO)=CC[C@@]124)CO",
        "[H][C@]12CCC3=C4C(=C(C(=O)OC)C[C@@]45C4=NC[C@@H](C)[C@@]4(CC[C@]51COC(C)=O)[C@@H]2O)CC3"),
    # P-52.2.4.4.1.2: a benzo heterocycle holds the ring between the two indoles.
    "large-rings-between-two-indoles": (
        "c1ccc2c(c1)c1c3c(c4c5ccccc5n5c4c1n2CC=C5)C(=O)NC3=O", "c1ccc2c(c1)c1c3c(c4c5ccccc5n5c4c1n2CCCC5)C(=O)NC3=O",
        "OC1CC2OC1n1c3ccccc3c3c4c(c5c6ccccc6n2c5c31)CNC4",
        "CCOC(=O)[C@]1(O)C[C@H]2O[C@]1(C)n1c3ccc(O)cc3c3c4c(c5c6ccccc6n2c5c31)C(=O)NC4=O",
        "C[C@@]12[C@](C[C@@H](O1)N3C4=CC=CC=C4C5=C6C(=C7C8=CC=CC=C8N2C7=C53)CNC6=O)(C(=O)OC)O"),
    # P-51.4.1: four or more heterounits between carbon atoms, with branches, make the chain the parent.
    "branched-heterochain-acids": (
        "NCCCCNCCCNC(=O)CNC(=O)C(CS)NC(=O)CCC(N)C(=O)O", "NCCCCNCCCNC(=O)CNC(=O)[C@H](CS)NC(=O)CC[C@H](N)C(=O)O",
        "CNCCCNC(=O)CCNC(=O)CCNC(=O)CC(C)C(=O)O", "CC(C)CC(NC(=O)C(N)CC(C)C)C(=O)NCCNCCNC(C)CC(=O)O",
        "CCOC(=O)C[C@H](C)C(=O)NCCNCCNCCNC",
        "COC(=O)CC(NC(C)=O)CCCNC(=O)CC(NC(C)=O)CCCNC(=O)CC(NC(C)=O)CCCNC(=O)CC(NC(C)=O)CCCNC(C)=O"),
    "configured-ring-carbanions": (
        "C[C-]1c2ccccc2N2CCC[C@]12O", "[CH-]1CC[C@H]2CCCC[C@@H]2C1", "[CH2-][C@H]1CCCCO1",
        "CN1[C@H]2[C@@H]1CN1C3=C(C(=O)C(OC)=C(C)C3=O)[C-](C)[C@]12O",
    ),
    "oxyl-radicals-of-configured-or-ring-nitrogen-parents": (
        "CC1(C)CC(N)CC(C)(C)N1[O]", "[O]N1CCC(NC)CC1", "[O]N1CCC(C[C@@H](O)C)CC1", "[O]N1CCOCC1", "CN([O])[C@H](C)CC",
        "[O]c1ccc([C@@H](O)CO)cc1", "[O]C[C@H](O)C", "[O]OC[C@H](C)O", "[O][C@@H](C)CC", "[O]CCN", "[O]c1ccc(O)cc1",
        "OCC([O])CO", "[H][C@]1([C@@H](O)CO)OC(=O)C([O-])=C1[O]", "[O-]c1ccc([C@H](F)C)c([O])c1",
        "[O]N1CCC(C(=O)[O-])CC1", "[O]N=C(C)C", "[O]/N=C(/C)CC", "[O]/N=C/c1ccccc1", "[O]N=C1CCC(O)CC1"),
    "sulfate-monoester-anions-before-acids": (
        "[O-]S(=O)(=O)OCCCCCCCC(=O)O", "[O-]S(=O)(=O)Oc1ccccc1C(=O)O", "[O-]S(=O)(=O)OCCP(=O)(O)O",
        "[O-]S(=O)(=O)OCCO[N+](=O)[O-]", "[O-]S(=O)(=O)O/N=C/c1ccccc1", "[Na+].[O-]S(=O)(=O)OCCCCCCCC(=O)O",
        "CCCCCCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCCCCCCCCCCCCCCCCC)OC1OC(COC(=O)CCCCCCCCCCCCCCCCCCCCCCCC)C(O)C(O)C1OS(=O)(=O)[O-]"),
    "rings-with-only-a-von-baeyer-name": (
        "CC(=O)OCC1OC2OC3C(O)C(O)C(OC4C(O)C(O)C(OC5C(O)C(O)C(OC6C(O)C(O)C(OC7C(O)C(O)C(OC1C(O)C2O)OC7CO)OC6CO)"
        "OC5CO)OC4CO)OC3CO",
        "[H][C@@]12C[C@@](c3ccc(O)c(O)c3)(Oc3cc(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)cc(O)c31)Oc1cc(O)c3c(c12)O[C@@]([H])(c1ccc(O)cc1)CC3=O",
        "Cc1c(Cl)ccc(O)c1C(=O)O[C@H]1[C@H](O)C[C@H](O[C@H]2[C@H](O)C(O)[C@H](O[C@H]3CCC[C@@H]4[C@@H]3C=C[C@H]3CCCC/C=C\\[C@@H]5C=C(C(=O)O)[C@H](C)CC56OC(=O)C(=C6O)OC(=O)[C@@]43C)O[C@@H]2C)O[C@@H]1C",
        "CC(=O)OC[C@H]1OC2O[C@H]3[C@H](O)[C@@H](O)C(O[C@H]4[C@H](O)[C@@H](O)C(O[C@H]5[C@H](O)[C@@H](O)C(O[C@H]6[C@H](O)[C@@H](O)C(O[C@H]7[C@H](O)[C@@H](O)C(O[C@H]8[C@H](O)[C@@H](O)C(O[C@H]1[C@H](O)[C@H]2O)O[C@@H]8CO)O[C@@H]7COC(C)=O)O[C@@H]6COC(C)=O)O[C@@H]5CO)O[C@@H]4CO)O[C@@H]3CO"),
    # P-28.2.1, P-44.1.1: the assembly of two like rings bears the groups of both.
    "equal-esters-on-both-rings-of-an-assembly": (
        "COC(=O)c1ccccc1-c1ccccc1C(=O)OC", "CCOC(=O)c1cnccc1-c1ccncc1C(=O)OCC", "ClCCOC(=O)c1ccsc1-c1sccc1C(=O)OCCCl",
        "COC(=O)C12CCCCC1CCC(C1CCC3CCCCC3(C(=O)OC)C1)C2"),
    "alcohols-on-both-rings-of-an-assembly": (
        "Oc1ccc2c(c1)O[C@H](c1ccc(O)cc1)[C@H](O)[C@H]2c1c(O)ccc2c1O[C@H](c1ccccc1)[C@@H](O)C2",),
    # P-41, P-65.6.3.5: the P=O group of a ring is a pseudoketone, junior to the ester.
    "esters-beside-cyclic-phosphates": (
        "CC(=O)OCC1COP(=O)(O)O1", "CCCC(=O)OC[C@@H]1COP(=O)(O)O1", "CC(=O)OC1COP(=O)(O)OC1", "CC(=O)OCC1COP(=O)(O)N1",
        "CC(=O)OCC(OC(C)=O)C1COP(=O)(O)O1", "CC(=O)O[C@@H]1COC(=O)CCCCOP(=O)(O)OC1"),
    # P-73.7, P-65.2.1.6: the ring cation is the parent and its acid groups are prefixes.
    "ring-cations-on-configured-glycosyl-groups": (
        "O=C(O)c1ccc[n+]([C@H]2CC[C@@H](COP(=O)(O)O)O2)c1", "C[n+]1cccc([C@@H]2CC[C@H](COP(=O)(O)O)O2)c1",
        "NC(=O)c1ccc[n+]([C@H]2CC[C@@H](COP(=O)(O)O)O2)c1",
        "O=C(S)c1ccc[n+]([C@H]2CC[C@@H](COP(=O)(O)O)O2)c1"),
    # P-64.3.2, P-64.7.2, P-44.1.1: the chain has more C=O groups than the ring on its acyl group.
    "acyl-lactams-with-a-chain-ketone": (
        "CCC(=O)CCC(=O)N1CCCCC1=O", "CC(=O)CC(=O)CC(=O)N1CCCC1=O", "CCC(=O)C=CCC(=O)N1CCCCC1=O"),
    # P-51.3.1, P-73.5.1.2.
    "equal-aminium-units": (
        "CC[NH+](CC)CCOc1ccc(OCC[NH+](CC)CC)cc1", "C[NH+](C)CCSCC[NH+](C)C", "C[N+](C)(C)CCOc1ccc(OCC[N+](C)(C)C)cc1",
        "C[NH+](C)CCOc1ccc2c(c1)Cc1cc(OCC[NH+](C)C)ccc1-2"),
    "equal-lactones-on-one-ether": (
        "O=C1OCc2cccc(COCc3cccc4c3C(=O)OC4)c21",
        "Cc1cc2c(c(COCc3cc(C)cc4c3OCC4=O)c1)OCC2=O"),
    # P-68.3.1.1.2.
    "oximes-beside-a-ring-assembly": (
        "Cc1cc(/C=N/O)nc(-c2ccccn2)c1", "Cc1cc(/C=N/O)cc(-c2ccccc2)c1"),
    # P-44.3.2: the longest of the chains with as many acid groups.
    "longest-acid-chain-beside-a-ring-arm": (
        "NC(CC(=O)O)C(=O)NC(CCC(=O)O)C(=O)NCC1CCCCC1", "OC(=O)CC(NC(=O)c1ccccc1)C(=O)NC(CCC(=O)O)C(=O)Nc1ccccc1",
        "CC(=O)N[C@@H](CC(=O)O)C(=O)N[C@@H](CCC(=O)O)C(=O)NCc1ccccc1"),
    # P-45.2.1, P-46.1.2: the configured compound keeps the chain of its constitution.
    "configured-esters-with-the-fullest-chain": (
        "CO[C@H]([C@@H]1CCCN1C(=O)CC)[C@@H](C)C(=O)OC", "CO[C@H](c1ccccc1)[C@@H](C)C(=O)OC",
        "CCOC(=O)[C@@H](C)[C@@H](O)C1CCCCC1"),
    "configured-branched-arms-with-a-ring": (
        "CCCC(=O)N[C@@H](CO[C@H]1CCCCO1)[C@H](O)CCCCCC(C)(O)CCCCC",
        "CCCC(=O)N[C@@H](CO[C@H]1CCCCO1)[C@H](O)/C=C/C/C=C/C(C)(O)CCCCC", "CCCC(=O)N[C@@H](CO[C@H]1CCCCO1)[C@H](O)CCCCCC(C)C"),
}


FAMILIES |= {
    "alcohols-of-methane-beside-charged-groups": (
        "OCc1ccccc1[N+](=O)[O-]", "OC(c1ccccc1)c1ccccc1[N+](=O)[O-]", "O[C@H](c1ccccc1)c1ccc([N+](=O)[O-])cc1",
        "OCc1cn(nn1)c1ccc([N+](=O)[O-])cc1", "OCc1ccc(N=[N+]=[N-])cc1", "SCc1ccccc1[N+](=O)[O-]", "OC(O)c1ccccc1[N+](=O)[O-]"),
    "several-phosphate-diester-anions": (
        "CCOP(=O)([O-])OCCCOP(=O)([O-])OCCC", "CC(=O)NCCOP(=O)([O-])OC1CCCCC1OC1C[C@H](CCOP(=O)([O-])OCC)CCC1",
        "O=C(O)C1CCCCC1OP([O-])(=O)OC1C[C@H](COP(=O)([O-])OCC)CCC1", "CCOP(=O)([O-])OC1CCCCC1C[C@H](C)COP(=O)([O-])OCC",
        "CC(O)C(O)C(=O)NC(COP(=O)([O-])OC1CCCCC1OC1O[C@H](COP(=O)([O-])OC2CCCCC2)CCC1)C(O)C(O)CCC",
        "CCOP(=O)([O-])Oc1ccc(C(=O)[O-])cc1", "CC(=O)NCCOP(=O)([O-])OCCOP(=O)([O-])OCC"),
    "trivial-ring-words-in-prefixes": (
        "O=C(O)COc1ccc2conc2c1", "O=C(O)Cc1ccc2cscc2c1", "CC1(C)C2CCC(COCC(=O)O)C1C2",
        "O=C(O)CCC1CC2CCC1(C)C2(C)C", "O=C(O)COC1CN2CCC1CC2"),
    "large-heteromonocycles-in-fused-systems": (
        "O=C1NCC(=O)OCCNC(=O)CC(=O)N2CCCC2C(=O)NCC(=O)N2CCCC12", "O=C1NCC(=O)OCCNC(=O)CC(=O)N2CCCC2C(=O)NCC(=O)N2CCCCC12",
        "O=C(O)c1ccc2c(c1)[Se]c1ccccc1[Se]2", "O=C(O)COc1ccc2c(c1)[Se]c1ccccc1[Se]2"),
    "configured-ylidene-oxidanium-ions": (
        "OC[C@H]1O[C@@H](Oc2cc3ccccc3oc2=[OH+])[C@H](O)[C@@H](O)[C@@H]1O", "C[C@H](F)Oc2cc3ccccc3oc2=[OH+]",
        "C[C@H](O)c2cc3ccccc3oc2=[OH+]", "C[C@H](F)CC(C)=[OH+]", "C[C@H](F)C1=CC(=[NH2+])C=CO1",
        "C[C@H](CO)Oc1cc(O)c2c(c1)oc(-c1ccccc1)cc2=[OH+]"),
    # P-67.2.5.2, P-72.7: the diphosphate with two anionic centres is the parent beside one carboxylate.
    "diphosphate-ester-anions": (
        "C[C@H](F)COP(=O)([O-])OP(=O)([O-])OCC1CCCO1", "CCOP(=O)([O-])OP(=O)([O-])OP(=O)([O-])OCCC(=O)[O-]",
        "COP(=O)([O-])OP(=O)([O-])OCCOP(=O)([O-])OP(=O)([O-])OCC",
        "CC(C)(COP(=O)([O-])OP(=O)([O-])OCC1OC(n2cnc3c(N)ncnc32)C(O)C1OP(=O)([O-])[O-])C(O)C(=O)NCCC(=O)NCCS",
        "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)C", "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)CCC(=O)[O-]", "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)C[C@H](O)CCC(=O)[O-]",
        "NC(=O)C1=CN(C2OC(COP(=O)([O-])OP(=O)([O-])OCC3CCCO3)C(O)C2O)C=CC1"),
    "diphosphate-esters": (
        "C[C@H](F)COP(=O)(O)OP(=O)(O)OCC1CCCO1",
        "CC(=O)N[C@H]1[C@@H](OP(=O)(O)OP(=O)(O)OCCC(C)CC/C=C(/C)CCC=C(C)C)O[C@H](CO)[C@@H](O)[C@@H]1O",
        "CC(C)(COP(=O)(O)OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc32)C(O)C1OP(=O)(O)O)C(O)C(=O)NCCC(=O)NCCSCC"),
    "carboxylic-beside-phosphoric-esters": (
        "CC(C)(COP(=O)(O)OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc32)C(O)C1OP(=O)(O)O)C(O)C(=O)NCCC(=O)NCCSC(C)=O",
        "CC(=O)OCCOP(=O)(O)O", "CC(=O)OCCOP(=O)(O)OP(=O)(O)OC", "CC(=O)OCCOS(=O)(=O)O"),
    "phosphate-anions-beside-one-carboxylate": (
        "[O-]C(=O)[C@H](O)COP(=O)([O-])[O-]", "[O-]C(=O)[C@H](O)[C@H](O)COP(=O)([O-])[O-]", "[O-]C(=O)c1ccccc1OP(=O)([O-])[O-]",
        "O=C([O-])[C@@H](COP(=O)([O-])[O-])OC(C)=O", "[O-]C(=O)C1(O)CC(OP(=O)([O-])[O-])C=C(O)C1"),
    "bis-phosphate-anions": (
        "COP(=O)([O-])OCCOP(=O)([O-])OC", "[O-]P([O-])(=O)OCC(=O)COP(=O)([O-])[O-]",
        "CCC(=O)OCC(OC(=O)CC)COP(=O)([O-])OCC(O)COP(=O)([O-])OCC(COC(=O)CC)OC(=O)CC",
        "CCCCC(=O)OCC(COP(=O)([O-])OCC(O)COP(=O)([O-])OCC(COC(=O)C)OC(=O)CC)OC(=O)CCC"),
    # P-51.4.1.1: phosphorus is a unit of the chain when an acid, its anion or a cation is the principal group.
    "phosphorus-heterochains-with-suffixes": (
        "OC(=O)CCNCCOCCOP(=O)(O)OCC", "OC(=O)CCOP(=O)(O)OCCOCC", "C[N+](C)(C)CCOP(=O)(O)OCCOCC",
        "CCCC(=O)O[C@H](COC(=O)CCCC)COP(=O)(O)OC[C@H](N)C(=O)O", "CCC(=O)O[C@H](CO/C=C\\CCC)COP(=O)(O)OCC[N+](C)(C)C",
        "CC(C)(COP(=O)([O-])OC[C@H](N)C(=O)[O-])C(O)C(=O)NCCC(=O)NCCS",
        "CC(C)(COP(=O)(O)OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc32)C(O)C1OP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)CC(=C)C(=O)O",
        "OC(=O)CCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCC"),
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


# These families need parents that only full mode constructs.
FULL_ONLY = {"multiplied-noncarbon-esters", "branched-ylidene-chains", "linked-amidines", "spiro-on-bridged-fused-systems",
             "acylimino-groups-beside-ring-acids", "oxyl-radicals-of-configured-or-ring-nitrogen-parents",
             "several-phosphate-diester-anions", "trivial-ring-words-in-prefixes",
             "large-heteromonocycles-in-fused-systems", "sulfate-monoester-anions-before-acids",
             "rings-with-only-a-von-baeyer-name", "equal-esters-on-both-rings-of-an-assembly",
             "alcohols-on-both-rings-of-an-assembly", "esters-beside-cyclic-phosphates",
             "ring-cations-on-configured-glycosyl-groups", "acyl-lactams-with-a-chain-ketone", "equal-aminium-units",
             "equal-lactones-on-one-ether", "oximes-beside-a-ring-assembly", "longest-acid-chain-beside-a-ring-arm",
             "configured-esters-with-the-fullest-chain", "configured-branched-arms-with-a-ring",
             "large-rings-in-fused-systems", "senior-parent-components-of-fused-systems",
             "configured-ylidene-oxidanium-ions", "diphosphate-ester-anions", "diphosphate-esters",
             "carboxylic-beside-phosphoric-esters",
             "phosphate-anions-beside-one-carboxylate", "bis-phosphate-anions",
             "phosphorus-heterochains-with-suffixes"}


@pytest.mark.parametrize("structures", [
    pytest.param(structures, id=name, marks=[pytest.mark.full_only] if name in FULL_ONLY else [])
    for name, structures in FAMILIES.items()])
def test_senior_group_round_trips(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("family", ("groups-on-fused-systems", "three-rings-at-one-atom", "rings-around-a-heptagon",
                                    "fused-systems-with-four-ring-bonds-at-an-atom",
                                    "fused-systems-around-small-or-wide-rings", "large-rings-between-two-indoles",
                                    "sulfonyl-between-rings"))
def test_fusion_name_precedes_von_baeyer_name(naming, family):
    assert not [name for name in naming.names(FAMILIES[family]) if not name or "cyclo[" in name]


@pytest.mark.full_only
@pytest.mark.parametrize("marked, plain", (
    ("O[C@@H]1C[N@]2CC[C@H]1CC2", "O[C@@H]1CN2CCC1CC2"),
    ("O[C@H](c1ccnc2ccccc12)[C@@H]1C[C@@H]2CC[N@]1C[C@@H]2C=C", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccccc12"),
))
def test_mark_on_bridgehead_nitrogen_changes_no_name(naming, marked, plain):
    first, second = naming.names((marked, plain))
    assert first and first == second


UNLIKE_POLYOL_ESTERS = (
    ("CC1CC(OC(=O){0})C(OC(=O){1})CO1", 2), ("OC1CCC(OC(=O){0})C(OC(=O){1})C1", 2),
    ("O=C({0})OC1CCC2CCCCC2C1OC(=O){1}", 2), ("O=C({0})OC1OCC2(CCCCC2)C1OC(=O){1}", 2),
    ("O=C({0})O[C@H]1COCC[C@@H]1OC(=O){1}", 2), ("O=C({0})Oc1ccc(OC(=O){1})c(Cl)c1", 2),
    ("[H][C@@]12[C@H](OC(=O){0})[C@H](OC(=O){1})[C@@]3(C)O[C@@](C)(C=C)CC(=O)[C@]3(O)[C@@]1(C)[C@@H](O)CCC2(C)C", 2),
    ("[H][C@@]12OC(=O)C(=C)[C@@]1([H])[C@H](OC(=O){0})C(=O)[C@@H](C)C[C@H](O)C[C@](C)(O)[C@H]2OC(=O){1}", 2),
)


@pytest.mark.full_only
@pytest.mark.parametrize("pattern, count", UNLIKE_POLYOL_ESTERS)
def test_unlike_acids_share_one_multivalent_group(naming, assert_graphs, pattern, count):
    # P-65.6.3.3.3.2: the group before the anions is that of the ester with equal acids.
    structures = tuple(pattern.format(*acids) for acids in (("C", "CC"), ("CC", "C"), ("C", "CCN(C)C")))
    for name in naming.names(structures):
        group, *anions = name.split(" ")
        assert group.endswith(("diyl", "phenylene")) and len(anions) == count
        assert_graphs((pattern.format("C", "C"),), (f"{group} diacetate",), raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("structure", (
    "[H][C@@]12OC(=O)C(=C)[C@@]1([H])[C@H](OC(=O)C(C)C)C(=O)[C@@H](C)C[C@H](O)C[C@](C)(O)[C@H]2OC(=O)/C(C)=C\\C",
    "CCCCC/C=C\\CCCC(=O)O[C@H](COC(=O)CCCC/C=C\\CCC)CO[C@@H]1O[C@H](CO)[C@H](O)[C@H](O)[C@H]1O"))
def test_unlike_compound_acids_share_one_multivalent_group(naming, structure):
    # P-65.6.3.3.3.2 (1): the acids need enclosing marks, the group before them does not change.
    group, *anions = naming.names((structure,))[0].split(" ")
    assert group.endswith("diyl") and len(anions) == 2 and all(re.match(r"\d+-[\[({]", anion) for anion in anions)


@pytest.mark.full_only
def test_equal_alkanones_are_multiplied(naming):
    # P-51.3.1: equal groups with one kind of bond and the same locants.
    *equal, unlike = naming.names(FAMILIES["equal-alkanones-on-one-ring-parent"])
    assert all(name.startswith("1,1′-(") for name in equal) and not unlike.startswith("1,1′-(")


@pytest.mark.full_only
def test_locants_follow_the_unlike_acids(naming):
    first, second = naming.names(("CC1CC(OC(C)=O)C(OC(=O)CC)CO1", "CC1CC(OC(=O)CC)C(OC(C)=O)CO1"))
    assert first and second and first != second and first.split(" ")[0] == second.split(" ")[0]


@pytest.mark.parametrize("smiles", [
    "CC(=O)OC1CCC2(C)C(CCC3C2CCC2(C)C(OC(C)=O)CCC32)C1",
    "CC(=O)OCC(=O)C1(OC(=O)CC)CCC2C1(C)CCC1C2CCC2CC(=O)CCC21C",
])
def test_naming_never_exhausts_the_stack(smiles, monkeypatch):
    """A related structure that is the molecule itself was named again and again, up to the recursion
    limit; the empty answer then stayed in the caches and spoiled the names of later molecules."""
    from nispo import centre_operations, modified_acid_prefixes
    from nispo.api import _smiles_to_iupac_direct

    depth = []
    original = centre_operations._engine_name

    def counted(mol):
        depth.append(len(centre_operations._UNDER_WAY.get()))
        return original(mol)

    monkeypatch.setattr(centre_operations, "_engine_name", counted)
    assert _smiles_to_iupac_direct(smiles)
    assert max(depth, default=0) < 12
    assert modified_acid_prefixes._named("CC(=O)O") == "acetic acid"


CONFIGURED = tuple(s for family, rows in FAMILIES.items()
                   if family.startswith("configured-") and family not in {
                       "configured-steroid-arms", "configured-exocyclic-double-bonds"}
                   for s in rows)


@pytest.mark.full_only
@pytest.mark.parametrize("structure", CONFIGURED)
def test_configuration_only_adds_descriptors(naming, structure):
    """P-91.3: descriptors join the name of the constitution, whose parent and suffix stay."""
    flat = re.sub(r"[@/\\]", "", structure).replace("[CH]", "C").replace("[C]", "C")
    configured, plain = naming.names((structure, flat))
    bare = re.sub(r"\((?:\d*[a-z]?[RSrsEZ],?)+\)-", "", configured)
    assert re.sub(r"[-()\[\]{}]", "", bare) == re.sub(r"[-()\[\]{}]", "", plain)


@pytest.mark.full_only
@pytest.mark.parametrize("structure", (
    *FAMILIES["ring-acids-beside-chain-acids"],
    # OPSIN cannot read the interior locant 3a^1 of this ring system.
    "COC(=O)C12OCC34C1C(OC(=O)CC(C)C)C(=O)OC3CC1C(C)=CC(=O)C(O)C1(C)C4C(O)C2O"))
def test_acid_on_a_ring_is_the_suffix(naming, structure):
    # P-65.1.2.2.2 and P-44.1.2.2: neither a formate nor a chain ester has the ring as its substituent.
    assert naming.names((structure,))[0].endswith("carboxylate")


def test_ring_prefix_with_one_free_valence_has_no_locant_in_its_ending(naming):
    name, = naming.names(("CC(=O)OC[C@H]1C[C@@H](n2ccc3c(NC4CCc5ccccc54)ncnc32)C[C@@H]1O",))
    assert name and "an-1-yl]methyl" not in name


@pytest.mark.full_only
@pytest.mark.parametrize("structure", FAMILIES["acylimino-groups-beside-ring-acids"])
def test_acyl_group_on_an_imino_nitrogen_is_no_chain(naming, structure):
    # P-67.1.4.1.1 and P-14.7.1: diethoxyphosphoryl, and a ring that keeps its indicated hydrogen.
    name, = naming.names((structure,))
    assert "phospha" not in name and "thiameth" not in name
    assert "benzimidazole" not in name or "1H-1,3-benzimidazole" in name


@pytest.mark.full_only
@pytest.mark.parametrize("structure, present, absent", (
    # P-65.6.3.2.3 and P-16.5.1.1: a simple acyl prefix of any length joins oxy without marks.
    ("CCCCCCCCCCCCCCCCCCCCCC(=O)OCC(CN)OC(=O)CC(OC(=O)CCCCCCCCCCC)C(=O)O", "anoyloxy", "anoyl)oxy"),
    # P-66.1.1.4.3: the same holds for the amido prefix of a simple acid.
    ("CC(=O)NCC(=O)O", "amidoacetic", "amido)"), ("CCCC(=O)NCC(=O)[O-]", "amidoacetate", "amido)"),
    # P-66.1.2.1 keeps 'diacetamido' from naming two separate groups.
    ("CC(=O)NC(NC(C)=O)C(=O)O", "bis(", "diacet"),
    # P-22.2.2.1.2: heteroatom locants after any other prefix.
    ("Nc1nc(Cl)nc(Nc2ccccc2N=Nc2cccc(S(=O)(=O)O)c2)n1", "-1,3,5-triazin", "s-triazin"),
    # P-67.2.6: the diphosphoxane prefix also beside a branched chain.
    ("CC(O)(CCOP(=O)(O)OP(=O)(O)O)CC(=O)O", "diphosphoxan-1-yl", "phosphonooxy"),
    # P-46.1.2: the carbonyl carbon belongs to the longest chain of a large residue.
    ("NC(CCC(=O)O)C(=O)NC(CCCCN)C(=O)NC(CCCN=C(N)N)C(=O)O", "-1-oxohexan-2-yl", "carbamoyl"),
))
def test_prefix_spelling_follows_the_unit(naming, assert_graphs, structure, present, absent):
    name, = naming.names((structure,))
    assert present in name and absent not in name
    assert_graphs((structure,), (name,))


@pytest.mark.parametrize("locant", ("4′a", "4'a", "1^2", "3^10"))
def test_configured_locant_leaves_no_letters_in_the_alphabetical_order(locant):
    # P-14.5.2 and P-14.5.4: descriptors play no part in the alphabetical order.
    from nispo.formatting import prefix_alphabetization_key as key
    assert key(f"4-[({locant}R,8S)-8-hydroxynonyl]phenyl")[0] == key("4-[8-hydroxynonyl]phenyl")[0]


def test_composite_locants_are_compared_as_numbers():
    # P-91.3: the order of the locants, not of their characters.
    from nispo.component_mapping import _locant_key as key
    locants = ["7^3", "7^10", "7^10a", "8", "10"]
    assert sorted(reversed(locants), key=key) == locants


def test_composite_locants_with_a_letter_have_a_place():
    """P-14.3.5: 1^5a follows 1^5 and precedes 1^8."""
    from nispo.locant_order import writing_locant_key
    from nispo.parent_selection import locant_key
    locants = ["1^3", "1^5", "1^5a", "1^8", "1^11a", "5^6"]
    for key in (writing_locant_key, locant_key):
        assert sorted(reversed(locants), key=key) == locants


@pytest.mark.parametrize("ending, elided", (
    ("one", True), ("amide", True), ("diol", False), ("octol", False), ("undecol", False), ("icosol", False)))
def test_terminal_e_goes_before_a_vowel_of_the_suffix_only(ending, elided):
    # P-16.7.1(a); the multiplied suffix is no exception.
    from nispo.formatting import elides_terminal_e
    assert elides_terminal_e(ending) is elided


def test_equal_amplificants_take_the_multiplier_that_cannot_be_misread():
    # P-26.2.3.2: 'dioxana' is the amplificant from dioxane.
    from nispo.phane_frames import _multiplied
    assert not _multiplied("oxana", 3).startswith("tri(") and _multiplied("oxana", 3).startswith("tris(")
    assert _multiplied("[1,3]oxazola", 8).startswith("octakis(")
    assert _multiplied("benzena", 2).startswith("diben")


@pytest.mark.full_only
@pytest.mark.parametrize("structure", (
    # P-52.2.4.1 and P-52.2.4.4.3; OPSIN cannot read these names, so the ring system is checked by its word.
    "COC(=O)C1=C2Nc3ccccc3C23CCN2CCCC(CC)(C1)C23",
    "COC(=O)[C@@]12CO[C@@H]3CCC[C@@](C)([C@@H]31)[C@@H]1OCC[C@@H]12",
    "CC1CCC2C(C)C(O)CCC23CC13",
    "CC(=O)N1CCC23CCN(C)C(Cc4ccc(O)cc42)C3(O)CC1",
    "O=C(C)N2CC[C@]34CCN(C)[C@H](Cc5ccc(O)cc53)[C@]4(O)CC2",
    # P-25.3.2.3 and P-25.4.2.3.2; OPSIN has other locants, or no word, for these.
    "COc1c2c3c4c5c(c(=O)cc(OC)c5c5c(OC)cc(=O)c(c1O)c35)=C(O)[C@@H](OC)[C@@]41C[C@H](C)O[C@]2(O)[C@]1(C)O",
    "CO[C@H]1/C=C/O[C@@]2(C)Oc3c(C)c(O)c4c(O)c(cc(OCC(=O)O)c4c3C2=O)NC(=O)/C(C)=C\\C=C\\[C@H](C)[C@H](O)[C@@H](C)[C@@H](O)[C@@H](C)[C@H](OC(C)=O)[C@@H]1C",
    "C[C@@]12[C@@H]([C@@H](C[C@@H](O1)N3C4=CC=CC=C4C5=C6C(=C7C8=CC=CC=C8N2C7=C53)CNC6=O)NC)OC",
))
def test_unreadable_fusion_name_precedes_von_baeyer_name(naming, structure):
    name, = naming.names((structure,))
    assert name and "cyclo[" not in name


@pytest.mark.full_only
def test_configuration_keeps_the_acyl_group_on_a_bridged_fused_system(naming):
    # P-91.3: the descriptors are all that the name of the configured compound adds.
    flat, configured = naming.names((
        "CC(=O)N2CCC34CCN(C)C(Cc5ccc(O)cc53)C4(O)CC2", "O=C(C)N2CC[C@]34CCN(C)[C@H](Cc5ccc(O)cc53)[C@]4(O)CC2"))
    assert flat and re.sub(r"\((?:\d*[a-z]?[RSrsEZ],?)+\)-", "", configured) == flat


@pytest.mark.full_only
def test_spiro_component_with_only_a_von_baeyer_name(naming, assert_graphs):
    """P-31.1.5.2.1: OPSIN reads the unsaturation inside the brackets only, where the test puts it."""
    structure = "CC1=C[C@H]2O[C@@H]3C[C@H]4OC(=O)/C=C\\C=C\\[C@]56OCC/C(=C/C(=O)OC[C@@]2(CC1)[C@]4(C)C31CO1)[C@H]5OC(O)C6O"
    name, = naming.names((structure,))
    inside = re.sub(r"ane-(10,2\W)-oxirane\]-([\d,]+)-tetraene", r"a-\2-tetraene-\1-oxirane]", name)
    assert inside != name
    assert_graphs((structure,), (inside,), raw_only=True)


@pytest.mark.full_only
def test_von_baeyer_name_keeps_the_senior_class(naming):
    """P-41: the acid beside glycosidic ethers and an aryl ester is the suffix."""
    acids = [s for s in FAMILIES["rings-with-only-a-von-baeyer-name"] if "C(=O)O)" in s and "Cl" in s]
    assert len(acids) == 1
    assert naming.names(tuple(acids))[0].endswith("carboxylic acid")


@pytest.mark.full_only
def test_spiro_name_with_a_misplaced_double_bond_reads_as_another_graph(naming, assert_graphs):
    """The test-only reading moves the ending of P-31.1.5.2.1 inside the brackets and corrects nothing."""
    structure = "C1C[C@]2(CCc3cc(Cl)ccc3O2)[C@H]2C=C[C@@H]1CC=C2"
    name, = naming.names((structure,))
    assert_graphs((structure,), (name,))
    wrong = name.replace("]-7′,9′-diene", "]-6′,9′-diene")
    assert wrong != name
    with pytest.raises(AssertionError):
        assert_graphs((structure,), (wrong,))


@pytest.mark.full_only
def test_unfused_rings_at_an_atom_may_lie_side_by_side(naming):
    """P-25.3.2.3.2, second example. The names are the published ones of strychnine and of the diterpene conidiogenone."""
    strychnine, terpene = naming.names((
        "O=C1CC2OCC=C3CN4CCC56C4CC3C2C6N1c1ccccc15", "CC1(C)CCC2(C)C1C1CCC3(C)C(=O)CC(O)C(C)C31C2"))
    assert "-4,6-methanoindolo[3,2,1-ij]oxepino[2,3,4-de]pyrrolo[2,3-h]quinolin-14-one" in strychnine
    assert terpene.startswith("2-hydroxy-1,4a,7,7,9a-pentamethyl") and "pentaleno[1,2-c]inden-4(1H)-one" in terpene


@pytest.mark.full_only
def test_branched_heterochain_is_the_parent_acid(naming):
    """P-51.4.1.1: 'a' prefixes are required from four heterounits on; P-103 keeps the names of peptides."""
    for name in naming.names(FAMILIES["branched-heterochain-acids"]):
        assert re.search(r"(?:aza|oxa)[a-z]+an-\d+-o(?:ic acid|ate)$", name), name
    for name in naming.names(("NCC(=O)NCC(=O)NCC(=O)NCC(=O)NCC(=O)O", "CCOC(=O)CNC(=O)CNC(=O)CNC(=O)CNC(C)=O",
                              "CC(=O)NC(CCCCNC(=O)CCCCNC(=O)CCCNC(=O)CCNC(C)=O)C(=O)O")):
        assert name and "aza" not in name


@pytest.mark.full_only
def test_sole_alcohol_of_methane_has_no_locant(naming):
    """P-14.3.4.2(a): a charged group elsewhere changes nothing."""
    for name in naming.names(FAMILIES["alcohols-of-methane-beside-charged-groups"][:5]):
        assert name.endswith("methanol") and not name.startswith(("1-", "(R)-1-", "(S)-1-")), name


@pytest.mark.full_only
def test_prefixes_use_no_trivial_ring_word(naming):
    """P-23.2, Table 2.8: only the names of the book."""
    for name in naming.names(FAMILIES["trivial-ring-words-in-prefixes"]):
        assert name and not re.search("nor[bcp]|anthranil|isobenzo|bornan|quinuclid|prism", name), name


@pytest.mark.full_only
def test_anionic_esters_are_named_as_esters(naming):
    """P-41, P-72.6.2: the anion is the parent and -O(-) is oxido."""
    names = naming.names(FAMILIES["several-phosphate-diester-anions"])
    # P-65.6.3.3.4.1: two phosphates on one central diol have a name with its -diyl component.
    assert re.search(r"propane-1,3-diyl bis\(phosphate\)$", names[0]), names[0]
    assert all(name.endswith("yl phosphate") for name in names[1:5])
    assert not any("oxidanidyl" in name for name in names)
    chain, = naming.names(("CC(=O)NCCSC(=O)CNC(=O)COP(=O)([O-])OP(=O)([O-])OCC1OC(O)CC1OP(=O)([O-])[O-]",))
    assert "(phosphonatooxy)" in chain and chain.endswith(" diphosphate"), chain


@pytest.mark.full_only
def test_phane_numbering_and_citation(naming):
    """P-14.4(j): R before S; P-26.2.2.3: a ring with 'a' prefixes is cited as its carbocycle; P-14.3.5."""
    lignan, peptide = naming.names((
        "OC1CCOC(Oc2ccc(cc2)[C@H]2OC[C@@H]3[C@@H]2CO[C@H]3c2ccc(OC3CC(O)CCO3)cc2)C1",
        "O=C1CNC(=O)CNC(=O)CNC(=O)CNC(=O)C(Cc2ccc(O)cc2)NC(=O)C(Cc2cn(CC3CO3)c3ccccc23)NC(=O)CN1"))
    assert re.search(r"\^1R,\d\^3aR,\d\^4S,\d\^6aS\)", lignan), lignan
    assert peptide.index("oxirana") < peptide.index("cyclohenicosana") < peptide.index("benzena"), peptide


@pytest.mark.full_only
def test_porphyrin_ions_take_the_name_and_numbering_of_the_table(naming):
    """Table 10.1, P-31.1.4: the anions stand at 21 and 23 and the prefixes have the lowest locants."""
    for name in naming.names(("Cc1cc2cc3ccc(cc4ccc(cc5ccc(cc1n2)[n-]5)n4)[n-]3", "Clc1c2ccc([n-]2)cc2ccc(n2)cc2ccc([n-]2)cc2ccc1n2",
                              "Cc1c(CC)c2cc3nc(cc4[n-]c(cc5nc(cc1[n-]2)C(C)=C5CC)c(CC)c4C)C(C)=C3CC")):
        assert name.endswith("porphyrin-21,23-diide"), name


@pytest.mark.full_only
def test_large_ring_in_a_fused_system_needs_no_von_baeyer_name(naming):
    """P-52.2.4.1: a fusion name is preferred when two rings have five or more members."""
    names = naming.names(FAMILIES["large-rings-in-fused-systems"])
    assert all(name and "cyclo[" not in name for name in names), names


@pytest.mark.full_only
def test_fused_system_takes_its_senior_components(naming):
    """P-25.3.2.4 (b) and (h) with the order of Table 2.8: neither the smaller nor the junior nitrogen component."""
    names = naming.names(FAMILIES["senior-parent-components-of-fused-systems"])
    assert not any(re.search(r"\]pyrrol|quinolizin|chromeno", name) for name in names), names


@pytest.mark.full_only
def test_one_indicated_hydrogen_is_lowest_beside_added_hydrogen(naming):
    """P-58.2.3.1.3 (1): 1H-cyclopenta[a]naphthalene-1,2(3H)-dione."""
    names = naming.names(FAMILIES["one-indicated-hydrogen-beside-several-suffixes"])
    assert all("1H-cyclopenta" in name for name in names if "cyclopenta" in name), names


@pytest.mark.full_only
@pytest.mark.parametrize("structure, word", (
    ("C12c3ccccc3C(c3ccccc13)C1OC12", "-epoxireno"), ("OC12c3ccccc3C(c3ccccc13)C1OC12C", "-epoxireno"),
    ("C12c3ccccc3C(C3OC13)c1cnccc12", "-epoxireno"), ("C12c3ccccc3C(c3ccccc13)C1SC12", "-epithiireno"),
))
def test_three_membered_heterocycle_is_one_bridge(naming, structure, word):
    """P-25.4.3.4.2 (f) and P-25.4.2.1.5: no dependent bridge on an ethano bridge. OPSIN has no such word."""
    name, = naming.names((structure,))
    assert word in name and "ethano" not in name


@pytest.mark.full_only
def test_second_order_fusion_descriptor_keeps_its_brackets(naming, assert_graphs):
    """P-25.3.4.1.1: fusion locants with letters are no nested name."""
    structure = "C=C1C(=O)[C@H]2O[C@@]23[C@@H]1C[C@]12CC[C@H](C(C)C)[C@@]1(C)[C@@H](O)C(=O)[C@]32C"
    name, = naming.names((structure,))
    assert re.search(r"pentaleno\[\d+a\W,\d+\W:", name), name
    assert_graphs((structure,), (name,), raw_only=True)


@pytest.mark.full_only
def test_glycoside_of_a_bridged_large_ring_is_a_phane(naming):
    """P-52.2.5.1: five ring systems and four ether oxygens. OPSIN reads the ring system alone, not as an amplificant."""
    structure = ("CCC1C=CC2/C=C(\\C)C(OC3CC(C)(O)C(NC(C)=O)C(C)O3)C(C)/C=C(\\C)C3C=CC4C(OC5CC(O)C(OC6CC("
                 "OC7CCC(O)C(C)O7)C(OC7CC(O)C(O)C(C)O7)C(C)O6)C(C)O5)C(C)CC(C)C4C3(C)C(O)=C3C(=O)OC2(C1)C3=O")
    glycoside, aglycone = naming.names((structure, FAMILIES["large-rings-in-fused-systems"][-1]))
    ring = re.search(r"16a,19-methano\S+?cyclotetradecin", aglycone).group()
    assert f"3(10,4)-{ring}a-1,9(2)" in glycoside and "nonaphan" in glycoside


@pytest.mark.full_only
@pytest.mark.parametrize("family, ending", [
    ("configured-ylidene-oxidanium-ions", r"idene[)}\]]?(?:oxidanium|azanium)$|iminium$"),
    ("diphosphate-ester-anions", r"[^n] (?:di|tri)phosphate$"),
    ("diphosphate-esters", r" dihydrogen diphosphate$"),
    ("carboxylic-beside-phosphoric-esters", r"yl[)}\]]* (?:acetate|ethanethioate)$"),
    ("phosphate-anions-beside-one-carboxylate", r"carboxylato.*yl phosphate$"),
    ("bis-phosphate-anions", r" (?:bis\(phosphate\)|phosphate)$"),
    ("phosphorus-heterochains-with-suffixes", r"phospha[a-z]+(?:-[\d,]+-(?:di)?en)?(?:an)?-\d+-(?:oic acid|oate|aminium)$")])
def test_phosphate_and_chain_parents(naming, family, ending):
    """P-41, P-72.7: the parent carries the senior class or the most anionic centres."""
    for name in naming.names(FAMILIES[family]):
        assert re.search(ending, name) and "oxidanidyl" not in name, name


@pytest.mark.full_only
def test_phosphate_beside_amino_acid_and_acyl_group(naming):
    """P-103.1 keeps the amino acid, P-67.3.1 the (acyloxy)phosphonate."""
    *acids, acyl = naming.names((
        "C[C@@H](OP(=O)([O-])[O-])[C@H]([NH3+])C(=O)[O-]", "NC(Cc1ccc(OP(=O)([O-])[O-])cc1)C(=O)[O-]", "CCC(=O)OP(=O)([O-])[O-]"))
    assert all(name.endswith("oate") for name in acids) and acyl.endswith("oyloxy)phosphonate")


@pytest.mark.full_only
def test_long_peptide_keeps_its_amido_prefixes(naming, assert_graphs):
    """P-66.1.1.4.3: the acyl group of a long chain is an amido prefix as that of a short one."""
    residues = "N[C@@H](CO)C(=O)", "N[C@@H](CC(C)C)C(=O)", "NCC(=O)", "N[C@@H](Cc1ccc(O)cc1)C(=O)", "N[C@@H](CCCN)CC(=O)"
    structures = "".join(residues * 2) + "N[C@@H](C)C(=O)O", "C" + "".join(residues[::-1] * 2) + "NCC(=O)O"
    names = naming.names(structures)
    assert not any("aza" in name or "carbonyl" in name for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_equal_acids_on_two_assemblies_are_multiplied(naming, assert_graphs):
    """P-51.3.1: neither of two equal ring assemblies is the parent of a symmetrical molecule."""
    structures = ("OC(=O)c1ccc(cc1)-c1ccc(CCc2ccc(cc2)-c2ccc(cc2)C(=O)O)cc1",
                  "OC(=O)c1ccc(cc1)-c1ccc(SSc2ccc(cc2)-c2ccc(cc2)C(=O)O)cc1")
    names = naming.names(structures)
    assert all(name.endswith("dibenzoic acid") for name in names), names
    assert_graphs(structures, names, raw_only=True)


@pytest.mark.full_only
def test_cyanates_of_phosphoric_acid_are_no_organyl_esters(naming):
    """P-67.1.2.4.1.3: the cyanato group modifies the acid."""
    assert not any("cyano" in name for name in naming.names(("N#COP(=O)(O)OC#N", "CCOP(=O)(O)OC#N")))
