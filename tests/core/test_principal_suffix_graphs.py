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
    "configured-exocyclic-double-bonds": (
        "OC(=O)CCC/C=C1/CC2CCCC2O1", "CC/C(NC)=C1\\C(=O)Nc2ccc(C(C)=O)cc21", "O[C@H]1CCC(=C)/C(=C\\C=C2/CCCCC2C)C1",
        "CC/C(NN(C)C)=C1\\C(=O)Nc2ccccc21"),
    "bridgehead-nitrogen": ("O[C@@H]1CN2CCC1CC2", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccccc12"),
    "polycycles-named-by-von-baeyer": (
        "COC(=O)C1=C2Nc3ccccc3C23CCN2CCCC(CC)(C1)C23", "OC1CC2CC3CCC2(C1)C1CCCC31", "N#CC1CC2CC3CCC2(C1)C1CCCC31"),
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
    "ylides-and-diazo-groups-beside-suffixes": (
        "NC(=O)NC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "CC(=O)NC(=O)C=P(C)(C)C", "OC(=O)C1=CC=CC(=[N+]=[N-])C1=O"),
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


@pytest.mark.parametrize("marked, plain", (
    ("O[C@@H]1C[N@]2CC[C@H]1CC2", "O[C@@H]1CN2CCC1CC2"),
    ("O[C@H](c1ccnc2ccccc12)[C@@H]1C[C@@H]2CC[N@]1C[C@@H]2C=C", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@H](O)c1ccnc2ccccc12"),
))
def test_mark_on_bridgehead_nitrogen_changes_no_name(naming, marked, plain):
    first, second = naming.names((marked, plain))
    assert first and first == second
