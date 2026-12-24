"""Round trips and order independence of heteroatom parents, ions and adducts.

All structures were drawn for these tests.
"""

import pytest
from rdkit import Chem


def _with_reordering(structures):
    inputs = []
    for smiles in structures:
        mol = Chem.MolFromSmiles(smiles)
        reordered = Chem.RenumberAtoms(mol, tuple(reversed(range(mol.GetNumAtoms()))))
        inputs += [smiles, Chem.MolToSmiles(reordered, canonical=False)]
    return inputs


@pytest.mark.current_only
@pytest.mark.parametrize("structures", [
    pytest.param((
        "CCCP(=O)(O)Cl", "CCP(=S)(OCC)OCC", "NP(=O)(OCC)OCC", "CCOB(O)CC",
        "CCC[As](=O)(OCC)OCC", "O=P(Cl)(Cl)OCCC", "CCNP(=O)(NCC)NCC", "CCO[Si](OCC)(OCC)OCC",
    ), id="P-67.1-mononuclear-acids"),
    pytest.param((
        "CCOP(=O)(OCC)OP(=O)(OCC)OCC", "OP(=O)(O)NP(=O)(O)O", "OS(=O)(=O)OS(=O)(=O)O",
        "OP(=O)(O)OP(=O)(O)OP(=O)(O)O",
    ), id="P-67.2-condensed-acids"),
    pytest.param((
        "CCCO.c1ccsc1", "CCN.O.O", "OC(=O)CC.c1ccc2ncccc2c1", "C1COCCO1.C1CCCCC1",
        "Clc1ccccc1.CCC#N", "CC(C)=O.Oc1ccc(Cl)cc1",
    ), id="P-14.8-adducts"),
    pytest.param((
        "[O+]1=CC=CS1", "[S+]1=CC=CC2=C1CCCC2", "c1ccc2[n+](c1)CCC2", "c1c[s+]c[nH]1",
        "Oc1cc(O)c2cc(O)c(-c3ccccc3)[o+]c2c1", "c1cc[n+]2c(c1)scc2",
        "Clc1ccc2c(c1)[o+]c1ccccc1c2", "CCc1cc[o+]c2ccccc12",
    ), id="P-73.3-ring-cations"),
    pytest.param((
        "[OH3+]", "[SeH3+]", "[NH4+].[Br-]", "[C-]#[C-].[K+].[K+]", "CCCC([O-])=N",
        "C1CCCC1C([O-])=N",
    ), id="P-72-P-73-small-ions"),
    pytest.param((
        "CCN(C)[SiH2]N", "C[Si](C)(N)O[Si](C)(C)N", "CC(C)[Ge](N)(N)CC", "O[SiH2][SiH2]O",
        "CCCSSSSO", "O[Se][Se]O", "CSSSS(=O)(=O)O", "C[Pb](C)(C)N(C)C",
    ), id="P-68-suffixes-on-hydrides"),
    pytest.param((
        "CNN(C)C(=O)N", "NC(=O)N=Nc1ccccc1", "NNC(=S)NNC", "CN=NC(=O)NN", "O=CN=NC",
        "CN(C)NC(=O)O", "NNNC(N)=O", "NNC#N",
    ), id="P-68.3-nitrogen-chains"),
    pytest.param((
        "O=C(O)c1ccc(N(C)NC(N)=O)cc1", "CNN(C)c1ccc(cc1)C#N", "OC(=O)CC[PH4]",
        "CCNN(CC)CCS(=O)(=O)O", "c1ccc2c(c1)cccc2N=Nc1ccc(O)cc1", "O=C(O)CNN=NC",
    ), id="P-68-hydride-prefixes"),
    pytest.param((
        "CCP(C)c1ccco1", "F[As](F)(F)(C)C", "CC[Sn](C)(C)Cl", "Cc1ccc(cc1)N=Nc1cccc(C)c1",
        "CCB(CC)c1cccs1",
    ), id="P-44.1.2-hydride-parents"),
    pytest.param((
        "c1ccc2c(c1)C=C[PH]2", "CB1OCCCO1", "O=C(O)C1C[SiH2]CC1", "C[As]1Cc2ccccc2C1",
        "C1=C2CCCC2=C[SiH2]1", "C1=Cc2c(o1)[SiH2]C=C2", "Clc1ccc2c(c1)c1ccccc1[Ge]2(C)C",
        "CC(=O)CC1CC[PH]CC1", "OC(=O)CC1Oc2ccccc2[SiH2]1",
    ), id="P-22.2-P-25-rarer-ring-elements"),
    pytest.param((
        "c1cc(C(=O)O)ccc1[Ge](C)(C)c1ccc(C(=O)O)cc1", "OC(=O)CP(c1ccccc1)CC(=O)O",
        "OC(=O)CP(CC(O)=O)c1ccc(cc1)P(CC(O)=O)CC(O)=O", "NNCCNN", "c1cc(P)ccc1P",
        "N#CCCP(CCC#N)CCC#N", "[PH2]COC[PH2]", "OC(=O)CNNCC(=O)O",
    ), id="P-15.3-heteroatom-linkers"),
    pytest.param((
        "CC(=O)OC[Ge](C)(C)C", "COC(=O)CCB1OCCO1", "CC(=O)O[Sn](C)(C)OC(C)=O",
        "O=C(O[Si](C)(C)C)O[Si](C)(C)C", "CC(=O)S[Sn](C)(C)C", "CCC(=O)OP1CCCC1",
        "CP(=O)(O[Si](C)(C)C)O[Si](C)(C)C",
    ), id="P-65.6.3-rarer-element-esters"),
    pytest.param((
        "OB(O)CC(C)(Cl)CB(O)O", "OP(=O)(O)C(O)(CCN)P(=O)(O)O", "OB(O)c1ccc(C)c(B(O)O)c1",
        "S=P(Cl)(Cl)CP(=O)(Cl)Cl", "OB(O)CCC(C)CB(O)O", "OP(=O)(O)C(Cl)(Cl)P(=O)(O)O",
    ), id="P-15.3-equal-noncarbon-acids"),
    pytest.param((
        "C[SiH2]C[SiH2]CO[SiH2]COC=C", "C[SH2]CCOCCSCCSC", "CC[SiH2]COC[SiH2]COCC",
    ), id="P-51.4-rarer-element-chains"),
    pytest.param((
        "OC(=O)CC[SiH2]CC(O)=O", "Oc1ccc(cc1)Pc1cccc(O)c1", "OC(=O)CP(C)C(C)C(O)=O",
        "OCC[Si](C)(C)C", "CC(=S)CP(C)C", "[Se]=C=NCCC(=O)O", "CN=[SiH]CCO",
    ), id="P-44.1.1-senior-suffix-on-carbon"),
    pytest.param((
        "CC(=O)N=Nc1ccccc1", "CSS[Se]C(=O)CC", "O=C([SiH3])CC", "O=C(N=NC)N=NC",
        "CCCS(=O)(=O)S(=O)(=O)c1ccccc1", "CCOS(=O)OS(=O)OCC", "C[Se](=O)(=O)[Se](=O)(=O)CC",
    ), id="P-64.3-pseudoketones"),
    pytest.param((
        "CC(=O)N[Si](C)(C)C", "CCC(=O)N(C)[Si](C)(C)C", "O=C(c1ccccc1)N[Ge](C)(C)C", "O=CN(C)B(C)C",
        "NC(=O)CNP(C)C", "O=C(C1CCCC1)N[Sn](C)(C)C",
    ), id="P-66.1-rarer-elements-on-amides"),
    pytest.param((
        "NS(=O)(=O)OCC(=O)O", "CNS(=O)(=O)OCCC(=O)O", "CN(C)S(=O)(=O)NCCC(=O)O",
        "COS(=O)(=O)NCC(=O)O", "OC(=O)c1ccc(OS(N)(=O)=O)cc1",
    ), id="P-65.3.2-sulfamoyl"),
    pytest.param((
        "CC(=O)C(N=NC)=NNC", "OCC(N=NC)=NNC", "O=C(C=NN(C)C)C=NN(C)C", "CC(=O)CC(C)=NN",
        "CC(C)=NN=C1CCCC(C1)C(=O)O", "CN(C)C(=[Se])NN=C(C)CC(=O)O", "CN=NC(CC(=O)O)=NNC",
    ), id="P-68.3.1-hydrazinylidene-prefixes"),
    pytest.param((
        "C[Pb](C)(C)CC[Bi](C)C", "CC(C)([Pb](C)(C)C)P(C)C", "[SiH3]CCOCC[SiH3]",
        "CC[SiH2][SiH2]C[SiH2][SiH2]CC", "PCCSCCP", "C[Si](C)(C)O[Si](C)(C)CC",
        "CC(=O)[Se]OSC", "CC(=[Se])SOSCC",
    ), id="P-44.1.2-rarer-element-order-and-linkers"),
])
def test_heteroatom_names_survive_naming(naming, assert_graphs, structures):
    if naming.mode != "full":
        pytest.skip("heteroatom classes are a comprehensive-mode contract")
    inputs = _with_reordering(structures)
    names = naming.names(inputs)
    assert all(names)
    # Both atom orders of one structure must lead to one name.
    assert names[::2] == names[1::2]
    assert_graphs(inputs, names, raw_only=True)
