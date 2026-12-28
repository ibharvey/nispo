"""Senior anions, cations and acids give the parent of ions, large rings and metal compounds (P-41, P-44, P-69, P-72 to P-74)."""
import re

import pytest


FAMILIES = {
    "acyl-phosphates-and-phosphate-esters": (
        "CCC(=O)OP(=O)([O-])[O-]", "OCC(=O)OP(=O)([O-])[O-]", "O=C(OP(=O)([O-])[O-])c1ccccc1",
        "[O-]P(=O)([O-])OCCCCOP(=O)([O-])[O-]", "[O-]P1(=O)OCCO1", "[O-]P1(=O)OCCCO1",
        "CC(=O)OCCOP(=O)([O-])OP(=O)([O-])OC"),
    "diazonium": (
        "N#[N+]CC(=O)NC", "N#[N+]CC(=O)OCC", "N#[N+]CC(=O)c1ccccc1", "N#[N+]c1ccc(C(=O)NC)cc1",
        "N#[N+]CC(=O)NCC(=O)NCC(=O)OC"),
    "guanidinium": (
        "NC(=[NH2+])NCCCCNC(N)=[NH2+]", "NC(=[NH2+])Nc1ccc(NC(N)=[NH2+])cc1", "NC(=[NH2+])NC1CCCCC1O"),
    "imidates-and-ring-anions": (
        "ON=C([S-])CCC", "[O-]C1=NCCC1", "[O-]c1ccc(-c2ccccn2)cc1", "O=C1[N-]C(=O)CN1N=Cc1ccco1",
        "O=C1[N-]C(=O)CC1"),
    "olates-of-onium-rings": (
        "[O-]c1cc([O-])c2cc(Oc3ccccc3)c(-c3ccccc3)[o+]c2c1", "C[n+]1cc([O-])cc([O-])c1",
        "[O-]c1ccc2cc(-c3ccccc3)c(C)[o+]c2c1"),
    "sulfates": (
        "[O-]S(=O)(=O)OCCOS(=O)(=O)[O-]", "[O-]S(=O)(=O)OC1CCCCC1OS(=O)(=O)[O-]",
        "CC(=O)OC1CCC(OS(=O)(=O)[O-])C(OS(=O)(=O)[O-])C1", "CC(C)=NOS(=O)(=O)[O-]", "CNOS(=O)(=O)O",
        "CC/C(C)=N/OS(=O)(=O)[O-]"),
    "partly-saturated-onium-arms": (
        "C1=C[NH+](CCOS(=O)(=O)[O-])CCC1", "C1=C[NH+](CCC(=O)[O-])CCC1",
        "NC(=O)C1=C[NH+](CCOP(=O)([O-])OP(=O)([O-])OC)CCC1"),
    "diester-anion-beside-a-senior-anion": (
        "CCOP(=O)([O-])OCCS(=O)(=O)[O-]", "C[n+]1ccccc1CCOP(=O)([O-])OCCC(=O)[O-]",
        "CCOP(=O)([O-])OCCNS(=O)(=O)c1ccccc1S(=O)(=O)[O-]"),
    "several-carboxylates": (
        "[O-]C(=O)CCC([NH3+])C(=O)NC(CC(=O)[O-])C(=O)NCC(=O)[O-]", "OC(=O)C(O)C1CCCNC1C(=O)O",
        "OC(=O)CCc1ccccc1C(=O)O", "O=C([O-])CCc1ccccc1C(=O)[O-]"),
    "esters-of-thio-condensed-acids": (
        "COP(=O)(O)OP(=O)(O)OP(O)(O)=S", "COP(=O)(O)OP(=S)(O)OP(O)(O)=O", "COP(=S)(O)OP(=O)(O)OP(O)(O)=O",
        "COP(=O)([O-])OP(=O)([O-])OP([O-])([O-])=S", "COP(=O)([O-])OP([O-])([O-])=S", "COP([O-])(=S)OP([O-])([O-])=O",
        "COP(=O)([O-])OP([O-])([O-])=[Se]", "CSP(=O)(O)OP(O)(=O)OP(O)(O)=O", "COP(=S)(OC)OP(O)(O)=O"),
    "isocyanides-of-chalcogenides": (
        "[C-]#[N+][Se-]", "[C-]#[N+][S-]", "[C-]#[N+][O-]", "[C-]#[N+][Te-]", "N#C[Se-]", "N#C[S-]", "N#C[Te-]"),
    "thiolates-beside-thioethers": (
        "[O-]c1ccccc1Sc1ccccc1[S-]", "[O-]c1ccc(SCC[S-])cc1", "[S-]CCSCCC(=O)[O-]", "[S-]c1ccccc1Sc1ccccc1C(=O)[O-]",
        "[O-]c1ccccc1SSc1ccccc1[S-]", "O=C([O-])CN(CC[S-])CC[S-]", "O=C([O-])CC(C[S-])C[S-]", "[O-]c1ccc(CCS)cc1",
        "O=C([O-])c1ccccc1CSC(=O)C[S-]", "[O-]c1ccccc1Sc1ncccc1[S-]", "[O-]c1ccccc1Sc1ccccc1[Se-]"),
    "rings-with-hydride-ylidenes": ("OC(c1ccccc1)C1CCC(=P)O1", "OCC1CCC(=P)CC1"),
    "fused-and-bridged-rings": (
        "c1ccc2nc3c4cccnc4c4ncccc4c3nc2c1", "c1ccc2nc3c4cccnc4c4cccnc4c3nc2c1",
        "O=P(O)(OC)OCC(COCCC1CCC2C(C1)C1C3CCC3C21)OCCC1CCC2C(C1)C1C3CCC3C21"),
    "one-ligand-metals": ("[Hg]c1ccc(C(=O)[O-])cc1", "C[Hg]", "[Hg]c1ccc(S(=O)(=O)[O-])cc1", "CC[Zn]"),
}


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_structures_round_trip(assert_roundtrips, family):
    assert_roundtrips(FAMILIES[family])


@pytest.mark.full_only
@pytest.mark.parametrize("family", FAMILIES)
def test_order_of_atoms_does_not_change_the_name(naming, family):
    from rdkit import Chem

    turned = []
    for structure in FAMILIES[family]:
        mol = Chem.MolFromSmiles(structure)
        order = list(range(mol.GetNumAtoms()))[::-1]
        turned.append(Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False))
    assert naming.names(FAMILIES[family]) == naming.names(turned)


@pytest.mark.full_only
def test_anions_outrank_esters_and_cations(naming):
    """P-41: the anionic class is the suffix or class word; esters, amides and cationic groups are prefixes."""
    for family in ("acyl-phosphates-and-phosphate-esters", "sulfates", "several-carboxylates",
                   "diester-anion-beside-a-senior-anion", "olates-of-onium-rings"):
        for structure, name in zip(FAMILIES[family], naming.names(FAMILIES[family])):
            assert "-]" not in structure or re.search(r"(?:ate|ate\))$", name), (structure, name)


@pytest.mark.full_only
def test_acyl_phosphate_anions_are_phosphonates(naming):
    """P-67.3.1: the anhydride ion with a carboxylic acid takes the acyloxy prefix, like its neutral acid."""
    for name in naming.names(FAMILIES["acyl-phosphates-and-phosphate-esters"][:3]):
        assert name.endswith("oxy)phosphonate") or name.endswith("oxy]phosphonate"), name


@pytest.mark.full_only
def test_lone_diazonium_group_is_the_suffix(naming):
    """P-73.2.2.3 and P-41: a cation is senior to every ester, amide and ketone."""
    assert all(name.endswith("diazonium") for name in naming.names(FAMILIES["diazonium"]))


@pytest.mark.full_only
def test_equal_guanidinium_ions_are_multiplied(naming):
    """P-15.3 and P-73.1.2: two equal cations on a symmetrical link share one parent; a carboxylate stays senior."""
    chain, ring, single = naming.names(FAMILIES["guanidinium"])
    assert chain.endswith("bis(guanidinium)") and ring.endswith("bis(guanidinium)")
    assert single.endswith("guanidinium") and "bis" not in single
    assert naming.names(("NC(=[NH2+])NCCCC([NH3+])C(=O)[O-]",))[0].endswith("ate")


@pytest.mark.full_only
def test_multiplied_sulfate_is_not_a_disulfate(naming):
    """P-16.3.6: 'disulfate' is the ion of disulfuric acid."""
    several, one = naming.names(("[O-]S(=O)(=O)OCCOS(=O)(=O)[O-]", "[O-]S(=O)(=O)OS(=O)(=O)[O-]"))
    assert several.endswith("bis(sulfate)") and "bis" not in one


@pytest.mark.full_only
def test_oxygen_sulfonated_hydroxylamines_have_that_parent(naming):
    """P-68.3.1.1.1.4: N-O-SO3H is a hydroxylamine-O-sulfonic acid, C-O-SO3H stays a hydrogen sulfate."""
    names = naming.names(("CC(C)=NOS(=O)(=O)[O-]", "CNOS(=O)(=O)O", "CCOS(=O)(=O)O"))
    assert names[0].endswith("hydroxylamine-O-sulfonate") and names[1].endswith("hydroxylamine-O-sulfonic acid")
    assert "hydroxylamine" not in names[2]


@pytest.mark.full_only
def test_ring_that_bears_the_acid_is_senior_to_a_chain_acid(naming):
    """P-44.1.2.2 and P-65.1.2.2.2: with as many acid groups the ring is the parent, and an amino acid keeps its name."""
    ring, benzene = naming.names(("OC(=O)C(O)C1CCCNC1C(=O)O", "OC(=O)CCc1ccccc1C(=O)O"))
    assert ring.endswith("piperidine-2-carboxylic acid") and benzene.endswith("benzoic acid")


@pytest.mark.full_only
def test_metal_with_one_organyl_ligand_is_the_centre(naming):
    """P-69.2.1 and P-69.2.3: the metal is named last; beside sulfur it stays a prefix."""
    names = naming.names(FAMILIES["one-ligand-metals"])
    assert all(name.endswith(("mercury", "zinc")) and "mercurio" not in name for name in names), names


@pytest.mark.full_only
def test_ionic_ligand_of_a_carbon_radical_is_cited(naming):
    """P-75.4: the substituents of the radical centre keep the charge. OPSIN reads no such radicals."""
    from rdkit import Chem

    from nispo.charge_words import drops_charge
    for structure, name in zip(radicals := ("[S-][C]=S", "[O-][C]=[N-]"), naming.names(radicals)):
        assert name.endswith("yl") and not drops_charge(Chem.MolFromSmiles(structure), name), (structure, name)


@pytest.mark.full_only
def test_esters_of_different_phosphorus_atoms_have_different_names(naming):
    """P-67.2.5.2: the locant of the ester oxygen tells alpha-, beta- and gamma-thiotriphosphates apart."""
    for ions in (("COP(=O)(O)OP(=O)(O)OP(O)(O)=S", "COP(=O)(O)OP(=S)(O)OP(O)(O)=O", "COP(=S)(O)OP(=O)(O)OP(O)(O)=O"),
                 ("COP(=O)([O-])OP([O-])([O-])=S", "COP([O-])(=S)OP([O-])([O-])=O"),
                 ("CSP(=O)(O)OP(=O)(O)OP(O)(O)=O", "O=P(O)(O)OP(SC)(=O)OP(O)(O)=O")):
        assert len(set(naming.names(ions))) == len(ions)
    assert "^" not in naming.names(("COP(=O)(O)SP(O)(O)=O",))[0]


@pytest.mark.full_only
def test_symmetrical_inositols_state_their_pseudoasymmetric_centres(naming):
    """P-91.2.1.2 and P-93.5.2.3: r and s for the centres on the mirror plane."""
    name, = naming.names(("[NH3+][C@@H]1[C@@H](O)[C@H](O)[C@@H](OP(=O)([O-])[O-])[C@H](O)[C@H]1O",))
    assert name.endswith("cyclohexyl phosphate") and len(re.findall(r"\d[rs]\b", name)) == 2, name


@pytest.mark.full_only
def test_acylamino_end_belongs_to_the_acid_chain(assert_graphs, naming):
    """P-44.3.2: a configured arm on nitrogen does not shorten the chain to one with a carbamoyl prefix."""
    structures = ("[NH3+][C@@H](CCC(=O)N[C@@H](C)C(=O)NCC(=O)[O-])C(=O)[O-]", "N[C@@H](CCC(=O)N[C@@H](C)C(=O)NCC(=O)O)C(=O)O",
                  "N[C@@H](CCC(=O)N[C@@H](CS[Se]C)C(=O)NCC(=O)O)C(=O)O")
    names = naming.names(structures)
    assert_graphs(structures, names)
    assert all(re.search(r"oxopentano(?:ate|ic acid)$", name) for name in names), names
