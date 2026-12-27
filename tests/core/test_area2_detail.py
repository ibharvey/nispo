"""Ions, acyl prefixes and enclosing marks where a writer could lose the senior class.

The structures were drawn for these tests. Every family is read back by the
parser unless it uses a word the parser lacks; the assertions state the rule
that decides the parent, the prefix or the order of citation.
"""

import re

import pytest

READ_BACK = {
    "diazonium-beside-ammonium": (
        "CC[N+](C)(C)c1ccc([N+]#N)c(C)c1", "CC(C)[NH2+]c1cccc([N+]#N)c1", "C[N+](C)(C)CCCc1ccc([N+]#N)cc1",
        "CC[N+]1(C)CCC(CC1)c1ccc([N+]#N)cc1", "OC(=O)c1cc([N+]#N)ccc1[N+](C)(C)CC", "CC[n+]1ccc(cc1)-c1cccc([N+]#N)c1"),
    "diazonium-on-a-cationic-ring": (
        "CC[n+]1cccc([N+]#N)c1", "CC[n+]1cc(Cl)cc([N+]#N)c1", "CC[n+]1cccc2cc([N+]#N)ccc12"),
    "diazonium-beside-phosphorus-and-sulfur-cations": (
        "CC[S+](C)c1ccc([N+]#N)cc1", "CC[P+](C)(C)c1cccc([N+]#N)c1", "C[S+](C)CCc1ccc([N+]#N)c(Br)c1"),
    "two-unlike-ammonium-centres": (
        "CC[NH+](C)c1ccc([N+](C)(C)C)cc1", "CC[N+](CC)(CC)C1CCC([N+](C)(C)C)CC1", "C[NH2+]c1ccc(cc1)-c1cccc([N+](C)(C)C)c1",
        "C[N+](C)(C)CCCC[NH+](CC)CC", "CC[N+](CC)(CC)CCC[N+](C)(C)C", "C[NH2+]c1ccc([N+](C)(C)C)c(F)c1"),
    "partly-ionized-phosphate-esters": (
        "[NH3+]CC(O)COP(=O)([O-])O", "Cc1sc[n+](CC)c1CCOP(=O)(O)OP(=O)([O-])O", "CC[n+]1cccc(COP(=O)(O)OP(=O)([O-])O)c1",
        "CC[n+]1ccc(CCOP(=O)(O)OP(=O)(O)OP(=O)([O-])O)cc1", "[NH3+]CCCOP(=O)(O)OP(=O)([O-])OCC1OCCC1O"),
    "onium-arms-of-phosphate-esters": (
        "CC[S+](C)CCOP(=O)([O-])O", "CC[P+](C)(C)CCCOP(=O)([O-])O", "C[S+](C)CC(O)COP(=O)([O-])[O-]", "C[S+](C)c1cccc(OP(=O)([O-])O)c1"),
    "phosphonates-of-cations": (
        "CC[n+]1cccc(CCP(=O)([O-])OC)c1", "[NH3+]CCCP(=O)([O-])OCC", "CC[n+]1ccccc1COP(=O)([O-])CC", "[NH3+]CC(C)P(=O)([O-])O"),
    "prenyl-phosphates-of-sugars": (
        "CC(C)=CCOP(=O)([O-])OP(=O)([O-])OC1OC(CO)C(O)C(O)C1NC(C)=O", "CC(C)=CCC/C(C)=C/COP(=O)(O)OP(=O)(O)OC1OC(C)C(O)C(O)C1O"),
    "acid-end-of-an-acyl-chain": (
        "OC(=O)CCCC(NC(=O)CN)C(=O)N1CCCC1C(=O)O", "OC(=O)CC[C@H](NC(=O)[C@@H](N)CO)C(=O)N1CCCC[C@H]1C(=O)O",
        "OC(=O)/C=C/C(=O)N1CCC(CC1)C(=O)O", "OC(=O)C#CC(=O)N1CCCCC1C(=O)O", "[O-]C(=O)CC(NCC)C(=O)N1CCCC1C(=O)[O-]",
        "[O-]C(=O)CC[C@H](NC(=O)C[NH3+])C(=O)N1CCC[C@H]1C(=O)[O-]", "OC(=O)C(C)CC(NC(=O)CC)C(=O)N1CCCC1C(=O)O"),
    "imino-carbon-of-an-acid-chain": (
        "OCC([NH3+])CC(=[NH2+])CC(=O)[O-]", "CC(=[NH2+])CC(=O)[O-]", "CC(O)C(=[NH2+])CC(=O)[O-]", "[NH2+]=C(CCO)C(=O)[O-]"),
    "nitro-and-cyanoguanidine-arms": (
        "N#C/N=C(\\NCCOC)NCCC(=O)O", "O=[N+]([O-])N=C(N)NCCCC(NC(=O)CC)C(=O)N", "N#CN=C(NC)NCCNC(=O)c1ccc(Cl)cc1",
        "O=[N+]([O-])/N=C(\\NC)NCC[C@H](C)C(=O)O", "N#CN=C(N)NC1CCC(CC1)C(=O)O"),
    "guanidines-with-a-group-on-nitrogen": (
        "CCNC(=N[N+](=O)[O-])NCc1ccco1", "CN/C(=N\\[N+](=O)[O-])NCC1CCCO1", "NC(=N[N+](=O)[O-])NCCOC", "CNC(=NO)NCc1ccc(F)cc1",
        "CN(C)C(=N[N+](=O)[O-])NCc1ccccc1"),
    "configured-imidamide-arms": (
        "CC/N=C(\\C)NCCC(=O)O", "C/N=C(\\CC)Nc1cccc(C(=O)O)c1", "C/N=C(\\c1ccccc1)NCCCC(=O)O"),
}
PRINCIPAL = {
    "diazonium-beside-ammonium": r"(?:aminium|anilinium|\d-ium)$",
    "diazonium-on-a-cationic-ring": r"-ium-\d-diazonium$",
    "diazonium-beside-phosphorus-and-sulfur-cations": r"benzene-1-diazonium$",
    "two-unlike-ammonium-centres": r"bis\(aminium\)$",
    "partly-ionized-phosphate-esters": r"yl[)\]}]* (?:di|tri)?hydrogen (?:di|tri)?phosphate$",
    "onium-arms-of-phosphate-esters": r"yl (?:hydrogen )?phosphate$",
    "phosphonates-of-cations": r"(?:^| )(?:ethyl|[(\[].+[)\]])phosphonate$",
    "prenyl-phosphates-of-sugars": r"[)\]] (?:dihydrogen )?diphosphate$",
    "acid-end-of-an-acyl-chain": r"carboxyl(?:ic acid|ate)$",
    "imino-carbon-of-an-acid-chain": r"^(?!.*imino)(?=.*azaniumylidene).*(?:but|pent|hex)anoate$",
    "nitro-and-cyanoguanidine-arms": r"carbamimidoyl.*(?:acid|amide)$",
    "guanidines-with-a-group-on-nitrogen": r"N\W\W?-(?:nitro|hydroxy).*guanidine$",
    "configured-imidamide-arms": r"\(E\)-N\W-.*imidamido.*acid$",
}


@pytest.mark.full_only
@pytest.mark.parametrize("structures", READ_BACK.values(), ids=READ_BACK)
def test_name_reads_back(naming, assert_graphs, structures):
    assert_graphs(structures, naming.order_invariant_names(structures), raw_only=True)


@pytest.mark.full_only
@pytest.mark.parametrize("family", PRINCIPAL)
def test_parent_has_the_senior_group(naming, family):
    """P-41, P-65.1.2.2.3, P-66.4.1, P-72.7 and P-73.7: the parent and the prefixes beside it."""
    for name in naming.names(READ_BACK[family]):
        assert re.search(PRINCIPAL[family], name), name
        assert not re.search(r"diazonio(?!u)|(\d)-(?:hydroxy|oxido)-\1-oxo", name), name


@pytest.mark.full_only
def test_protonated_oxygen_of_a_diphosphate_needs_no_place(naming):
    """P-65.6.2.3.2: 'hydrogen' tells no oxygen atom apart, so the parser may put it on another one."""
    names = naming.names(("CC[n+]1cccc(COP(=O)([O-])OP(=O)([O-])O)c1", "CC[n+]1cccc(COP(=O)(O)OP(=O)([O-])[O-])c1"))
    assert names[0] == names[1] and names[0].endswith("yl)methyl hydrogen diphosphate")


@pytest.mark.full_only
def test_phosphonoyl_prefix_with_an_anionic_ligand(naming):
    """P-67.1.4.1.1.5: -PH(O)(O-) and its analogues take the acyl prefix. The parser lacks these words."""
    names = naming.names(("[O-][PH](=O)CCCC(=O)[O-]", "[O-][PH](=O)Cc1ccc(C(=O)[O-])cc1", "[S-][PH](=O)CCC(=O)[O-]", "O[PH](=O)CCCC(=O)O"))
    assert all("phosphono" in name and "phosphanyl" not in name for name in names), names
    assert all(re.search(r"o(?:ate|ic acid)$", name) for name in names), names


@pytest.mark.full_only
@pytest.mark.parametrize("structure", ("Oc1ccc2c(c1)c1ccccc1oc2=O", "Oc1ccc2c(c1)c(=O)oc1ccccc12"))
def test_assembly_of_a_component_with_brackets_stands_in_square_brackets(naming, structure):
    """P-16.5.2.1: the marks around the assembly are square brackets though its component has a pair of its own."""
    from rdkit import Chem

    unit = Chem.MolFromSmiles(structure)
    host = next(n.GetIdx() for carbon, _oxygen in unit.GetSubstructMatches(Chem.MolFromSmarts("c[OX2H]"))
                for n in unit.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() == 6 and n.GetTotalNumHs())
    pair = Chem.RWMol(Chem.CombineMols(unit, unit))
    pair.AddBond(host, host + unit.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(pair)
    name, = naming.names((Chem.MolToSmiles(pair),))
    assert re.search(r"\[\d+,\d+\W-bi[a-z]+\[[a-z,]+\][a-z\]\[\d]+\]", name) and "(bi" not in name, name


@pytest.mark.full_only
def test_isotopic_letter_locants_go_before_numbers(naming):
    """P-14.3.5: O, N and the like stand before the numbers in an isotopic descriptor."""
    names = naming.names(("[2H]OC(=O)CC([2H])([2H])[2H]", "[2H]OC([2H])([2H])C([2H])C", "[2H]OC(=O)C([2H])([2H])CC"))
    mixed = [found for name in names for found in re.findall(r"\(([^()]*,[^()]*)-\d*2H", name.replace("<sup>", ""))]
    assert mixed and all(re.match(r"[A-Z]", row) or not re.search(r"[A-Z]", row) for row in mixed), names


@pytest.mark.full_only
@pytest.mark.parametrize("structure, bare", (
    ("[NH2+]=C(CC(O)CO)C(=O)[O-]", "azaniumylidene"), ("[O-]S(=O)(=O)OCCCC(=O)[O-]", "sulfonatooxy")))
def test_simple_ionic_prefix_has_only_the_marks_it_needs(naming, structure, bare):
    """P-16.5.1.1: behind its own locant a simple prefix has none, and a compound prefix has one pair."""
    name, = naming.names((structure,))
    assert bare in name and f"[({bare[:-3]})oxy]" not in name and f"({bare})-" not in name


@pytest.mark.full_only
def test_large_esters_of_diphosphoric_acid_keep_their_class(naming, assert_graphs):
    """P-41 and P-67.1.3.2: the size of the organyl groups does not change the class.

    The parser takes the long prenyl ester only."""
    hexose = "OC%{0}OC(CO)C(O)C({1})C%{0}O"
    chain = "O"
    for ring in range(10, 24):
        chain = hexose.format(ring, chain)
    glycan = "CC(C)=CCC/C(C)=C/COP(=O)(O)OP(=O)(O)" + chain
    prenyl = "CC(C)=CCC" + "/C(C)=C/CC" * 9 + "/C(C)=C/COP(=O)([O-])OP(=O)([O-])OC1OC(CO)C(O)C(O)C1NC(C)=O"
    names = naming.names((glycan, prenyl))
    assert names[0].endswith("yl] dihydrogen diphosphate") and names[1].endswith("yl] diphosphate"), names
    assert_graphs((prenyl,), names[1:], raw_only=True)
