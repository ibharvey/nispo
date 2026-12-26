"""Broader selection inventory with explicit ion and S/P functional sites.

This inventory is opt-in for the complete-parent selector. Existing bounded
renderers keep their eligibility. Unknown charged or S/P motifs decline rather
than acquiring the rank of an unrelated neutral function.
"""

from .molecule_iteration import iter_atoms
from .functional_inventory import CharacteristicGroup, _inventory, functional_inventory
from .molecule_cache import mol_cache_get, mol_cache_set
from .sulfur_selection import sulfonamide_n_sites, sulfonamide_ylidene_root


_CHALCOGENS = (16, 34, 52)


def selection_inventory(mol):
    cached = mol_cache_get(mol, "selection_inventory")
    if cached is None:
        ordinary = functional_inventory(mol)
        if not ordinary.supported:
            ordinary = _inventory(mol, extended=True)
            if not ordinary.supported:
                from .ring_parents import without_ring_hydride_atoms

                plain = without_ring_hydride_atoms(mol)
                if plain is not None:
                    ordinary = functional_inventory(plain)
                    ordinary = ordinary if ordinary.supported else _inventory(plain, extended=True)
            if not ordinary.supported:
                ordinary = (_beside_sulfur_imide(mol) or _beside_chalcogen_amide(mol)
                            or _beside_thiocarbonic_ester(mol) or beside_ring_sulfonyl_link(mol)
                            or _beside_isocyanate(mol) or ordinary)
            if ordinary.principal and all(g.kind == 'sulfamide' for g in ordinary.principal):
                linked = beside_ring_sulfonyl_link(mol)
                ordinary = linked if linked is not None and linked.principal else ordinary
            ordinary = _without_ring_sulfonamides(mol, ordinary)
        cached = mol_cache_set(mol, "selection_inventory", ordinary)
    return cached


def _beside_sulfur_imide(mol):
    """The inventory of a molecule whose senior group is not its S(=NH) group, or None.

    The imidic sulfur groups rank just below their oxygen analogues (P-41), so
    the analogue shows whether another group is senior to them.
    """
    from rdkit import Chem

    query = Chem.MolFromSmarts('[SX3,SX4;v4,v6;!R;+0]=[NX2H1;+0]')
    pairs = mol.GetSubstructMatches(query)
    if not pairs:
        return None
    copy = Chem.RWMol(mol)
    for _sulfur, nitrogen in pairs:
        atom = copy.GetAtomWithIdx(nitrogen)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
        atom.SetAtomicNum(8)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return None
    found = selection_inventory(plain)
    sulfurs = {sulfur for sulfur, _nitrogen in pairs}
    if not found.supported or not found.principal or any(g.center in sulfurs for g in found.principal):
        return None
    return found


def _beside_isocyanate(mol):
    """The inventory of a molecule with OCH2F for its N=C=O and N=C=S groups, or None.

    Isocyanates and their chalcogen analogues are named by prefixes only (P-61.8), as an ether is.
    """
    from rdkit import Chem

    found = mol.GetSubstructMatches(Chem.MolFromSmarts('[#6;!$([#6]=[!#6])][NX2;!R;+0]=[CX2;+0]=[O,S,Se,Te;X1;+0]'))
    if not found:
        return None
    copy = Chem.RWMol(mol)
    for owner, nitrogen, carbon, chalcogen in found:
        copy.GetAtomWithIdx(nitrogen).SetAtomicNum(8)
        copy.GetAtomWithIdx(chalcogen).SetAtomicNum(9)
        copy.GetBondBetweenAtoms(nitrogen, carbon).SetBondType(Chem.BondType.SINGLE)
        copy.GetBondBetweenAtoms(carbon, chalcogen).SetBondType(Chem.BondType.SINGLE)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return None
    inventory = selection_inventory(plain)
    return inventory if inventory.supported else None


def beside_ring_sulfonyl_link(mol):
    """The inventory of a molecule without its SO2 or SO groups between two ring nitrogen atoms, or None.

    Such a group is a linking prefix, as in 1-(1H-imidazole-1-sulfonyl)-1H-indole (P-63.6, P-65.3.2.2.2).
    """
    from .ring_parents import without_sulfonyl_between_rings

    plain = without_sulfonyl_between_rings(mol)
    found = selection_inventory(plain) if plain is not None else None
    return found if found is not None and found.supported else None


def _without_ring_sulfonamides(mol, found):
    """A sulfonyl group on a ring nitrogen has no amide suffix; it is a sulfonyl prefix.

    P-64.1.2.1 treats an acyl group on a ring nitrogen as a 'hidden amide',
    outside the amide class, and so the sulfonyl group cannot outrank others. Alone, it is left to its own writers.
    """
    from dataclasses import replace

    kept = [i for i, g in enumerate(found.groups)
            if g.kind != 'sulfonamide' or not mol.GetAtomWithIdx(g.ligand).IsInRing()]
    if found.supported and found.groups and not kept and any(
            mol.GetAtomWithIdx(g.ligand).GetIsAromatic() for g in found.groups):
        return replace(found, groups=(), supported=False)
    if not found.supported or not kept or len(kept) == len(found.groups):
        return found
    facts = found.source_group_facts
    return replace(found, groups=tuple(found.groups[i] for i in kept),
                   source_group_facts=(tuple(facts[i] for i in kept)
                                       if len(facts) == len(found.groups) else facts))


def _sulfonylamidine_nitrogens(mol, sulfur, carbon, double_o, nitrogen, neighbors):
    """The nitrogens that a sulfonyl or sulfamoyl prefix on an imidamide N owns, or None."""
    if len(double_o) != 2 or len(neighbors) != 4 or (len(carbon), len(nitrogen)) not in {(1, 1), (0, 2)}:
        return None
    for imino in nitrogen:
        atom = mol.GetAtomWithIdx(imino)
        if atom.IsInRing() or atom.GetDegree() != 2 or atom.GetFormalCharge() or atom.GetTotalNumHs():
            continue
        center = next(n for n in atom.GetNeighbors() if n.GetIdx() != sulfur)
        if (center.GetAtomicNum() != 6 or center.IsInRing()
                or mol.GetBondBetweenAtoms(imino, center.GetIdx()).GetBondTypeAsDouble() != 2):
            continue
        others = [n for n in center.GetNeighbors() if n.GetIdx() != imino]
        if (sorted(n.GetAtomicNum() for n in others) in ([7], [6, 7])
                and all(n.GetAtomicNum() != 7 or n.GetTotalValence() == 3 and not n.IsInRing()
                        and not n.GetFormalCharge() for n in others)):
            return [i for i in nitrogen if i != imino]
    return None


def _beside_chalcogen_amide(mol):
    """The inventory of a molecule with an oxygen group senior to its C(=S)N groups, or None.

    P-43.1 ranks a thioamide or thiourea (and Se, Te analogues) directly below
    the group whose oxygen it replaces, so the oxygen analogue supplies every
    other comparison. A molecule whose senior group is itself one of these
    analogues is left to its own writers.
    """
    if not any(atom.GetAtomicNum() in _CHALCOGENS and atom.GetDegree() == 1 for atom in iter_atoms(mol)):
        return None
    from dataclasses import replace
    from rdkit import Chem
    from .functional_class_queries import chalcogen_amide_query, chalcogen_lactam_query
    from .group_priority import FunctionalReplacementFacts

    sites = {carbon: chalcogen for chalcogen, carbon, _nitrogen
             in (*mol.GetSubstructMatches(chalcogen_amide_query(Chem)),
                 *mol.GetSubstructMatches(chalcogen_lactam_query(Chem)))}
    if not sites or any(mol.GetAtomWithIdx(i).GetIsotope() for i in sites.values()):
        return None
    if any(sum(n.GetAtomicNum() in _CHALCOGENS and not (n.IsInRing() and mol.GetAtomWithIdx(carbon).IsInRing())
               for n in mol.GetAtomWithIdx(carbon).GetNeighbors()) != 1 for carbon in sites):
        return None  # A dithiocarbamate is an ester, not an amide; a ring sulfur atom belongs to the heterocycle.
    copy = Chem.RWMol(mol)
    for chalcogen in sites.values():
        copy.GetAtomWithIdx(chalcogen).SetAtomicNum(8)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return None
    found = selection_inventory(plain)
    if not found.supported or len(found.source_group_facts) != len(found.groups):
        return None
    families = {'amide': 'carboxylic', 'urea': 'carbonic'}
    facts = []
    for group, fact in zip(found.groups, found.source_group_facts):
        if fact is not None and group.kind in families:
            number = mol.GetAtomWithIdx(sites[group.center]).GetAtomicNum() if group.center in sites else 8
            fact = replace(fact, replacement=FunctionalReplacementFacts(
                families[group.kind], (*(int(number == z) for z in (8, *_CHALCOGENS)), 0, 0),
                (0, 0, 0, 0), (0, 0, 0, 0)))
        facts.append(fact)
    found = replace(found, source_group_facts=tuple(facts))
    if not found.principal or any(g.center in sites for g in found.principal):
        return None
    return found


def _beside_thiocarbonic_ester(mol):
    """The inventory of a molecule with a group senior to its thiocarbonic esters, or None.

    P-41 ranks esters, those of carbamic and carbonic acids with S, Se or Te
    included, below every acid. A senior acid therefore keeps its suffix, and
    the oxygen analogue shows it.
    """
    from rdkit import Chem

    if not any(atom.GetAtomicNum() in _CHALCOGENS for atom in iter_atoms(mol)):
        return None
    query = Chem.MolFromSmarts('[CX3;!R;+0](=[O,S,Se,Te;D1;+0])([O,S,Se,Te;D2;+0][#6])[N,O,S,Se,Te;+0]')
    sites = {}
    for carbon, *arms in mol.GetSubstructMatches(query, uniquify=False):
        for i in (arms[0], arms[1], arms[3]):
            if mol.GetAtomWithIdx(i).GetAtomicNum() in _CHALCOGENS:
                sites[i] = carbon
    if not sites or any(mol.GetAtomWithIdx(i).GetIsotope() for i in sites):
        return None
    copy = Chem.RWMol(mol)
    for i in sites:
        copy.GetAtomWithIdx(i).SetAtomicNum(8)
    plain = copy.GetMol()
    if Chem.SanitizeMol(plain, catchErrors=True):
        return None
    found = selection_inventory(plain)
    if (not found.supported or not found.principal
            or any(g.seniority[0] >= 9 for g in found.principal)):
        return None
    return found


def _bare_hydride_atom(atom):
    """P or S that only a hydride prefix or a heterocycle holds (P-41, P-68).

    Such an atom belongs to diphosphanyl, trisulfanyl or a lambda-convention
    ring, so it is neither a characteristic group nor an unknown one."""
    number, neighbors = atom.GetAtomicNum(), atom.GetNeighbors()
    if (atom.GetFormalCharge() or atom.GetIsotope() or int(atom.GetChiralTag())
            or atom.GetNumRadicalElectrons()
            or any(b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds())
            or any(n.GetAtomicNum() not in (1, 6, number) or n.GetIsotope() for n in neighbors)):
        return False
    if atom.IsInRing():
        return number == 16 and atom.GetTotalValence() > 2 and all(
            n.GetAtomicNum() != number for n in neighbors)
    same = [n for n in neighbors if n.GetAtomicNum() == number]
    return bool(same) and (number == 15 or len(same) > 1 or any(
        m.GetAtomicNum() == number and m.GetIdx() != atom.GetIdx() for m in same[0].GetNeighbors()))


def sulfoxide(atom):
    """P-65.3.2.2.2: an acyclic sulfoxide is always a prefix, which cites its own configuration."""
    bonds = [(b.GetOtherAtom(atom).GetAtomicNum(), b.GetBondTypeAsDouble()) for b in atom.GetBonds()]
    return atom.GetAtomicNum() == 16 and not atom.IsInRing() and sorted(bonds) == [(6, 1.0), (6, 1.0), (8, 2.0)]


def additional_sites(mol, *, charge_role_proofs=(), subordinate_thioxo=(), subordinate_heterones=None):
    from .functional_inventory import nitrogen_oxoamide_sites
    from .neutral_charge_components import (
        _recognize_at_carbon, neutral_charge_atom_ids, validate_neutral_charge_role_proofs,
    )

    charge_role_proofs = tuple(charge_role_proofs)
    if charge_role_proofs and not validate_neutral_charge_role_proofs(mol, charge_role_proofs):
        return (), set(), set(), False

    oxo_sites = nitrogen_oxoamide_sites(mol)
    oxo_pairs = {(n1, n0) for _kind, n0, n1, _oxygens in oxo_sites}
    oxo_core_nitrogens = {n0 for _kind, n0, _n1, _oxygens in oxo_sites}
    groups, covered, used_n = [], set(neutral_charge_atom_ids(charge_role_proofs)), set()
    # The exact charge-separated N+/O- pair is part of the neutral nitramide
    # resonance representation. Cover only those two atoms so the extended
    # inventory can retain isotope annotations without opening a general
    # charged-graph path.
    for kind, n0, _n1, oxygens in oxo_sites:
        if kind == "nitramide":
            covered.add(n0)
            covered.update(o for o in oxygens if mol.GetAtomWithIdx(o).GetFormalCharge() == -1)
    from .oxoacid_ester_methods import oxoacid_ester_site

    oxoacid_esters = {atom.GetIdx(): site for atom in iter_atoms(mol)
                     if atom.GetAtomicNum() in {15, 16} and any(
                         n.GetAtomicNum() in {8, 16} and n.GetDegree() == 2
                         for n in atom.GetNeighbors())
                     if (site := oxoacid_ester_site(mol, atom)) is not None}
    ester_links = {link for site in oxoacid_esters.values() for link, _ in site.esters}
    for atom in iter_atoms(mol):
        idx, number = atom.GetIdx(), atom.GetAtomicNum()
        if (
            number == 7
            and atom.GetFormalCharge() == 1
            and (all(b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds())
                 or atom.GetIsAromatic() and atom.IsInRing()
                 and sum(n.GetAtomicNum() > 1 and not mol.GetBondBetweenAtoms(
                     idx, n.GetIdx()).IsInRing() for n in atom.GetNeighbors()) == 1)
        ):
            groups.append(CharacteristicGroup("ammonium", idx, (idx,)))
            covered.add(idx)
            used_n.add(idx)
        if number not in {15, 16} or idx in ester_links or idx in subordinate_thioxo:
            continue
        if _bare_hydride_atom(atom):
            continue
        if number == 16 and atom.GetDegree() == 4 and any(
                neighbor.GetAtomicNum() in {9, 17, 35, 53} for neighbor in atom.GetNeighbors()):
            from .bounded_sulfonyl_halides import sulfonyl_halide_site

            site = sulfonyl_halide_site(atom)
            if site is not None:
                first_o, second_o, halogen, owner = site
                groups.append(CharacteristicGroup("sulfonyl-halide", idx,
                    (idx, first_o, second_o, halogen), owner, halogen))
                continue
        if number == 16 and atom.GetDegree() == 1 and atom.GetBonds()[0].GetBondTypeAsDouble() == 2:
            from .hydrazide_components import thiosemicarbazone_site

            site = thiosemicarbazone_site(atom)
            if site is not None:
                atoms, _ = site
                groups.append(CharacteristicGroup("thiosemicarbazone", atoms[0], atoms, -1, atoms[2]))
                used_n.update(atoms[2:])
                continue
        if number == 16 and atom.GetDegree() == 4 and any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() == 7
                for b in atom.GetBonds()):
            from .nitrogen_acid_derivatives import sulfonimidamide_site

            imidamide = sulfonimidamide_site(atom)
            if imidamide is not None:
                groups.append(imidamide)
                used_n.update(i for i in imidamide.atoms
                              if mol.GetAtomWithIdx(i).GetAtomicNum() == 7)
                continue
        if idx in oxoacid_esters:
            ester = oxoacid_esters[idx]
            groups.append(ester.group())
            covered.update(ester.anions)
            if ester.nitrogen is not None:
                used_n.add(ester.nitrogen)
            continue
        # P-22/P-41: an annular divalent sulfur is a skeletal atom, not an
        # unrecognized sulfur characteristic group. Its original isotope
        # remains available to the mapped ring producer (P-82).
        if (number==16 and atom.IsInRing() and atom.GetTotalValence()==2
                and not atom.GetFormalCharge() and not int(atom.GetChiralTag())):
            continue
        if (number == 16 and atom.IsInRing() and atom.GetTotalValence() == 6
                and not atom.GetFormalCharge() and not atom.GetIsotope()
                and not int(atom.GetChiralTag()) and atom.GetDegree() == 4):
            # P-66.1.1.4.5: a sultam can remain a heterocyclic branch
            # under a senior carboxylic acid. The two ring bonds must lead
            # to ordinary carbon and nitrogen, with two exocyclic oxo O.
            annular = sorted(b.GetOtherAtom(atom).GetAtomicNum() for b in atom.GetBonds()
                             if b.IsInRing() and b.GetBondTypeAsDouble() == 1)
            oxo = [b.GetOtherAtom(atom) for b in atom.GetBonds()
                   if not b.IsInRing() and b.GetBondTypeAsDouble() == 2]
            if annular in ([6, 6], [6, 7], [7, 8]) and len(oxo) == 2 and all(
                    n.GetAtomicNum() == 8 and n.GetDegree() == 1 and not n.GetFormalCharge() for n in oxo):
                if annular == [6, 6]:
                    continue  # A cyclic sulfone supplies two subordinate oxo groups.
                from rdkit import Chem
                from .functional_inventory import _neutral_carboxyl_query
                if mol.HasSubstructMatch(_neutral_carboxyl_query(Chem)):
                    continue
                if subordinate_heterones is not None:
                    # Any suffix class senior to this heterone (P-41) keeps it as oxo.
                    subordinate_heterones.add(idx)
                    continue
        if (
            atom.IsInRing()
            or atom.GetFormalCharge()
            or atom.GetIsotope()
            or int(atom.GetChiralTag()) and not sulfoxide(atom)
        ):
            return (), set(), set(), False
        neighbors = tuple(atom.GetNeighbors())
        if any(
            a.GetAtomicNum() != 6 and (a.GetIsotope() or int(a.GetChiralTag()))
            for a in neighbors
        ):
            return (
                (),
                set(),
                set(),
                False,
            )  # Central S/P annotations need element-specific bindings.
        double_o = [
            a.GetIdx()
            for a in neighbors
            if a.GetAtomicNum() == 8
            and not a.GetFormalCharge()
            and a.GetDegree() == 1
            and mol.GetBondBetweenAtoms(idx, a.GetIdx()).GetBondTypeAsDouble() == 2
        ]
        single_o = [
            a.GetIdx()
            for a in neighbors
            if a.GetAtomicNum() == 8
            and mol.GetBondBetweenAtoms(idx, a.GetIdx()).GetBondTypeAsDouble() == 1
        ]
        carbon = [
            a.GetIdx()
            for a in neighbors
            if a.GetAtomicNum() == 6
            and mol.GetBondBetweenAtoms(idx, a.GetIdx()).GetBondTypeAsDouble() == 1
        ]
        nitrogen = [
            a.GetIdx()
            for a in neighbors
            if a.GetAtomicNum() == 7
            and not a.GetFormalCharge()
            and mol.GetBondBetweenAtoms(idx, a.GetIdx()).GetBondTypeAsDouble() == 1
        ]
        hydroxyl = [
            i
            for i in single_o
            if mol.GetAtomWithIdx(i).GetDegree() == 1
            and (
                mol.GetAtomWithIdx(i).GetTotalNumHs() == 1
                or mol.GetAtomWithIdx(i).GetFormalCharge() == -1
            )
        ]
        anions = [i for i in hydroxyl if mol.GetAtomWithIdx(i).GetFormalCharge() == -1]
        heavy_neighbors = [a for a in neighbors if a.GetAtomicNum() > 1]
        kind = ""
        ligand = -1
        if number == 16:
            amidine = _sulfonylamidine_nitrogens(mol, idx, carbon, double_o, nitrogen, neighbors)
            if amidine is not None:
                # P-41: the imidamide is senior, so the sulfonyl group is a prefix on its N.
                used_n.update(amidine)
                continue
            if (len(carbon) == 1 and len(neighbors) == 6
                    and all(a.GetAtomicNum() == 9 and a.GetDegree() == a.GetTotalValence() == 1
                            and not a.GetFormalCharge()
                            for a in neighbors if a.GetIdx() != carbon[0])):
                continue  # Carbon-bound pentafluorosulfanyl is cited as a prefix.
            azole = [i for i in nitrogen if mol.GetAtomWithIdx(i).GetIsAromatic() and any(
                a.GetAtomicNum() == 7 and a.GetIsAromatic() for a in mol.GetAtomWithIdx(i).GetNeighbors())]
            if len(azole) == 1 and len(double_o) == len(nitrogen) == 2 and len(neighbors) == 4:
                amino = mol.GetAtomWithIdx(next(i for i in nitrogen if i != azole[0]))
                if not amino.IsInRing() and all(b.GetBondTypeAsDouble() == 1 for b in amino.GetBonds()) and all(
                        n.GetAtomicNum() in {1, 6} or n.GetIdx() == idx for n in amino.GetNeighbors()):
                    # P-66.1.1.1.1.3: 1H-1,2,4-triazole-1-sulfonamide.
                    groups.append(CharacteristicGroup(
                        "sulfonamide", idx, (idx, *double_o, amino.GetIdx()), azole[0], amino.GetIdx()))
                    used_n.add(amino.GetIdx())
                    continue
            if (len(double_o) == len(nitrogen) == 2 and len(neighbors) == 4
                    and all(mol.GetAtomWithIdx(i).GetDegree() == 1
                            and not mol.GetAtomWithIdx(i).GetFormalCharge() for i in double_o)
                    and all(mol.GetAtomWithIdx(i).GetTotalValence() == 3
                            and all(b.GetBondTypeAsDouble() in {1, 1.5}
                                    for b in mol.GetAtomWithIdx(i).GetBonds()) for i in nitrogen)
                    and (any(mol.GetAtomWithIdx(i).GetDegree() == 1
                             and mol.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in nitrogen)
                         or all(a.GetAtomicNum() == 6
                                and mol.GetBondBetweenAtoms(i, a.GetIdx()).GetBondTypeAsDouble() == 1
                                for i in nitrogen for a in mol.GetAtomWithIdx(i).GetNeighbors()
                                if a.GetIdx() != idx and a.GetAtomicNum() > 1))):
                # P-67.1.2.6.1: sulfuric diamide retains both N roles.
                # Keep both N roles out of the ordinary amine inventory.
                groups.append(CharacteristicGroup("sulfamide", idx,
                    (idx, *double_o, *nitrogen), -1))
                used_n.update(nitrogen)
                continue
            if (not carbon and len(double_o) == 2 and len(hydroxyl) == len(nitrogen) == 1 and not anions
                    and len(neighbors) == 4 and mol.GetAtomWithIdx(nitrogen[0]).IsInRing()
                    and mol.GetAtomWithIdx(nitrogen[0]).GetTotalValence() == 3):
                # P-65.3.1: on ring nitrogen the group is a suffix too, not sulfamic acid.
                groups.append(CharacteristicGroup("sulfonic-acid", idx,
                    (idx, *double_o, *hydroxyl), nitrogen[0], hydroxyl[0]))
                continue
            if (
                len(carbon) == 1
                and len(double_o) in {1, 2}
                and len(hydroxyl) == 1
                and len(neighbors) == len(double_o) + 2
            ):
                kind = (
                    ("sulfonate" if len(double_o) == 2 else "sulfinate")
                    if anions
                    else ("sulfonic-acid" if len(double_o) == 2 else "sulfinic-acid")
                )
                ligand = hydroxyl[0]
            elif (
                len(carbon) == 1
                and len(double_o) in {1, 2}
                and len(nitrogen) == 1
                and len(neighbors) == len(double_o) + 2
            ):
                if any(
                    b.GetBondTypeAsDouble() != 1
                    for b in mol.GetAtomWithIdx(nitrogen[0]).GetBonds()
                ) and (len(double_o) != 2 or sulfonamide_ylidene_root(mol, idx, nitrogen[0]) is None):
                    if len(double_o) == 2:
                        from rdkit import Chem
                        from .functional_inventory import _neutral_carboxyl_query
                        from .sulfonylguanidine import sulfonylguanidine

                        guanidine = sulfonylguanidine(mol, idx)
                        if guanidine is not None and mol.HasSubstructMatch(_neutral_carboxyl_query(Chem)):
                            used_n.update((guanidine.imino, *guanidine.amino))
                            continue
                        if guanidine is not None:
                            # P-41: the sulfonamide is senior; the rest is an ylidene prefix on N.
                            groups.append(CharacteristicGroup(
                                "sulfonamide", idx, (idx, *double_o, guanidine.imino), carbon[0], guanidine.imino))
                            used_n.update((guanidine.imino, *guanidine.amino))
                            continue
                        if mol.GetAtomWithIdx(nitrogen[0]).GetIsAromatic():
                            # P-64.1.2.1: on an azole nitrogen, a sulfonyl prefix beside another group.
                            groups.append(CharacteristicGroup(
                                "sulfonamide", idx, (idx, *double_o, nitrogen[0]), carbon[0], nitrogen[0]))
                            continue
                    return (), set(), set(), False
                n_atom = mol.GetAtomWithIdx(nitrogen[0])
                n_nitroso = [a for a in n_atom.GetNeighbors()
                             if a.GetAtomicNum() == 7 and (nitrogen[0], a.GetIdx()) in oxo_pairs]
                if any(a.GetAtomicNum() == 7 and a.GetIdx() not in oxo_core_nitrogens
                       for a in n_atom.GetNeighbors()):
                    from .hydrazide_components import recognize_hydrazides
                    site = next((site for site in recognize_hydrazides(mol)
                                 if site.center == idx), None)
                    if site is None and not n_atom.IsInRing():
                        return (), set(), set(), False
                    groups.append(CharacteristicGroup(
                        "hydrazide", idx, site.atoms, carbon[0], nitrogen[0],
                        seniority_rank=1 if len(double_o) == 2 else 2))
                    used_n.update((site.acyl_nitrogen, site.terminal_nitrogen))
                    continue
                kind = "sulfonamide" if len(double_o) == 2 else "sulfinamide"
                ligand = nitrogen[0]
                proposed = CharacteristicGroup(
                    kind,
                    idx,
                    tuple([idx] + double_o + single_o + nitrogen),
                    carbon[0],
                    ligand,
                )
                if kind == "sulfinamide":
                    # P-66.1.1.2 recognizes the one-oxo amide separately
                    # from the two-oxo sulfonamide. The raw site recognizer
                    # proves only local class/atom roles; no branch spelling
                    # or whole-name eligibility participates in admission.
                    from rdkit import Chem
                    from .sulfinamide_components import recognize_sulfinamide_sites

                    sites = recognize_sulfinamide_sites(mol, Chem)
                    if not any(site.center == idx and site.owner == carbon[0]
                               and site.ligand == ligand
                               and frozenset(site.atoms) == frozenset(proposed.atoms)
                               for site in sites):
                        return (), set(), set(), False
                elif sulfonamide_n_sites(mol, proposed) is None:
                    # P-61.5.2 permits a nitroso prefix attached to the
                    # sulfonamide nitrogen. Preserve the parent group only
                    # when the N–N bond is the exact acyclic oxoamide core
                    # recognized above and its remaining N substituents are
                    # ordinary carbon groups within neutral N valence.
                    other = [a for a in n_atom.GetNeighbors()
                             if a.GetIdx() != idx and a.GetIdx() not in {x.GetIdx() for x in n_nitroso}]
                    if (len(n_nitroso) != 1 or n_atom.GetTotalValence() != 3
                            or any(a.GetAtomicNum() != 6 for a in other)
                            or len(other) > 1):
                        return (), set(), set(), False
                used_n.add(ligand)
            elif (
                not double_o
                and len(carbon) == 1
                and len(heavy_neighbors) == 1
                and atom.GetTotalNumHs(includeNeighbors=True) == 1
            ):
                kind = "thiol"
            elif (len(carbon) == 2 and len(double_o) == 1 and len(neighbors) == 4
                  and atom.GetTotalValence() == 6 and atom.GetTotalNumHs() == 0):
                imino = [neighbor for neighbor in neighbors
                         if neighbor.GetAtomicNum() == 7 and neighbor.GetTotalValence() == 3
                         and neighbor.GetDegree() in {1, 2}
                         and neighbor.GetTotalNumHs() == 2 - neighbor.GetDegree()
                         and not neighbor.GetFormalCharge() and not neighbor.IsInRing()
                         and all(n.GetIdx() == idx or n.GetAtomicNum() == 6
                                 and mol.GetBondBetweenAtoms(neighbor.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 1
                                 for n in neighbor.GetNeighbors())
                         and mol.GetBondBetweenAtoms(idx, neighbor.GetIdx()).GetBondTypeAsDouble() == 2]
                if len(imino) != 1:
                    return (), set(), set(), False
                if subordinate_heterones is None:
                    return (), set(), set(), False
                subordinate_heterones.add(idx)
                used_n.add(imino[0].GetIdx())
                # Admission is provisional: the completed inventory must have
                # a class senior to this P-64.4/P-68.4.3.6 heterone.
                continue
            elif (
                len(carbon) == 2
                and len(neighbors) == 2 + len(double_o)
                and len(double_o) <= 2
            ):
                continue  # Sulfide/sulfoxide/sulfone are not senior suffixes.
            elif (len(neighbors) == 2 and len(carbon) == 1 and atom.GetTotalValence() == 2
                  and any(a.GetAtomicNum() == 16 and not a.GetFormalCharge()
                          and not a.IsInRing() and a.GetDegree() == a.GetTotalValence() == 2
                          and any(n.GetAtomicNum() == 6 for n in a.GetNeighbors())
                          for a in neighbors)):
                continue  # The neutral C–S–S–C connector carries no senior site.
            else:
                return (), set(), set(), False
        elif (len(carbon) == len(heavy_neighbors) == 1
              and atom.GetTotalNumHs(includeNeighbors=True) == 2 and atom.GetTotalValence() == 3):
            continue  # A neutral phosphanyl substituent carries no senior suffix.
        elif len(carbon) == 3 and len(double_o) == 1 and len(neighbors) == 4:
            continue  # An ordinary R3P=O is an oxide, with no acidic OH.
        elif (
            len(double_o) == 1
            and len(hydroxyl) in {1, 2}
            and len(carbon) in {1, 2}
            and len(neighbors) == len(double_o) + len(hydroxyl) + len(carbon)
        ):
            kind = "phosphonate" if len(hydroxyl) == 2 else "phosphinate"
            if not anions:
                kind = kind.replace("ate", "ic-acid")
            ligand = hydroxyl[0]
        elif (
            len(double_o) == 1
            and len(single_o) == 3
            and len(hydroxyl) in {1, 2, 3}
            and len(neighbors) == 4
        ):
            kind = (
                "phosphate"
                if anions
                else (
                    "phosphoric-acid" if len(hydroxyl) == 3 else "phosphate-acid-ester"
                )
            )
        else:
            return (), set(), set(), False
        covered.update(anions)
        groups.append(
            CharacteristicGroup(
                kind,
                idx,
                tuple([idx] + double_o + single_o + nitrogen),
                carbon[0] if len(carbon) == 1 else -1,
                ligand,
            )
        )
    # A terminal carboxylate oxygen is handled by the carbonyl recognizer.
    for atom in iter_atoms(mol):
        if (
            atom.GetFormalCharge() != -1
            or atom.GetAtomicNum() != 8
            or atom.GetDegree() != 1
        ):
            continue
        other = atom.GetNeighbors()[0]
        if other.GetAtomicNum() == 6 and any(
            n.GetAtomicNum() == 8
            and mol.GetBondBetweenAtoms(
                other.GetIdx(), n.GetIdx()
            ).GetBondTypeAsDouble()
            == 2
            for n in other.GetNeighbors()
        ):
            covered.add(atom.GetIdx())
    if covered and not charge_role_proofs:
        # A neutral nitro group can occur alongside separately owned ionic
        # acid sites. Prove its internal charges by its original C–N cut.
        for atom in iter_atoms(mol):
            if atom.GetAtomicNum() != 7 or atom.GetFormalCharge() != 1 or atom.GetIdx() in covered:
                continue
            for host in atom.GetNeighbors():
                if host.GetAtomicNum() == 6:
                    proof = _recognize_at_carbon(mol, host.GetIdx(), atom.GetIdx())
                    if proof is not None and proof.kind == 'nitro':
                        covered.update(proof.charge_atom_ids)
    return (
        tuple(groups),
        covered,
        used_n,
        all(not a.GetFormalCharge() or a.GetIdx() in covered for a in iter_atoms(mol)),
    )
