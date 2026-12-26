"""Functionally replaced acid and amide suffixes named through an ordinary analogue.

P-65.1.5, P-66.1.4, P-66.3 and P-66.4 build these suffixes from the suffix of
the ordinary acid or amide: the parent, the numbering and every subordinate
prefix are the same, and only the suffix changes. The principal group is
therefore replaced by its ordinary analogue, the analogue is named, and the
suffix of that name is rewritten. If the analogue is named after another
(senior) group, its name does not end in the expected suffix and the method
does not apply.
"""
from __future__ import annotations

import re

from .bluebook_ionic_acid_methods import _out, _plain, _sanitize

_AFFIX = {8: "", 16: "thio", 34: "seleno", 52: "telluro"}
_CHALCOGENS = frozenset(_AFFIX)
_ALLOWED = frozenset({1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 32, 33, 34, 35, 50, 51, 52, 53})


def _order(mol, first, second):
    return mol.GetBondBetweenAtoms(first.GetIdx(), second.GetIdx()).GetBondTypeAsDouble()


def _ligands(mol, center):
    rows = [(n, _order(mol, center, n)) for n in center.GetNeighbors()]
    return [n for n, o in rows if o == 1], [n for n, o in rows if o == 2]


def _terminal(atom, number, hydrogens):
    return (atom.GetAtomicNum() == number and atom.GetDegree() == 1
            and atom.GetTotalNumHs() == hydrogens)


def _hydrazinyl_end(nitrogen, center):
    """The far NH2 of an unsubstituted -NH-NH2 or =N-NH2 ligand, or None."""
    others = [n for n in nitrogen.GetNeighbors() if n.GetIdx() != center.GetIdx()]
    if nitrogen.GetAtomicNum() == 7 and len(others) == 1 and _terminal(others[0], 7, 2):
        return others[0]
    return None


def _top_level_locant(text):
    """Whether a prefix string cites a ring or chain locant outside its enclosures."""
    depth, number = 0, False
    for character, following in zip(text, text[1:] + " "):
        depth += (character in "([{") - (character in ")]}")
        number = number or (not depth and character.isdigit() and following in "-,")
    return number


def _suffixed(name, old, chain, ring):
    """Replace an ordinary ``old`` ending ('amide' or 'acid') by the new suffix.

    ``chain`` follows the hydride name of a chain with its final e, and
    ``ring`` follows 'carbo'. Returns '' when the name has another ending.
    """
    ring_ending, retained = (("carboxamide", (("benzamide", "benzene"), ("acetamide", "ethane"),
                                              ("formamide", "methane")))
                             if old == "amide" else
                             ("carboxylic acid", (("benzoic acid", "benzene"), ("acetic acid", "ethane"),
                                                  ("formic acid", "methane"))))
    if name.endswith("di" + ring_ending):
        return name[:-len("di" + ring_ending)] + "dicarbo" + ring
    if name.endswith(ring_ending):
        return name[:-len(ring_ending)] + "carbo" + ring
    for word, hydride in retained:
        if name.endswith(word):
            head = name[:-len(word)]
            if hydride == "benzene":
                return head + hydride + ("-1-" if _top_level_locant(head) else "") + "carbo" + ring
            return head + hydride + chain
    numbered = re.search(r"an(-\d+-)" + ("amide" if old == "amide" else "oic acid") + "$", name)
    if numbered:
        # An 'a' chain cites the locant of its suffix (P-31.1.4.2.4).
        return name[:numbered.end(1)] + chain
    for ending, multiplier in ((("diamide", "di"), ("amide", "")) if old == "amide"
                               else (("dioic acid", "di"), ("oic acid", ""))):
        if name.endswith(ending):
            head = name[:-len(ending)]
            if multiplier:
                return head + multiplier + chain if head.endswith(("ane", "ene", "yne")) else ""
            return head + "e" + chain if head.endswith(("an", "en", "yn")) else ""
    return ""


def _analogue_name(copy, Chem):
    analogue = _sanitize(copy, Chem)
    if analogue is None:
        return ""
    from .api import mol_to_iupac

    return mol_to_iupac(analogue) or ""


def _acyl_carbons(mol):
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        single, double = _ligands(mol, atom)
        carbon = [n for n in single if n.GetAtomicNum() == 6]
        hetero = [n for n in single if n.GetAtomicNum() != 6]
        if (len(double) == 1 and len(hetero) == 1 and len(carbon) + atom.GetTotalNumHs() == 1
                and double[0].GetAtomicNum() in _CHALCOGENS | {7}):
            yield atom, hetero[0], double[0]


def _centres(mol, Chem):
    Chem.SanitizeMol(mol, catchErrors=True)
    return Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)


def _without_centres(mol, Chem):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return copy


def _ring_nitrogen_carbothioamides(mol):
    """P-66.1.1.1.1.3/P-66.1.4: the only C(=S)N on a ring nitrogen, with no C(=O)N beside it."""
    rows = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        single, double = _ligands(mol, atom)
        if len(double) != 1 or double[0].GetAtomicNum() not in _CHALCOGENS or double[0].GetDegree() != 1:
            continue
        if len(single) == 2 and all(n.GetAtomicNum() == 7 for n in single):
            rows.append((atom, double[0], [n.IsInRing() for n in single]))
    if len(rows) == 1 and sorted(rows[0][2]) == [False, True]:
        carbon, partner, _ = rows[0]
        yield (False, partner.GetAtomicNum()), carbon, partner, None, None


def _ring_nitrogen_carboxamide_name(copy, Chem):
    """The oxygen analogue named on its ring, when its urea unit is the only senior group."""
    from .mapped_principal_general import senior_sites
    from .ring_parents import ring_parent_decision

    analogue = _sanitize(copy, Chem)
    if analogue is None or [site.kind for site in senior_sites(analogue)] != ["urea"]:
        return ""
    decision = ring_parent_decision(analogue, Chem, None)
    return decision.name if decision is not None and decision.name.endswith("carboxamide") else ""


def chalcogen_amide_decision(mol, Chem):
    """P-66.1.4/P-66.3: carbothioamide, selenoamide, thiohydrazide, hydrazonohydrazide."""
    sites = []
    for carbon, ligand, partner in _acyl_carbons(mol):
        if ligand.GetAtomicNum() != 7 or ligand.IsInRing():
            continue
        far = _hydrazinyl_end(ligand, carbon)
        if partner.GetAtomicNum() in _CHALCOGENS and partner.GetDegree() == 1:
            sites.append(((far is not None, partner.GetAtomicNum()), carbon, partner, far, None))
        elif far is not None and _hydrazinyl_end(partner, carbon) is not None:
            sites.append(((True, 99), carbon, partner, far, _hydrazinyl_end(partner, carbon)))
    ring_nitrogen = not sites
    if ring_nitrogen:
        sites = list(_ring_nitrogen_carbothioamides(mol))
    if not sites:
        return None
    # P-41/P-43: amides precede hydrazides, and O precedes S, Se and Te.
    rank = min(site[0] for site in sites)
    hydrazide, number = rank
    if number == 8 or (hydrazide and len(sites) > sum(site[0] == rank for site in sites)):
        return None
    chosen = [site for site in sites if site[0] == rank]
    if len(chosen) > 2 or not (_plain(mol, Chem, _ALLOWED) or ring_nitrogen and _plain(
            _without_centres(mol, Chem), Chem, _ALLOWED)):
        return None
    copy, removed = Chem.RWMol(mol), []
    for _, _, partner, far, second in chosen:
        atom = copy.GetAtomWithIdx(partner.GetIdx())
        atom.SetAtomicNum(8)
        atom.SetNoImplicit(False)
        removed += [end.GetIdx() for end in (far, second) if end is not None]
    for index in sorted(removed, reverse=True):
        copy.RemoveAtom(index)
    affix = "hydrazono" if number == 99 else _AFFIX[number]
    suffix = affix + ("hydrazide" if hydrazide else "amide")
    analogue = _analogue_name(copy, Chem)
    if ring_nitrogen and _centres(copy.GetMol(), Chem) != _centres(mol, Chem):
        return None  # Oxygen would rank the ligands of a stereocentre differently.
    if ring_nitrogen and not analogue.endswith("carboxamide"):
        analogue = _ring_nitrogen_carboxamide_name(copy, Chem)
    name = _suffixed(analogue, "amide", suffix, suffix)
    if not name or (len(chosen) == 2) != (("dicarbo" + suffix) in name or ("di" + suffix) in name):
        return None
    return _out(mol, name, (site[1].GetIdx() for site in chosen), "P-66.1.4/P-66.3",
                "functional-replacement")


def chalcogen_acid_decision(mol, Chem):
    """P-65.1.5: the senior of several replaced acids, and imidoselenoic acids."""
    sites = []
    for carbon, ligand, partner in _acyl_carbons(mol):
        if (ligand.GetAtomicNum() not in _CHALCOGENS or ligand.GetDegree() != 1
                or ligand.GetTotalNumHs() != 1 or partner.GetDegree() != 1):
            continue
        hydride, double = ligand.GetAtomicNum(), partner.GetAtomicNum()
        if double == 7:
            rank = (1, hydride, 0)
        else:
            rank = (0, (hydride != 8) + (double != 8), max(hydride, double), hydride)
        sites.append((rank, carbon, ligand, partner))
    if not sites:
        return None
    rank = min(site[0] for site in sites)
    chosen = [site for site in sites if site[0] == rank]
    _, carbon, ligand, partner = chosen[0]
    hydride, double = ligand.GetAtomicNum(), partner.GetAtomicNum()
    if len(chosen) != 1 or 8 == hydride and double in (7, 8) or not _plain(mol, Chem, _ALLOWED):
        return None
    if double == 7:
        suffix = "imido" + _AFFIX[hydride] + "ic acid"
        chain, ring = suffix, "x" + suffix
    elif 8 in (hydride, double):
        letter = {8: "O", 16: "S", 34: "Se", 52: "Te"}[hydride]
        chain = ring = _AFFIX[max(hydride, double)] + f"ic {letter}-acid"
    elif hydride == double:
        chain, ring = f"(di{_AFFIX[double]}ic) acid", f"di{_AFFIX[double]}ic acid"
    else:
        return None
    copy = Chem.RWMol(mol)
    for atom, hydrogens in ((ligand, 1), (partner, 0)):
        changed = copy.GetAtomWithIdx(atom.GetIdx())
        changed.SetAtomicNum(8)
        changed.SetNumExplicitHs(hydrogens)
        changed.SetNoImplicit(True)
    name = _suffixed(_analogue_name(copy, Chem), "acid", chain, ring)
    if not name:
        return None
    if double == 7 and "eimido" in name:
        # P-31.1.4.1.2: the terminal e is elided before imidic and its analogues.
        name = name.replace("eimido", "imido")
    return _out(mol, name, (carbon.GetIdx(),), "P-65.1.5/P-41", "functional-replacement")


_OXO_STEM = {(16, 2): "sulfono", (16, 1): "sulfino", (34, 2): "selenono", (34, 1): "selenino",
             (52, 2): "tellurono", (52, 1): "tellurino"}


def chalcogen_oxo_suffix_decision(mol, Chem):
    """P-65.3/P-66.3: hydrazides and imidic acids of sulfonic acids and their analogues."""
    centers = [a for a in mol.GetAtoms() if a.GetAtomicNum() in (16, 34, 52) and not a.IsInRing()
               and a.GetDegree() >= 3]
    if len(centers) != 1:
        return None
    center = centers[0]
    single, double = _ligands(mol, center)
    carbon = [n for n in single if n.GetAtomicNum() == 6]
    hetero = [n for n in single if n.GetAtomicNum() != 6]
    if len(carbon) != 1 or len(hetero) != 1 or center.GetTotalNumHs():
        return None
    ligand = hetero[0]
    oxo = [n for n in double if _terminal(n, 8, 0)]
    imino = [n for n in double if _terminal(n, 7, 1)]
    if len(oxo) + len(imino) != len(double) or len(double) not in (1, 2) or len(imino) > 1:
        return None
    stem = _OXO_STEM[center.GetAtomicNum(), len(double)]
    far = _hydrazinyl_end(ligand, center)
    if far is not None and not imino:
        ending, old = stem + "hydrazide", "amide"
    elif _terminal(ligand, 8, 1) and imino:
        ending, old = stem[:-1] + "imidic acid", "ic acid"
    else:
        return None
    if not _plain(mol, Chem, _ALLOWED):
        return None
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(center.GetIdx()).SetAtomicNum(16)
    for atom in imino:
        copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(8)
        copy.GetAtomWithIdx(atom.GetIdx()).SetNumExplicitHs(0)
    if far is not None:
        copy.RemoveAtom(far.GetIdx())
    name = _analogue_name(copy, Chem)
    ordinary = _OXO_STEM[16, len(double)][:-1] + old
    if not name.endswith(ordinary) or name.endswith("di" + ordinary):
        return None
    return _out(mol, name[:-len(ordinary)] + ending, (center.GetIdx(),), "P-65.3/P-66.3",
                "functional-replacement")
