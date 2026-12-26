"""Labelled oxygen of a sulfone or sulfoxide, and the centre it can make (P-82.2, P-93.3).

The nuclide belongs to the acid-derived prefix, so its descriptor stands in
front of the hydride of that prefix: phenyl(18O)methanesulfinyl. A sulfonyl
group with one labelled oxygen states the count, (18O1). The molecule is named
without the label, and the descriptors are cited in that name.
"""

from __future__ import annotations

import re
from collections import Counter

from .constants import ROOTS

_CHAIN = "|".join(sorted(ROOTS.values(), key=len, reverse=True))
_PREFIX = re.compile(r"sulf[io]nyl")
_LOCANT = re.compile(r"-\d+[a-z]?-$")
_HYDRIDE = re.compile(rf"(?P<head>.*?)(?P<parent>(?:cyclo)?(?:{_CHAIN})(?:ane|ene|yne)|benzene)$")


def _labelled_centre(mol):
    """The sulfur atom and its labelled oxygens, if all of them are on one sulfone or sulfoxide."""
    oxygens = [a for a in mol.GetAtoms() if a.GetIsotope() and a.GetAtomicNum() == 8]
    hosts = {n.GetIdx() for a in oxygens for n in a.GetNeighbors()}
    if len(hosts) != 1:
        return None
    sulfur = mol.GetAtomWithIdx(hosts.pop())
    if sulfur.GetAtomicNum() != 16 or sulfur.IsInRing() or sulfur.GetFormalCharge() or sulfur.GetIsotope():
        return None
    double = [b.GetOtherAtom(sulfur) for b in sulfur.GetBonds() if b.GetBondTypeAsDouble() == 2]
    single = [b.GetOtherAtom(sulfur) for b in sulfur.GetBonds() if b.GetBondTypeAsDouble() == 1]
    if (len(single) != 2 or any(a.GetAtomicNum() != 6 for a in single)
            or len(double) not in (1, 2) or any(a.GetAtomicNum() != 8 or a.GetDegree() != 1 for a in double)
            or any(a.GetTotalValence() != 2 or a.GetDegree() != 1 for a in oxygens)):
        return None
    return sulfur.GetIdx(), [a.GetIdx() for a in oxygens], len(double)


def _hydride_start(name, component, end):
    """Where the hydride of the sulfonyl or sulfinyl prefix that ends its stem at ``end`` begins."""
    stem = name[component:end]
    located = _LOCANT.search(stem)
    word = stem[:located.start()] if located else stem
    parent = _HYDRIDE.match(word[word.rfind("-") + 1:]) if word else None
    if parent:
        letters = re.search(r"[a-z]*$", word)[0]
        parent = _HYDRIDE.match(letters)
        if parent:
            return component + len(word) - len(parent["parent"])
    # An unsubstituted ring: its own locants and hydrogen may come first.
    if re.fullmatch(r"(?:\d+[a-z]?H-)?(?:\d+(?:,\d+)*-)?[a-z]+", word) and not word.endswith("yl") and not re.search(
            r"(?:yl|oxy|o)(?=[a-z]{4,}$)", word):
        return component
    return None


def _component_start(name, at):
    stack = []
    for i, mark in enumerate(name[:at]):
        if mark in "([{":
            stack.append(i)
        elif mark in ")]}" and stack:
            stack.pop()
    return stack[-1] + 1 if stack else None


def labelled_oxosulfur_name(mol, Chem, name_of):
    """The name of a sulfone or sulfoxide with labelled oxygen, or ''."""
    found = _labelled_centre(mol)
    if found is None or mol.GetStereoGroups():
        return ""
    sulfur, oxygens, count = found
    masses = Counter(mol.GetAtomWithIdx(i).GetIsotope() for i in oxygens)
    from .stereochemistry import assigned_atom_stereochemistry

    centres = dict(assigned_atom_stereochemistry(mol, Chem, include_pseudo=True))
    label = centres.pop(sulfur, "")
    if mol.GetAtomWithIdx(sulfur).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and not label:
        return ""
    plain = Chem.Mol(mol)
    for i in oxygens:
        plain.GetAtomWithIdx(i).SetIsotope(0)
    if count == 2:
        plain.GetAtomWithIdx(sulfur).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        centre = f"({label})-" if label else ""
    else:
        centre = ""  # The plain sulfoxide keeps its centre and its descriptor.
        if label:
            centres[sulfur] = label
    if dict(assigned_atom_stereochemistry(plain, Chem, include_pseudo=True)) != centres:
        return ""  # Another centre depends on the label.
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(plain))
    name = name_of(plain) if plain is not None else ""
    linked = re.fullmatch(r"1,1['′]-(sulf[io]nyl)dibenzene", name)
    if linked:
        # P-51.3: a labelled link is not multiplied; the prefix carries the label.
        name = f"({linked[1].join(('benzene', ''))})benzene"
    stems = list(_PREFIX.finditer(name))
    if len(stems) != 1:
        return ""
    component = _component_start(name, stems[0].start())
    if component is None:
        return ""
    start = _hydride_start(name, component, stems[0].start())
    if start is None:
        return ""
    nuclides = ",".join(f"{mass}O{number if count == 2 else ''}" for mass, number in sorted(masses.items()))
    from .prefix_presentation import normalize_enclosing_marks

    if component == 1:
        # An opening prefix without a locant: the descriptor opens the name.
        name, centre, component, start = centre + name, "", component + len(centre), start + len(centre)
    return normalize_enclosing_marks(
        f"{name[:component]}{centre}{name[component:start]}({nuclides}){name[start:]}")


def labelled_acid_name(mol, Chem, name_of):
    """The name of a carboxylic or sulfonic acid whose only labels are acid oxygen atoms, or ''.

    The nuclide symbol cites no locant: (18O1)acetic acid, methane(18O1)sulfonic acid
    (P-82.2.4, P-82.6.4). It is read as the oxo atom, so one label on
    the hydroxy atom, or two labels among three atoms, have no name here."""
    labelled = [a for a in mol.GetAtoms() if a.GetIsotope()]
    if not labelled or any(a.GetAtomicNum() not in (8, 16) for a in labelled) or mol.GetStereoGroups():
        return ""
    from .oxygen_isotope_suffixes import oxygen_isotope_count_descriptor, suffix_oxygen_descriptors

    query = Chem.MolFromSmarts("[$([CX3](=[OX1])[OX2H1]),$([SX4](=[OX1])(=[OX1])([OX2H1])[#6])]")
    oxygens = [a for a in labelled if a.GetAtomicNum() == 8]
    sulfur = [a for a in labelled if a.GetAtomicNum() == 16]
    hosts = {n.GetIdx() for a in oxygens for n in a.GetNeighbors()} | {a.GetIdx() for a in sulfur}
    acids = {match[0] for match in mol.GetSubstructMatches(query)}
    if len(hosts) != 1 or acids != hosts or any(a.GetDegree() != 1 for a in oxygens):
        return ""
    ligands = [n for n in mol.GetAtomWithIdx(next(iter(hosts))).GetNeighbors()
               if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
    if oxygens and len({n.GetIsotope() for n in ligands}) > 1 and (
            len(oxygens) > 1 or oxygens[0].GetTotalNumHs()):
        return ""
    plain = Chem.Mol(mol)
    for a in labelled:
        plain.GetAtomWithIdx(a.GetIdx()).SetIsotope(0)
    from .stereochemistry import assigned_atom_stereochemistry
    if dict(assigned_atom_stereochemistry(plain, Chem, include_pseudo=True)) != dict(
            assigned_atom_stereochemistry(mol, Chem, include_pseudo=True)):
        return ""
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(plain))
    name = name_of(plain) if plain is not None else ""
    masses = sorted(a.GetIsotope() for a in oxygens)
    descriptor = ",".join(filter(None, [oxygen_isotope_count_descriptor(masses),
                                        *(f"{a.GetIsotope()}S" for a in sulfur)]))
    if name.endswith("oic acid") and not name.endswith("benzoic acid"):
        return suffix_oxygen_descriptors(name, masses)
    ending = re.search(r"(?:(?:acet|form|benzo)ic|carboxylic|sulfonic) acid$", name)
    return f"{name[:ending.start()]}({descriptor}){ending[0]}" if ending else ""
