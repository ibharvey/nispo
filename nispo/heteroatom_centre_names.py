"""The descriptor of a lone heteroatom stereocentre on the name of the constitution (P-93.3).

An acyclic S, P, N or Si centre is itself a parent hydride, or the core of a
suffix or of a prefix. It has no locant, so its descriptor stands in front of
the unit that the centre belongs to. The unit is found by the only word stem
of that element in the name of the constitution.
"""

from __future__ import annotations

import re

_STEMS = {
    7: r"azani|aminium|anilinium|ammonium|N-oxide|imin(?:e|ium)|amide",
    14: r"sil(?:an|yl|ol)",
    15: r"phosph",
    16: r"sulf|thio",
    32: r"germ(?:an|yl)",
    33: r"ars(?:an|or|in|on)",
    34: r"selen",
    50: r"stann(?:an|yl)",
    51: r"stib(?:an|or|in|on)",
    52: r"tellur",
}
_OPEN, _CLOSE = "([{", ")]}"
_ROUND = str.maketrans("[]{}", "()()")
_ACID_WORD = re.compile(r"(?:ate|ite)$")
_DESCRIPTOR = re.compile(r"\((?:\d+[a-z]*'*)?[RSrs]\)-")


def lone_centre(mol, Chem):
    """The index of the only assigned unit if it is an acyclic heteroatom, else None."""
    tagged = [a for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    if len(tagged) != 1 or tagged[0].GetAtomicNum() not in _STEMS or tagged[0].IsInRing():
        return None
    if mol.GetStereoGroups() or any(int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        return None
    centre = tagged[0]
    number = centre.GetAtomicNum()
    alike = [a for a in mol.GetAtoms() if a.GetAtomicNum() == number
             and (number != 7 or a.GetFormalCharge() > 0)]
    if number == 16:
        alike = [a for a in alike if a.GetIdx() == centre.GetIdx() or a.GetDegree() > 1]
    return centre.GetIdx() if len(alike) == 1 else None


def centre_presentation(mol, Chem, name, write):
    """Prefer the name of the constitution when the centre changed the method."""
    if not name:
        return name
    centre = lone_centre(mol, Chem)
    if centre is None:
        return name
    from .stereochemistry import assigned_atom_stereochemistry

    label = dict(assigned_atom_stereochemistry(mol, Chem, atom_order="idx", include_pseudo=True)).get(centre)
    if label is None:
        return name
    copy = Chem.Mol(mol)
    copy.GetAtomWithIdx(centre).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    copy.GetAtomWithIdx(centre).ClearProp("_CIPCode")
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    plain = write(copy)
    if not plain:
        return name
    if (_DESCRIPTOR.sub("", name).translate(_ROUND) == plain.translate(_ROUND)
            and not (name.startswith("(") and " " in plain and _ACID_WORD.search(plain))
            and not (name[:1] in tuple(_OPEN) and _DESCRIPTOR.match(name, 1))):
        return name
    return _placed(plain, mol.GetAtomWithIdx(centre).GetAtomicNum(), f"({label})-") or name


def _placed(plain, number, descriptor):
    found = [m.start() for m in re.finditer(_STEMS[number], plain)]
    if not found:
        return ""
    at = found[-1]
    stack = []
    for i, mark in enumerate(plain[:at]):
        if mark in _OPEN:
            stack.append(i)
        elif mark in _CLOSE and stack:
            stack.pop()
    if stack:
        start = stack[-1]
        if start == 0:
            return descriptor + plain
        from .prefix_presentation import normalize_enclosing_marks

        return normalize_enclosing_marks(plain[:start + 1] + descriptor + plain[start + 1:])
    start = plain.rfind(" ", 0, at) + 1
    # Spaces inside enclosing marks do not divide words.
    word = plain[start:]
    if start and " " not in word and _ACID_WORD.search(word):
        if not word[0].isdigit():
            word = f"[{word}]" if "(" in word else f"({word})"
        return plain[:start] + descriptor + word
    return descriptor + plain
