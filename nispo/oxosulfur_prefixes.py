"""Sulfonyl and sulfinyl prefixes derived from the name of their acid (P-65.3.2.2.2).

R-SO2- takes the hydride of the corresponding sulfonic acid: propane-2-sulfonyl,
4-methylbenzene-1-sulfonyl, phenylmethanesulfonyl. The ligand is written by the
ordinary branch writers; here only its last word changes from an organyl prefix
to the hydride, with the free valence as a suffix locant.
"""

from __future__ import annotations

import re

from .constants import ROOTS

_LOCANTED = re.compile(r"(?P<stem>.*[a-z\])])-(?P<locant>\d+[a-z]?'*(?:\(\d+[a-z]?H\))?)-yl")
_ALKYL = re.compile(rf"(?P<head>.*?)(?P<parent>(?:cyclo)?(?:{'|'.join(sorted(ROOTS.values(), key=len, reverse=True))}))yl")
_CITED = re.compile(r"(?:\([^()]*\)-)?\d")
# These parents have no final e that the organyl prefix would drop.
_WITHOUT_E = ("furan", "pyran", "chroman", "indan")
_RETAINED = {
    "benzyl": "phenylmethane",
    "tert-butyl": "2-methylpropane-2-",
    "isopropyl": "propane-2-",
    "ethenyl": "ethene",
    "ethynyl": "ethyne",
}


def acid_hydride(ligand: str) -> str:
    """The hydride and suffix locant of the acid for a carbon ligand, or ''."""
    from .prefix_presentation import is_balanced_name_unit

    if ligand[:1] == "(" and ligand[-1:] == ")" and is_balanced_name_unit(ligand[1:-1]):
        ligand = ligand[1:-1]
    if ligand in _RETAINED:
        return _RETAINED[ligand]
    if " " in ligand or not is_balanced_name_unit(ligand):
        return ""
    located = _LOCANTED.fullmatch(ligand)
    if located:
        stem = located["stem"]
        ending = "" if stem[-1] in "])aeiou" or stem.endswith(_WITHOUT_E) else "e"
        return f"{stem}{ending}-{located['locant']}-"
    head = ligand[:-6]
    if ligand.endswith("phenyl"):
        if not head:
            return "benzene"
        return f"{head}benzene-1-" if _CITED.match(head) else ""
    alkyl = _ALKYL.fullmatch(ligand)
    if alkyl is None:
        return ""
    head, parent = alkyl["head"], alkyl["parent"] + "ane"
    if not head:
        return parent if parent in {"methane", "ethane"} or parent.startswith("cyclo") else parent + "-1-"
    if parent == "methane":
        return "" if _CITED.match(head) else head + parent
    return f"{head}{parent}-1-" if _CITED.match(head) else ""
