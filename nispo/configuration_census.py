"""P-91.3: a name of a configured structure cites every stereodescriptor.

Writers that build a name from the parts of a molecule compare the finished
text with the CIP labels of the whole structure. A name that lost a label, or
took another one from a part, is not used.
"""
from __future__ import annotations

import re
from collections import Counter
from functools import wraps

_OPEN, _CLOSE = '([{', ')]}'
_MULTIPLIER = re.compile(r'(di|tri|(?:tetra|penta|hexa|hepta|octa)(?:kis)?|bis|tris)$')
_COUNT = {'di': 2, 'bis': 2, 'tri': 3, 'tris': 3, 'tetra': 4, 'tetrakis': 4, 'penta': 5,
          'pentakis': 5, 'hexa': 6, 'hexakis': 6, 'hepta': 7, 'heptakis': 7, 'octa': 8, 'octakis': 8}
_GROUP = re.compile(r"(?:(?:N|\d+[a-z]?(?:\^\d+)?)?['\u2032]*(?:\([^()]*\))?[RSrsEZ],)*(?:N|\d+[a-z]?(?:\^\d+)?)?['\u2032]*(?:\([^()]*\))?[RSrsEZ]")
_LABEL = re.compile(r"[RSrsEZ](?=,|$)")
# P-103.1.3: D and L stand for one centre, or for two in isoleucine and threonine.
_AMINO_ACID = re.compile(r"(?<![A-Za-z\d])(?:[DL]-)(allo)?([a-z]+)")


def configured(mol):
    return any(int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(
        int(b.GetStereo()) > 1 for b in mol.GetBonds())


def cited_labels(name):
    """(Counter of cited descriptors, number of centres given by D and L)."""
    found, open_centres, factors, start = Counter(), 0, [1], []
    for at, char in enumerate(name):
        if char in _OPEN:
            word = _MULTIPLIER.search(name[:at])
            factors.append(factors[-1] * (_COUNT[word[1]] if word else 1))
            start.append(at + 1)
        elif char in _CLOSE and start:
            text = name[start.pop():at]
            if char == ')' and name[at + 1:at + 2] == '-' and _GROUP.fullmatch(text):
                for label in _LABEL.findall(text):
                    found[label] += factors[-1]
            factors.pop()
        elif char in 'DL' and (match := _AMINO_ACID.match(name, at)):
            open_centres += factors[-1] * (2 if match[1] or match[2].startswith(('isoleuc', 'threon')) else 1)
    return found, open_centres


def cites_configuration(mol, Chem, name):
    """``name`` holds exactly the CIP labels of ``mol``, each as often as it occurs."""
    from .multiplicative_configuration import labels_of
    labels = labels_of(mol, Chem)
    if labels is None:
        return False
    wanted = Counter([*labels[0].values(), *labels[1].values()])
    found, open_centres = cited_labels(name)
    return not found - wanted and sum((wanted - found).values()) == open_centres


def configuration_cited(writer):
    """Let ``writer(mol, Chem, ...)`` name configured molecules, if every label is in the name."""
    @wraps(writer)
    def checked(mol, Chem, *rest):
        decision = writer(mol, Chem, *rest)
        if decision is None or not configured(mol) or cites_configuration(mol, Chem, decision.name):
            return decision
        return None
    return checked
