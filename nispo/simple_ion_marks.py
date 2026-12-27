"""Enclosing marks round the ylidene prefixes of mononuclear cations (P-16.5.1, P-73.6)."""
from __future__ import annotations

import re

# P-73.6: preselected one-unit prefixes, as azaniumyl and sulfaniumyl are. Aminium names hold a second hydride,
# and P-75.4 prints the marks of (oxidaniumylidyne)ethyl.
_YLIDENE = re.compile(r'\((?P<unit>(?:azan|phosphan|arsan|stiban|oxidan|sulfan|selan|tellan)iumylidene)\)(?=[a-z({\[]|-\d)')
_CITED = re.compile(r"(?:^|[ (\[{]|(?:^|[-(\[{ ])(?:\d+[a-z]?'*|[A-Z]'*)-)$")


_ATO_OXY = re.compile(r'\[\((?P<unit>sulfonato|phosphonato|sulfinato)\)oxy\]')


def unmarked_iumylidenes(name):
    """P-16.5.1: no marks on such a prefix behind its own locant, or cited first without one (P-16.5.1.3.1)."""
    from .prefix_presentation import normalize_enclosing_marks

    new = _YLIDENE.sub(lambda m: m['unit'] if _CITED.search(name[:m.start()]) else m[0], name)
    new = _ATO_OXY.sub(r'(\g<unit>oxy)', new)
    return normalize_enclosing_marks(new) if new != name else name
