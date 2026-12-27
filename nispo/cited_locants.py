"""The lowest locants for the prefix cited first, where a ring can be numbered in two directions (P-14.4 (g)).

Several writers name a related compound with a marker for one of the prefixes.
The marker can stand elsewhere in the alphabet than the prefix itself, so that
the direction of numbering follows the marker. In a six-membered ring that is
symmetrical about its atoms 1 and 4 the other direction exchanges the locants 2
and 6, and 3 and 5. It is taken when the set of locants stays the same and the
prefixes get lower locants in the order of their citation.
"""
from __future__ import annotations

import re

_FREE = r'phenyl|phenoxy|benzoyl|anilino'
_PLAIN = re.compile(
    rf'(?<!bi)(?<!ter)(?<!quater)(?:{_FREE}|benzoic acid|benzoate|benzamide|benzonitrile|benzaldehyde|phenol|aniline'
    r'|benzene-1-[a-z]+(?: acid)?|pyridine?-4-[a-z]+(?: acid)?)$')
# These rings can have configured atoms, whose descriptors would have to follow.
_SATURATED = re.compile(r'(?:cyclohexyl|cyclohexane-1-[a-z]+(?: acid)?|piperidine?-[14]-[a-z]+(?: acid)?)$')
_ANY = re.compile(r'phen|benz|anilin|pyridin|cyclohex|piperidin')
_LOCANTS = re.compile(r'(?<![0-9A-Za-z^,-])(?:N[′\']*,)*([2-6](?:,[2-6])*)-(?=[a-z(\[{])'
                      r'|(?<=-)([2-6](?:,[2-6])*)-(?=[a-z(\[{])')
_OTHER = str.maketrans('2356', '6532')
_MULTIPLIER = re.compile(r'(?:bis|tris|tetrakis|di|tri|tetra)$')


def _segments(name):
    """The (start, end) of every word and of the contents of all enclosing marks."""
    stack, first, found = [], [0], []
    for i, sign in enumerate(name):
        if sign in '([{':
            stack.append(i)
            first.append(i + 1)
        elif sign in ')]}':
            if not stack:
                return []
            stack.pop()
            found.append((first.pop(), i))
        elif sign == ' ' and not name.startswith(' acid', i):
            found.append((first[-1], i))
            first[-1] = i + 1
    return [*found, (first[0], len(name))] if not stack else []


def _outer(text):
    """``text`` with everything in enclosing marks blanked."""
    depth, out = 0, []
    for sign in text:
        depth -= sign in ')]}'
        out.append('·' if depth and sign not in ')]}' else sign)
        depth += sign in '([{'
    return ''.join(out)


def lowest_cited_locants(name):
    """``name`` with the direction of numbering that favours the prefixes cited first."""
    if not name or not _ANY.search(name):
        return name
    signs, primed = list(name), "'" in name or '′' in name
    for start, end in _segments(name):
        text = name[start:end]
        parent = _PLAIN.search(text) or (None if text.startswith('(') else _SATURATED.search(text))
        if parent is None or primed and _MULTIPLIER.search(name[:max(start - 1, 0)]):
            continue
        outer = _outer(text[:parent.start()])
        places = [(m.start(1), m[1]) if m[1] else (m.start(2), m[2]) for m in _LOCANTS.finditer(outer)]
        rows = [locants.split(',') for _at, locants in places]
        # Every number at this level has to be a locant of the ring.
        if len(rows) < 2 or re.search(r'[0-9]', re.sub(r'·+', '', _LOCANTS.sub('', outer))):
            continue
        turned = [sorted(x.translate(_OTHER) for x in row) for row in rows]
        if sorted(sum(rows, [])) != sorted(sum(turned, [])) or turned >= rows:
            continue
        for (at, _old), row in zip(places, turned, strict=True):
            for k, locant in enumerate(row):
                signs[start + at + 2 * k] = locant
    return ''.join(signs)
