"""Primes on the locants of fusion atoms (P-14.3.5, P-16.9.4): 4'a, not 4a'.

The primes belong to the number, the letter stands behind them. Writers that
prime a finished locant put them last; the finished name is corrected here,
and the ascending lists that hold such a locant are arranged anew.
"""
from __future__ import annotations

import re

from .constants import MULT
from .ring_frames import locant_key

_LETTER_FIRST = re.compile(r"(?<![\w'^.%])(\d+)([a-z])((?:\^\d+)?)('+)")
# The locant of a 'homo' atom is a number with its own letter (P-101.3.2.1).
_HOMO = re.compile(r"\d[a-z]'+(?:,\d+[a-z]'*)*-(?:di|tri)?homo")
_LOCANT = r"\d+'*[a-z]?(?:\^\d+)?"
_TIMES = '|'.join(sorted({word for word in MULT.values() if word}, key=len, reverse=True))
# Lists in front of a multiplying prefix; the lists of fusion descriptors keep their own order.
_COUNTED = re.compile(rf"(?<![\w,:'^\[]){_LOCANT}(?:,{_LOCANT})+(?=-(?:{_TIMES})[a-z(\[])")
_MARKED = re.compile(rf"(?<=\(){_LOCANT}[RSEZrs](?:,{_LOCANT}[RSEZrs])+(?=\)-)"
                     rf"|(?<![\w,:'^\[]){_LOCANT}H(?:,{_LOCANT}H)+(?=-)")
_PRIMED = re.compile(r"\d'+[a-z]")
# Second-order fusion descriptors such as [6a',1':5,6] stay as they are: the book shows none with a letter.
_DESCRIPTOR = re.compile(r"(\[[\da-z,']+:[\da-z,';:]+\])")


def _ascending(match):
    parts = match[0].split(',')
    if not _PRIMED.search(match[0]):
        return match[0]
    return ','.join(sorted(parts, key=lambda part: locant_key(part.rstrip('RSEZrsH') or part)))


def primes_before_letters(name):
    """The name with every primed locant of a fusion atom written as 4'a."""
    if not _LETTER_FIRST.search(name) or _HOMO.search(name):
        return name
    parts = _DESCRIPTOR.split(name)
    parts[::2] = (_LETTER_FIRST.sub(r"\1\4\2\3", part) for part in parts[::2])
    name = ''.join(parts)
    return _MARKED.sub(_ascending, _COUNTED.sub(_ascending, name))
