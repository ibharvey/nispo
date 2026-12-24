"""P-14.3.4 omission of locants that leave no choice, read from a finished name.

Each rule needs only the grammar of the name: the chain length, the multiplier
and the cited locants together show that no other position exists.
"""
from __future__ import annotations

import re

from .constants import MULT, ROOTS

_COUNTS = {text: count for count, text in MULT.items()}
_LENGTHS = {text: size for size, text in ROOTS.items()}
_HALO = 'fluoro|chloro|bromo|iodo'
_ETHYNYL = re.compile(r"(?<!m)eth-1-yn-1-yl(?!id)")
# A substituent joins the short chain directly; 3a- and tert- are not substituents.
# P-31.1.1.2.2.1: ethanol without a locant is only the unsubstituted parent.
_ETHANOL = re.compile(r"(?<=[a-ln-z)\]}])ethanol$")
_LOOSE = re.compile(r"(?<=[a-z)\]}])(?<!\d[a-z])(?<!tert)(?<!sec)(?<!cis)(?<!trans)-(?=eth[ey]nyl(?!id))")
_DISUBSTITUTED = re.compile(r"(?<![^ (\[{])1,2-(?=di[a-z]+ethyne(?![a-z-]))")
_PERHALO = re.compile(rf"(?<=[(\[{{])((?:\d+,)+\d+)-([a-z]+?)({_HALO})([a-z]+?)yl(?=[)\]}}])")
_CYCLIC = re.compile(r"cyclo([a-z]+?)a-(1(?:,\d+)+)-([a-z]+)ene$")
_NUCLIDE = re.compile(r"\(1-(\d+[A-Z][a-z]?)1?\)(?=(?:cyclo[a-z]+ane|benzene)$)")
_CLOSING = {')': '(', ']': '[', '}': '{'}


def _all_positions(match):
    locants, multiplier, halogen, stem = match.groups()
    size = _LENGTHS.get(stem, 0)
    wanted = [str(i) for i in range(1, size + 1) for _ in range(3 if i == size else 2)]
    if size < 2 or locants.split(',') != wanted or _COUNTS.get(multiplier) != len(wanted):
        return match[0]
    return f'{multiplier}{halogen}{stem}yl'


def _all_bonds(match):
    stem, locants, multiplier = match.groups()
    size = _LENGTHS.get(stem, 0)
    if locants.split(',') != [str(i) for i in range(1, size + 1)] or _COUNTS.get(multiplier) != size:
        return match[0]
    return f'cyclo{stem}a{multiplier.removesuffix("a")}aene'


def _unit_start(name, end):
    """Start of the enclosed or purely alphabetical unit that ends before `end`."""
    if end and name[end - 1] in _CLOSING:
        depth = 0
        for k in range(end - 1, -1, -1):
            depth += (name[k] in _CLOSING) - (name[k] in '([{')
            if not depth:
                return k
        return -1
    start = end
    while start and name[start - 1].isalpha() and name[start - 1].islower():
        start -= 1
    return start


def _ethynyl_locants(name):
    """(phenylethynyl) and (chloroethynyl): the other carbon is the only place."""
    at = name.rfind('ethynyl')
    while at > 0:
        start = _unit_start(name, at)
        if 2 <= start < at and name[start - 2:start] == '2-' and (start == 2 or name[start - 3] in '([{'):
            name = name[:start - 2] + name[start:]
        at = name.rfind('ethynyl', 0, at)
    return name


def omit_unique_locants(name):
    if 'eth' in name:
        if 'eth-1-yn' in name:
            name = _ETHYNYL.sub('ethynyl', name)
        if '-ethenyl' in name or '-ethynyl' in name:
            name = _LOOSE.sub('', name)
        if name[0].isdigit() and name.endswith('ethanol'):
            name = _ETHANOL.sub('ethan-1-ol', name)
        if 'ethynyl' in name:
            name = _ethynyl_locants(name)
        if 'ethyne' in name:
            name = _DISUBSTITUTED.sub('', name)
    if '2-' in name and '(1,1,' in name or '[1,1,' in name or '{1,1,' in name:
        name = _PERHALO.sub(_all_positions, name)
    if 'cyclo' in name and name.endswith('ene'):
        name = _CYCLIC.sub(_all_bonds, name)
    if name.startswith('(1-'):
        name = _NUCLIDE.sub(r'(\g<1>1)', name)
    return name
