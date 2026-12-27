"""P-31.2: hydro prefixes of a completely saturated ring system.

When every position that can be hydrogenated is hydrogenated, the number of
hydro prefixes alone is unambiguous and their locants are omitted
(decahydro, not 1,2,3,4,...-decahydro).
"""
from __future__ import annotations

import re

_LOCANT = r"\d+'*[a-z]?'*(?:\^\d+)?"
_HYDRO = re.compile(rf"(?P<before>^|[a-z)\]}}]-|[ (\[{{]){_LOCANT}(?:,{_LOCANT})+-(?P<word>(?:di|(?:do|tetra|hexa|octa)?(?:tetra|hexa|octa|deca|icosa|cosa))hydro)(?!xy)(?=[-a-z\[(])")
_STEREO_END = re.compile(r"\([0-9a-z,'^]*[RSEZrsa-z]\)-$|\((?:\d*'*[a-z]?'*[RSEZrs],?)+\)-$")
# A compound prefix in parentheses, such as (hydroxyacetyl), is no descriptor.
_PREFIX_END = re.compile(r'\([a-z]+yl\)-$')
# P-58.2.3.1.2: indicated hydrogen, and the positions of a suffix that takes two valences.
_INDICATED = re.compile(rf"hydro-({_LOCANT}H(?:,{_LOCANT}H)+)-")
_DOUBLE = re.compile(rf"-({_LOCANT}(?:,{_LOCANT})*)-(?:di|tri|tetr)?(?:one|imine|thione|selone|tellone|ylidene)$")


def _left_over_hydrogen(name):
    """Whether indicated hydrogen remains beside that which accommodates the suffix."""
    indicated, suffix = _INDICATED.search(name), _DOUBLE.search(name)
    if not indicated or not suffix:
        return False
    rows, sites = {loc[:-1] for loc in indicated[1].split(',')}, set(suffix[1].split(','))
    return bool(rows & sites and rows - sites)


def _ring_systems(mol):
    systems = []
    for ring in mol.GetRingInfo().AtomRings():
        merged, count, rest = set(ring), 1, []
        for atoms, number in systems:
            if len(atoms & merged) >= 2:
                merged |= atoms
                count += number
            else:
                rest.append((atoms, number))
        systems = [*rest, (merged, count)]
    return systems


def saturated_hydro_presentation(mol, name):
    if 'hydro' not in name or name.count('hydro') > 3:
        return name
    matches = list(_HYDRO.finditer(name))
    if len(matches) != 1 or 'dehydro' in name or _left_over_hydrogen(name):
        return name
    fused = False
    for atoms, count in _ring_systems(mol):
        bonds = [b for b in mol.GetBonds() if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms]
        unsaturated = [b for b in bonds if b.GetBondTypeAsDouble() > 1 and b.IsInRing()]
        if not unsaturated:
            fused |= count > 1
        elif any(not b.GetIsAromatic() for b in bonds) or any(
                b.GetBondTypeAsDouble() == 2 and not b.IsInRing() for i in atoms for b in mol.GetAtomWithIdx(i).GetBonds()):
            return name  # its hydro positions have to be told
    if not fused:
        return name
    match = matches[0]
    head, tail = name[:match.start('before')] + match['before'], name[match.start('word'):]
    if 'spiro[' in head and ']' not in head[head.rindex('spiro['):]:
        return name             # P-24.5.1: the locants before the component are those of the spiro atom
    if head.endswith('-') and (not _STEREO_END.search(head) or _PREFIX_END.search(head)):
        head = head[:-1]
    return head + tail
