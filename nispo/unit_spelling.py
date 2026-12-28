"""Spelling of the units inside a finished name: marks, order and locants.

Each unit is the text between one pair of enclosing marks, or a complete word.

* P-16.5.1.1, P-63.2.2.1.1: a compound prefix is enclosed before ``oxy`` and
  ``carbonyl``, as in [(13-methyltetradecyl)oxy] and [(2-methoxyethoxy)carbonyl].
  Simple prefixes such as tert-butoxy (P-63.2.2.2) are not.
* P-63.2.2.2: methoxy, ethoxy, propoxy, butoxy and phenoxy stay contracted when
  they are substituted, as in (4-chlorophenyl)methoxy.
* P-66.1.1.4.1.1: carbamoyl has one nitrogen atom, so its prefixes take no
  locant N, as in methyl(phenyl)carbamoyl. Carbamimidoyl has two.
* P-14.3.4.1, P-93.5.1: the centre of a substituted methyl group has no locant,
  as in (R)-cyano(phenyl)methyl.
* P-14.5: prefixes with locants are cited in alphabetical order.
* P-14.4 (g): of the two directions round a benzene or pyridine ring that give
  the same locants, the one with the lowest locant for the prefix cited first.
"""
from __future__ import annotations

import re

from .formatting import _STEREO_DESCRIPTORS, format_prefixes, prefix_alphabetization_key
from .modified_acid_names import _CLOSING, _LOCANTS, _MULTIPLIERS, _PLAIN_PREFIX, _enclosed_end, split_prefixes
from .prefix_presentation import normalize_enclosing_marks

_WORTH = re.compile(r"oxycarbonyl|anylcarbonyl|\)carbonyl|yloxy|l[)\]}]oxy|carbamo|sulfamoyl|\(1[RSrsEZ]\)-")
_WORD = re.compile(r"[a-z]{3}")  # Marks round (2H5) or (13C) enclose an isotope label, not a prefix (P-82.2).
_LINKED_CARBONYL = re.compile(r"(?P<unit>.+(?:oxy|sulfanyl|selanyl|tellanyl))carbonyl")
_SIMPLE_LINK = re.compile(r"(?:\(\d*[A-Z][a-z]?\d*\))?(?:(?:tert-but|meth|eth|prop|but|phen)oxy|hydroxy|carboxy|"
                          r"hydroperoxy|(?:di|tri)?(?:sulf|sel|tell)anyl)")
_LINKED_CHAIN = re.compile(r"(?P<unit>\d[\d,]*-[a-z][a-z\d,-]*[a-z]yl)oxy")
_CONTRACTED = re.compile(r"(?P<stem>.*(?:meth|(?<!m)eth|(?<!cyclo)(?:prop|but)|phen))yl")
_ENCLOSED_SIMPLE = re.compile(r"\((?P<unit>tert-butoxy)\)carbonyl")
_ONE_NITROGEN = re.compile(r"(?:carbamo(?:yl|thioyl|selenoyl|telluroyl)|sulfamoyl)")
_ONE_CARBON = re.compile(r"\(1[RSrsEZ]\)-[^\d]*meth(?:yl|oxy|anol|anethiol)")
# Position 1, or 4 beside N-1, holds the only suffix or free valence, so i and 8 - i are alike.
_SYMMETRIC = re.compile(
    r"phen(?:yl|oxy|ol|olate|oxide)|benz(?:oyl|oate|oic acid|amide|amido|aldehyde|onitrile)|anilin[eo]|"
    r"benzene-1-[a-z]+(?: acid)?|pyridine?-4-(?:[a-z]+)(?: acid)?")


def spelled_units(name):
    """``name`` with every unit spelled by the rules above."""
    if _WORTH.search(name):
        # N-methylsulfamoyl chloride is no prefix and keeps its locant (P-67.1.2.5.1).
        changed = " ".join(_mapped(_mapped(word, _on_one_nitrogen, whole=False), _spelled) for word in name.split(" "))
        if changed != name:
            name = normalize_enclosing_marks(changed)
    return " ".join(_mapped(word, _cited) for word in name.split(" ")) if "-" in name else name


def _cited(unit):
    return _first_low(_ordered(unit))


def _first_low(unit):
    """``unit`` numbered in the direction that gives the prefix cited first the lowest locant."""
    if not _LOCANTS.match(unit) or not _SYMMETRIC.search(unit):
        return unit
    rows, parent = split_prefixes(unit) or ((), "")
    if len(rows) < 2 or not _SYMMETRIC.fullmatch(parent) or not all(_WORD.search(text) for _locant, text in rows):
        return unit
    turned = [(str(8 - int(locant)) if locant.isdigit() else locant, text) for locant, text in rows]
    if sorted(locant for locant, _text in rows) != sorted(locant for locant, _text in turned):
        return unit
    if _citation(turned) >= _citation(rows):
        return unit
    return format_prefixes(turned, hierarchical_enclosures=True) + parent


def _citation(rows):
    return [locant for _letters, locant in sorted((prefix_alphabetization_key(text)[0], locant) for locant, text in rows)]


def _mapped(text, change, *, whole=True):
    """``change`` applied to each enclosed unit of ``text``, the innermost first, then to ``text`` if ``whole``."""
    out, at = [], 0
    while at < len(text):
        end = _enclosed_end(text, at) if text[at] in _CLOSING else -1
        if end < 0:
            out.append(text[at])
            at += 1
        else:
            out.append(text[at] + _mapped(text[at + 1:end - 1], change) + text[end - 1])
            at = end
    return change("".join(out)) if whole else "".join(out)


def _bare(text):
    """The letters of ``text`` outside every enclosing mark, or None for unbalanced marks."""
    kept, at = [], 0
    while at < len(text):
        if text[at] in _CLOSING:
            at = _enclosed_end(text, at)
            if at < 0:
                return None
            kept.append(" ")
        else:
            kept.append(text[at])
            at += 1
    return "".join(kept)


def _spelled(unit):
    if match := _ENCLOSED_SIMPLE.fullmatch(unit):
        return match["unit"] + "carbonyl"
    match = _LINKED_CARBONYL.fullmatch(unit)
    if match and not _SIMPLE_LINK.fullmatch(match["unit"]):
        inner = match["unit"]
        if not (inner[0] in _CLOSING and _enclosed_end(inner, 0) == len(inner)):
            return f"({_spelled(inner)})carbonyl"
    if unit.endswith("oxy") and unit[0] in _CLOSING and _enclosed_end(unit, 0) == len(unit) - 3:
        if match := _CONTRACTED.fullmatch(unit[1:-4]):
            return match["stem"] + "oxy"
    if match := _LINKED_CHAIN.fullmatch(unit):
        return f"({match['unit']})oxy"
    if unit.startswith("(1") and _ONE_CARBON.fullmatch(_bare_after_descriptor(unit)):
        return "(" + unit[2:]
    return unit


def _on_one_nitrogen(unit):
    split = split_prefixes(unit) if unit.startswith("N") and _ONE_NITROGEN.search(unit) else None
    if not split or not _ONE_NITROGEN.fullmatch(split[1]) or {locant for locant, _text in split[0]} != {"N"}:
        return unit
    return format_prefixes(split[0], omit_locants=True, hierarchical_enclosures=True,
                           separate_unlocanted=True) + split[1]


def _bare_after_descriptor(unit):
    end = _enclosed_end(unit, 0) + 1
    rest = unit[end:]
    if re.search(r"\(1-\d+[A-Z]", rest):     # an isotope locant of the same atom, as in (1-2H1)
        return ""
    return unit[:end] + (_bare(rest) or "")


def _ordered(unit):
    """The prefixes with locants at the front of ``unit`` in alphabetical order."""
    head = _STEREO_DESCRIPTORS.match(unit)
    start = head.end() if head else 0
    parts, at, joiner = [], start, ""
    while True:
        match = _LOCANTS.match(unit, at)
        if match is None:
            break
        count, first = match[1].count(",") + 1, match.end()
        if count > 1:
            word = next((w for w in sorted(_MULTIPLIERS, key=len, reverse=True)
                         if unit.startswith(w, first) and _MULTIPLIERS[w] == count), None)
            if word is None:
                break
            first += len(word)
        if unit[first:first + 1] in _CLOSING:
            end = _enclosed_end(unit, first)
            text = unit[first + 1:end - 1]
            if not _WORD.search(text):
                break
        else:
            text = next((p for p in _PLAIN_PREFIX if unit.startswith(p, first)), "")
            end = first + len(text)
        if end < 0 or not text or not (unit[end:end + 1] == "-" or unit[first] in _CLOSING):
            break
        parts.append((prefix_alphabetization_key(text)[0], unit[at:end]))
        joiner = "-" if unit[end:end + 1] == "-" else ""
        at = end + len(joiner)
    ranked = sorted(parts, key=lambda part: part[0])
    if ranked == parts or not joiner and ranked[-1] != parts[-1] and ranked[-1][1][-1] not in ")]}":
        return unit
    return unit[:start] + "-".join(text for _key, text in ranked) + joiner + unit[at:]
