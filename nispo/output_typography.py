"""Final typography of delivered names (Blue Book P-16.9 and P-14.1).

Internally the naming code spells the lambda convention as ``lambda5`` and
primes as ASCII apostrophes, and many rule modules inspect those spellings.
Only the name handed to the caller is changed: the Greek letter ``λ`` for the
lambda convention (P-14.1) and the prime mark ``′`` for primed locants and
fusion letters (P-16.9), as the 2013 Recommendations print them. Double and
triple primes are written as repeated prime marks (``′′``, ``′′′``).
Superscript locants are written with a bare caret (``N^1``, ``1^2``), the
plain-text form OPSIN reads, so enclosed forms such as ``N^(1)`` lose their
marks.

Before the typography, one P-16.5 rule is applied to the delivered name: a
simple substituent prefix cited first at its level, with no locant of its own,
takes no enclosing marks (P-16.5.1.3.1), so ``(cyclohexyl)acetic acid`` is
written ``cyclohexylacetic acid`` and ``[(methyl)amino]`` is written
``(methylamino)``. Marks after a multiplying prefix (``di(dodecyl)``, P-16.5.1.1)
and around prefixes with locants or parent hydride names (P-16.5.1.2,
P-16.5.1.4) are kept.

Nested calls made while a name is being built keep the internal spelling;
callers check :func:`inside_naming` before presenting a value.
"""
from __future__ import annotations

import re
import sys
from dataclasses import replace

_LAMBDA = re.compile(r"lambda(?=\d)")
_CARET_ENCLOSED = re.compile(r"\^[({]([0-9a-z′,]+)[)}]")

_ALKYL_ROOTS = ("meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec",
                "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec",
                "octadec", "nonadec", "icos")
# Single-unit (simple) substituent prefixes, P-29.1. Kept deliberately short:
# a prefix outside this list keeps whatever marks the engine gave it.
_SIMPLE = frozenset(
    {"amino", "azido", "bromo", "chloro", "fluoro", "iodo", "hydroxy", "oxo", "nitro",
     "nitroso", "cyano", "carboxy", "sulfanyl", "selanyl", "tellanyl", "phenyl", "benzyl",
     "formyl", "acetyl", "benzoyl", "carbamoyl", "methylidene", "hydroperoxy", "imino",
     "nitrilo", "oxy", "silyl", "germyl", "stannyl", "boranyl", "phosphanyl", "arsanyl",
     "stibanyl", "methanediyl", "methanetriyl", "methylene", "methylidyne", "vinyl",
     "allyl", "tert-butyl", "sec-butyl"}
    | {root + "yl" for root in _ALKYL_ROOTS}
    | {root + "oxy" for root in _ALKYL_ROOTS}
    | {"cyclo" + root + "yl" for root in _ALKYL_ROOTS[2:]}
)
_ENCLOSED_SIMPLE = re.compile(r"\(([a-z-]+)\)(?=[a-z(\[])")
_FIRST_POSITION = re.compile(
    r"(?:^|[(\[{]|(?:^|[-,(\[{])(?:\d+[a-z]?'*|[A-Z]'*)(?:,(?:\d+[a-z]?'*|[A-Z]'*))*-)$"
)


_UNIT = "|".join(sorted((re.escape(u) for u in _SIMPLE), key=len, reverse=True))
_MULTIPLIER = "di|tri|tetra|penta|hexa"
# The run must end in a heteroatom linking unit. A run ending in a hydrocarbyl
# group (N-ethylcyclohexylamine, 4-methylphenyl ...) can be a substituent
# group whose own locant is the one cited, so it is left alone.
_LINKS = ("amino", "imino", "oxy", "sulfanyl", "selanyl", "tellanyl", "silyl", "germyl",
          "stannyl", "boranyl", "phosphanyl", "arsanyl", "stibanyl")
_LINK = "|".join(_LINKS)
# One locant, then two or more simple units run together, then the parent's
# letters: the locant can belong to only one prefix, so the run is one
# compound prefix (P-29.1.2) and takes enclosing marks (P-16.5.1.1). The
# parent must follow at once: not another unit, nor the rest of one word
# (oxo|lane, hydroxy|lamine, ethyl|idene).
_BARE_COMPOUND = re.compile(
    rf"(?<=^)(?P<loc>(?:\d+[a-z]?'*|[A-Z]'*)-)"
    rf"(?P<run>(?:{_MULTIPLIER})?(?:{_UNIT})(?:{_UNIT})*(?:{_LINK}))(?=[a-z])(?!{_UNIT}|l|id|yl)"
)
_BARE_COMPOUND_AFTER_HYPHEN = re.compile(
    rf"(?<=[a-z)\]}}]-)(?P<loc>(?:\d+[a-z]?'*|[A-Z]'*)-)"
    rf"(?P<run>(?:{_MULTIPLIER})?(?:{_UNIT})(?:{_UNIT})*(?:{_LINK}))(?=[a-z])(?!{_UNIT}|l|id|yl)"
)


def _enclose_bare_compound_prefixes(name):
    """P-16.5.1.1: enclose a compound prefix that was run into its parent unmarked."""
    def enclose(match):
        # Only in the name's own prefix field: inside an enclosure the locant
        # can belong to the run's first unit, as in (2-chloroethyl)carbonyl.
        before = match.string[:match.start()]
        depth = sum(before.count(c) for c in "([{") - sum(before.count(c) for c in ")]}")
        if depth:
            return match[0]
        return match["loc"] + "(" + match["run"] + ")"

    new = _BARE_COMPOUND.sub(enclose, name)
    new = _BARE_COMPOUND_AFTER_HYPHEN.sub(enclose, new)
    return new


def _unwrap_first_simple_prefixes(name):
    """P-16.5.1.3.1: no marks on a first-cited simple prefix without a locant of its own."""
    enclosed = _enclose_bare_compound_prefixes(name)

    def keep_or_drop(match):
        if match[1] not in _SIMPLE or not _FIRST_POSITION.search(name[:match.start()]):
            return match[0]
        return match[1]

    new = _ENCLOSED_SIMPLE.sub(keep_or_drop, enclosed) if "(" in enclosed else enclosed
    if new == name:
        return name
    try:
        from .prefix_presentation import normalize_enclosing_marks
        return normalize_enclosing_marks(new)
    except Exception:
        return name


def present_name(name):
    """Return ``name`` with Blue Book typography; non-strings pass through."""
    if not isinstance(name, str) or not name:
        return name
    name = _unwrap_first_simple_prefixes(name)
    if "lambda" in name:
        name = _LAMBDA.sub("λ", name)
    if "'" in name:
        name = name.replace("'", "′")
    if "^" in name:
        # Superscript locants are written with a bare caret, N^1 and 1^2,5
        # (as OPSIN reads them), not N^(1) or 1^{1}.
        name = _CARET_ENCLOSED.sub(r"^\1", name)
    return name


def _present_result(result):
    name = getattr(result, "name", None)
    if not isinstance(name, str):
        return result
    new = present_name(name)
    if new == name:
        return result
    try:
        justification = result.justification
        if justification is not None and getattr(justification, "name", None) == name:
            justification = replace(justification, name=new)
        return replace(result, name=new, justification=justification)
    except Exception:
        return result


def present(value):
    """Apply the delivered-name typography to a name, a result, or a list of either."""
    if isinstance(value, str):
        return present_name(value)
    if isinstance(value, list):
        return [present(v) for v in value]
    return _present_result(value)


def inside_naming() -> bool:
    """True while the full engine is building a name (nested API calls)."""
    api = sys.modules.get("nispo.api")
    flag = getattr(api, "_IN_DIRECT_NAMING", None) if api is not None else None
    try:
        return bool(flag.get()) if flag is not None else False
    except Exception:
        return False
