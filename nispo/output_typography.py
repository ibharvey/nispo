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

from .constants import MULT
from .prefix_presentation import normalize_enclosing_marks
from .unique_locants import omit_unique_locants

_LAMBDA = re.compile(r"lambda(?=\d)")
# P-16.3.6: 'disulfanyl...' would be read as a prefix from disulfane.
_SEVERAL_YLIDENES = re.compile(r"(?<![a-z])(di|tri|tetra|penta|hexa)(sulf|sel|tell)anylidene(?![a-z]*(?:ium|ide))")
_TIMES = {"di": "bis", "tri": "tris", "tetra": "tetrakis", "penta": "pentakis", "hexa": "hexakis"}
_DELTA = re.compile(r"(?<=\d)delta(?=\d)")
_CARET_ENCLOSED = re.compile(r"\^[({]([0-9a-z′,]+)[)}]")

_ALKYL_ROOTS = ("meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec",
                "undec", "dodec", "tridec", "tetradec", "pentadec", "hexadec", "heptadec",
                "octadec", "nonadec", "icos", "henicos", "docos", "tricos", "tetracos", "pentacos",
                "hexacos", "heptacos", "octacos", "nonacos", "triacont")
# Single-unit (simple) substituent prefixes, P-29.1. Kept deliberately short:
# a prefix outside this list keeps whatever marks the engine gave it.
_SIMPLE = frozenset(
    {"amino", "azido", "bromo", "chloro", "fluoro", "iodo", "hydroxy", "oxo", "nitro",
     "nitroso", "cyano", "carboxy", "sulfanyl", "selanyl", "tellanyl", "phenyl", "benzyl",
     "formyl", "acetyl", "benzoyl", "carbamoyl", "methylidene", "hydroperoxy", "imino",
     "nitrilo", "oxy", "silyl", "germyl", "stannyl", "boranyl", "phosphanyl", "arsanyl",
     "stibanyl", "methanediyl", "methanetriyl", "methylene", "methylidyne", "vinyl",
     "allyl", "ethenyl", "ethynyl", "tert-butyl", "sec-butyl", "benzylidene"}
    | {root + "yl" for root in _ALKYL_ROOTS}
    | {root + "oxy" for root in _ALKYL_ROOTS}
    | {"cyclo" + root + "yl" for root in _ALKYL_ROOTS[2:]}
)
_ENCLOSED_SIMPLE = re.compile(r"\(([a-z-]+)\)(?=[a-z(\[])")
_FIRST_POSITION = re.compile(
    r"(?:^|[(\[{]|(?:^|[-,(\[{])(?:\d+[a-z']*|[A-Z]'*)(?:,(?:\d+[a-z']*|[A-Z]'*))*-)$"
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
        if match[1] == "hydroperoxy" and not match.start():
            return match[0]     # P-16.5.1.1: hydro and peroxy, with no locant to set them off
        return match[1]

    new = _ENCLOSED_SIMPLE.sub(keep_or_drop, enclosed) if "(" in enclosed else enclosed
    if new == name:
        return name
    try:
        from .prefix_presentation import normalize_enclosing_marks
        return normalize_enclosing_marks(new)
    except Exception:
        return name


_CHAIN = "|".join(sorted((root for root in _ALKYL_ROOTS), key=len, reverse=True))
# A prefix is followed directly by its parent (P-16.2.4.1): chloro-ethoxy.
_STRAY_HYPHEN = re.compile(
    rf"(?P<prefix>oxo|hydroxy|fluoro|chloro|bromo|iodo|phenyl|methyl|ethyl|nitro|imino|amino|cyano|methoxy|"
    rf"ethoxy|sulfanyl|thioxo|sulfanylidene|carboxy)-(?=(?:{_CHAIN})(?:yl|oxy|en|an))")
# P-28.2.1: a prefix joins the bracketed ring assembly without a hyphen.
_ASSEMBLY_HYPHEN = re.compile(r"(?<=[a-z]{2})-(?=\[\d+[a-z]?,\d+[a-z']+-bi[a-z(])")
_C2_UNIT = re.compile(r"(?<=[a-z)\]}])-?(?P<unit>ethen|ethyn)(?P<ending>yl|ylidene)(?=[)\]}])")
_ACYL_ON_ATOM = re.compile(
    rf"\[\((?P<acyl>(?:{_CHAIN})an(?:oyl|imidoyl)|carbamimidoyl|benzylidene)\)(?P<atom>oxy|sulfanyl|selanyl|hydrazinyl)\]")
_SOLE_RING_SUFFIX = re.compile(
    r"(?P<ring>cyclo[a-z]+ane)-1-(?P<suffix>(?:carbo|sulf|selen|tellur)[^\s,]*(?: (?:[A-Z][a-z]?-)?acid)?)$")


def _opening(name, end):
    """Index of the enclosing mark that the mark at ``end`` closes, or -1."""
    depth = 0
    for i in range(end, -1, -1):
        if name[i] in ")]}":
            depth += 1
        elif name[i] in "([{":
            depth -= 1
            if not depth:
                return i
    return -1


def _located_c2_units(name):
    """P-14.3.3: a substituted ethenyl or ethynyl group cites every locant."""
    for match in reversed(list(_C2_UNIT.finditer(name))):
        opening = _opening(name, match.end())
        inner = re.sub(r"^\(\d*[EZ](?:,\d*[EZ])*\)-", "", name[opening + 1:match.start()])
        if opening >= 0 and re.match(r"[12](?:,[12])*-", inner):
            name = f"{name[:match.start()]}{match['unit']}-1-{match['ending']}{name[match.end():]}"
    return name


def _depth_zero(text):
    depth, kept = 0, []
    for char in text:
        depth += char in "([{"
        if not depth:
            kept.append(char)
        depth -= char in ")]}"
    return "".join(kept)


_HALO = r"(?:fluoro|chloro|bromo|iodo)"
# P-14.3.4.5: every hydrogen atom of the unit is replaced in the same way.
_PER_ETHYL = re.compile(rf"(?<=[(\[{{])1,1,2,2,2-(?P<rest>penta{_HALO}ethyl)(?=[)\]}}])")
_PER_ETHANE = re.compile(rf"^1,1,1,2,2,2-(?P<rest>hexa{_HALO}ethane)$")
_PER_BENZENE = re.compile(r"^benzene-1,2,3,4,5(?:,6-(?P<six>hex)|-(?P<five>pent))(?P<end>ol)$")
# P-16.5.1.1: a compound acyl prefix is enclosed after its locant.
_COMPOUND_SULFONYL = re.compile(
    r"(?<=\d-)(?P<unit>(?:fluoro|chloro|bromo|iodo|cyano|isocyanato|isothiocyanato)"
    r"sulf(?:on|in)(?:othio|imido)?yl)(?=[a-z])")
_ACETYL_LOCANT = re.compile(r"(?:^|(?<=[(\[{]))2-(?P<unit>(?:fluoro|chloro|bromo|iodo|cyano|phenyl|hydroxy|amino)acetyl)"
                            r"(?=[ )\]}])")


# P-63.2.2.1.1: the contracted alkoxy prefixes.
_LONG_ALKOXY = re.compile(r"(?<=[(\[{])(?P<unit>meth|eth|prop|but|phen)yloxy(?=[a-z])")
# P-65.3.2.2.2: acyl prefixes keep the name of the acid.
_ORGANYL_SULFONYL = re.compile(
    rf"(?<=[(\[{{])(?P<unit>(?:cyclo)?(?:{_CHAIN})(?:an-\d+-)?yl|phenyl)(?P<end>sulf(?:on|in)yl)(?=[)\]}}])")
_LONE_AZOLYL = re.compile(r"(?<=[(\[{])(?=(?:imidazol|pyrazol|pyrrol|indol|indazol|benzimidazol)-1-yl[)\]}])")
_THIONE_STEM = re.compile(r"(?<=an)(?=-\d+-(?:thione|selone|tellone|thiol|selenol|tellurol)$)")


def _acyl_word(match):
    unit = match["unit"]
    if unit == "phenyl":
        return "benzene" + match["end"]
    located = re.fullmatch(r"([a-z]+an)-(\d+)-yl", unit)
    if located:
        return f"{located[1]}e-{located[2]}-{match['end']}"
    stem = unit[:-2] + "ane"
    if not unit.startswith("cyclo") and stem not in {"methane", "ethane"}:
        stem += "-1-"
    return stem + match["end"]


def _omitted_locants(name):
    """P-31.1.4: locants that say nothing are left out."""
    if "enta" in name or "hexa" in name:
        name = _PER_ETHANE.sub(r"\g<rest>", _PER_ETHYL.sub(r"\g<rest>", name))
    if name.startswith("benzene-1,2,3,4,5"):
        name = _PER_BENZENE.sub(lambda m: f"benzene{'hex' if m['six'] else 'pent'}{m['end']}", name)
    if "eth-1-yn-1-yl" in name:
        name = re.sub(r"(?<=[(\[{])eth-1-yn-1-yl(?=[)\]}])", "ethynyl", name)
        name = re.sub(r"^\(ethynyl\)(?=[a-z])", "ethynyl", name)
    if "acetyl" in name:
        name = _ACETYL_LOCANT.sub(r"\g<unit>", name)
    return name


def _tidy(name):
    """Locant and hyphen conventions that need only the finished name."""
    if "-" in name:
        name = _STRAY_HYPHEN.sub(lambda m: m["prefix"], name)
        name = _ASSEMBLY_HYPHEN.sub("", name)
        name = _omitted_locants(name)
        if "yloxy" in name:
            name = _LONG_ALKOXY.sub(r"\g<unit>oxy", name)
        if "lsulf" in name:
            name = _ORGANYL_SULFONYL.sub(_acyl_word, name)
        if "ol-1-yl" in name:
            name = _LONE_AZOLYL.sub("1H-", name)
        if "(oxalo)" in name:
            name = name.replace("(oxalo)", "oxalo")
        if name.endswith(("ne", "ol")):
            name = _THIONE_STEM.sub("e", name)
        if "hydrazin-1-ylidene" in name:  # only N-2 is left to substitute
            name = re.sub(r"(?<=[(\[{])2-(?=[a-z({\[][^\[\](){}]*hydrazin-1-ylidene[)\]}])", "", name).replace(
                "hydrazin-1-ylidene", "hydrazinylidene")
        if "sulf" in name:
            name = _COMPOUND_SULFONYL.sub(r"(\g<unit>)", name)
    if "(" in name:
        from .unit_spelling import spelled_units

        name = spelled_units(name)
    if "dimethylethyl)imino" in name:  # P-29.6.1: tert-butyl is the preferred prefix
        name = name.replace("[(1,1-dimethylethyl)imino]", "(tert-butylimino)")
    if "phosphanyl" in name and "oxophosphanyl" in name:  # P-14.1: the bonding number is cited
        name = name.replace("(dioxophosphanyl)", "(dioxo-lambda5-phosphanyl)")
    if "phosphanimine" in name:  # P-62.3.1.2: the phosphorus atom is position 1
        name = re.sub(r"^P-(?=[a-z]+phosphanimine$)", "1-", name)
    if "cesium" in name:
        name = re.sub(r"(?<!a)cesium", "caesium", name)
    if "benzen-1-yl" in name:  # P-29.6.2.1
        name = re.sub(r"(?<=[a-z)\]}])benzen-1-yl(?=[)\]}])", "phenyl", name)
    if "ethenyl" in name or "ethynyl" in name:
        name = _located_c2_units(name)
    if "[(" in name:
        joined = _ACYL_ON_ATOM.sub(r"(\g<acyl>\g<atom>)", name)
        if joined != name:  # P-16.5.4: one level less, so the outer marks change
            name = normalize_enclosing_marks(joined)
    if "methane-1,1-di" in name:  # P-14.3.4.6: one carbon atom, no locants
        name = re.sub(r"methane-1,1-di(?!yl)", "methanedi", name)
        if name.endswith("methanediamine"):
            name = re.sub(r"(?<=[N'])\^(?:1|\(1\)|\{1\})", "", name)
    if name.startswith("1") and name.endswith(("methanediol", "methanedithiol", "methane-1-thione", "methane-1-selone")):
        from .acyl_chain_prefixes import one_carbon_spelling

        name = one_carbon_spelling(name)  # P-14.3.4.2(a)
    match = _SOLE_RING_SUFFIX.search(name)
    # P-14.3.4: the locant of the only substituted ring position.
    if match and not re.search(r"\d", _depth_zero(name[:match.start()].rsplit(" ", 1)[-1]) + match["suffix"]):
        name = name[:match.start()] + match["ring"] + match["suffix"]
    return name


def _raise_marks(before, text, after):
    """Join the parts after `text` gained parentheses: enclosing marks move up to [ ] and { } (P-16.5.4)."""
    marks, inner, depth, right = "([{", "(", 0, 0
    for left in range(len(before) - 1, -1, -1):
        if before[left] in ")]}":
            depth += 1
        elif before[left] in marks and depth:
            depth -= 1
        elif before[left] in marks:
            level = 0
            while after[right] not in ")]}" or level:
                level += (after[right] in marks) - (after[right] in ")]}")
                right += 1
            if before[left] != inner:
                break
            inner = marks[(marks.index(inner) + 1) % 3]
            before = before[:left] + inner + before[left + 1:]
            after = after[:right] + ")]}"[marks.index(inner)] + after[right + 1:]
            right += 1
    return before + text + after


# P-31.1.1.2/P-16.7: 'ene' loses its e before a vowel (en-5-yne) but keeps it
# before a multiplying prefix (triene-3,9-diyne).
_ENE_BEFORE_MULTIPLIED_YNE = re.compile(
    rf"(?<=[a-z-])(en)(?=-[\d,()^']+-(?:{'|'.join(sorted((m for m in MULT.values() if m), key=len, reverse=True))})yn)")


_PRIMED_LETTER = re.compile(r"\d[a-z](?:\^\d+)?'")


def present_name(name):
    """Return ``name`` with Blue Book typography; non-strings pass through."""
    if not isinstance(name, str) or not name:
        return name
    if "phenylmethylidene" in name:  # P-29.6.2.1
        name = re.sub(r"(?<=[(\[{])phenylmethylidene(?=[)\]}])", "benzylidene", name)
    name = _tidy(_unwrap_first_simple_prefixes(omit_unique_locants(name)))
    if "iumylid" in name or "nato)oxy" in name:
        from .simple_ion_marks import unmarked_iumylidenes

        name = unmarked_iumylidenes(name)
    if "spiro[" in name:
        from .spiro_component_spelling import bracketed_component_locants

        name = bracketed_component_locants(name)
    if "yn" in name:
        name = _ENE_BEFORE_MULTIPLIED_YNE.sub(r"\1e", name)
    if name.endswith("guanidin"):  # P-66.4.1.2.1: the retained name is guanidine
        name += "e"
    if "lambda" in name:
        name = _LAMBDA.sub("λ", name)
    if "anylidene" in name:
        while match := _SEVERAL_YLIDENES.search(name):
            text = f"{_TIMES[match[1]]}({match[2]}anylidene)"
            name = _raise_marks(name[:match.start()], text, name[match.end():])
    if "delta" in name:
        name = _DELTA.sub("δ", name)
    if "'" in name:
        if _PRIMED_LETTER.search(name):
            from .primed_fusion_locants import primes_before_letters

            name = primes_before_letters(name)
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
