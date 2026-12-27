"""Conventional spellings at boundaries in an already selected name."""

import re


_TRIAZINE_LOCANTS = {"s": "1,3,5", "as": "1,2,4", "v": "1,2,3"}
_TRIAZINE = re.compile(r"(?P<alias>as|s|v)-(?=triazin(?:e\b|[-)\]} ]|$))")
_FURYL_THIENYL = re.compile(
    r"(?<![\w^'])\b([23])-(furyl|thienyl)(?=$|[^a-z]|carbonyl|methyl|oxy|sulfanyl)"
)
_CBZ = re.compile(
    r"(?<![a-z])cbz(?=$|[^a-z]|amino|amido|piperidin|piperazin|pyrrolidin|azetidin)"
)
_FMOC = re.compile(r"(?<![a-z])fmoc(?=$|[^a-z]|amino|amido)")
_ALKYL_CARBONYL = re.compile(r"(?<![a-z])((?:hept|oct|non|dec)an)e(?=-\d+-ylcarbonyl)")
_ISOINDOLINYL_DIOXO = re.compile(r"(?<![\w,'])3-oxo-1-oxo(?=isoindolin-2-yl)")
_REPEATED_BONDING_NUMBER = re.compile(r"(?<![\w,^'])(\d+[a-z]?'*lambda\d+)-\1(?=-)")
_HYDRO_FUSION_JOIN = re.compile(r"(?<=hydro)-(?=[a-z]+\[\d)")
_SIMPLE_MULTIPLICATION = re.compile(
    r"\b(bis|tris|tetrakis)\((methoxy|ethoxy|methyl|ethyl|chloro|fluoro|bromo|hydroxy|amino)\)"
)
_SIMPLE_MULTIPLIERS = {"bis": "di", "tris": "tri", "tetrakis": "tetra"}
_WHOLE_RING_STEM = re.compile(
    r"(?:dioxolan|dioxan|isoindolin|pyrrolizidin|azaquinolin|oxacycloheptan|phosphacyclohexan)$"
)
_REPLACEMENT_SPIRO_JOIN = re.compile(r"(?<=aza)-(?=spiro\[)")
# The 1,2-b fusion and the retained indole have the same numbering. Leave
# fusion into a larger parent to the corresponding numbered component writer.
_INDOLE_ALIAS = re.compile(r"(?<![a-z\]])(?<!\dH-)(?:1H-)?benzo\[1,2-b\]pyrrol(e?)\b(?!\[)")


# P-25.2.1 and P-31.2: chromene, chromane and their analogues are names of
# general nomenclature. The systematic names have the same locants.
_CHROMENE = re.compile(r"(?<![a-z])(?P<fused>(?:[0-9]+[a-z]?H-)?benzo\[[a-z]\]|)(?P<iso>iso)?(?P<chalcogen>thio|seleno|telluro)?chromen(?:e\b|\b)")
_CHROMANYL = re.compile(r"(?<!thio)(?<!seleno)(?<!telluro)(iso)?chroman(?=-[0-9]+[a-z]?-yl)")
_COUMARANYL = re.compile(r"coumaran(?=-[2-7]-yl)")
_BENZISOTHIAZOLE = re.compile(r"(?<![a-z\]])benzo\[1,2-d\]isothiazol(?=-[3-7]-yl)")
_BARE_CARBAZOLYL = re.compile(r"(?<![a-z])(?<!H-)carbazol(?=-9-yl)")
_CARBOXYALKANOYL = re.compile(
    r"(?P<stereo>\([0-9][RS]\)-)?(?P<head>(?:[0-9]-amino-)?)(?P<place>[2-4])-carboxy(?P<stem>eth|prop|but)ylcarbonyl")
_LONGER = {"eth": "prop", "prop": "but", "but": "pent"}


def _systematic_chromene(match):
    text = f"{match['chalcogen'] or ''}pyran"
    number = "2" if match["iso"] else "1"
    fused = match["fused"]
    preceding = match.string[match.start() - 1:match.start()]
    if fused:
        return f"{fused}[{number}]benzo{text}"
    return ("-" if preceding and preceding in ")]}" else "") + f"{number}-benzo{text}"


def _hydro(match, hydride):
    """A hydro name after its other prefixes, with a hyphen before the locant (P-16.2.4)."""
    preceding = match.string[match.start() - 1:match.start()]
    return ("-" if preceding and (preceding.isalpha() or preceding in ")]}") else "") + hydride


_LEADING_HYDROXY = re.compile(r"(?<=[\[({])\(hydroxy\)(?=[\[({])")


def _carboxyalkanoyl(match):
    """P-65.1.7.3.2: the carbonyl group of a chain is C-1 of an alkanoyl prefix."""
    size = {"eth": 2, "prop": 3, "but": 4}[match["stem"]]
    if int(match["place"]) != size:
        return match[0]
    shift = lambda text: re.sub(r"[0-9]", lambda digit: str(int(digit[0]) + 1), text or "")
    return (shift(match["stereo"]) + shift(match["head"]) + f"{size + 1}-carboxy" + _LONGER[match["stem"]] + "anoyl")


def _systematic_triazine(match):
    locants = _TRIAZINE_LOCANTS[match["alias"]]
    preceding = match.string[match.start() - 1:match.start()]
    if preceding == "]":
        before = match.string[:match.start()]
        if re.search(r"[a-z]+\[[0-9,]+-[a-z]\]$", before):
            return f"[{locants}]"
    return ("-" if preceding and (preceding in ")]}" or preceding.islower()) else "") + locants + "-"


def retained_indole_spelling(name: str) -> str:
    if "benzo[1,2-b]pyrrol" not in name:
        return name

    def substitute(match):
        # P-16.2.4.1: the newly cited indicated-H locant follows a hyphen
        # when the preceding substituent ends with an enclosing mark.
        preceding = name[match.start() - 1:match.start()]
        join = "-" if preceding and preceding in ")]}" else ""
        return f"{join}1H-indol{match[1]}"

    return _INDOLE_ALIAS.sub(substitute, name)


_STEREOPARENT_JOIN = re.compile(r"(?<=[a-z)\]}])(?<!nor)(?<!homo)-(?=(?:pregn|androst|estr|cholest)(?:a-\d|-\d|an))")


# P-16.5.1.1: a simple prefix joined to amino is not enclosed, as in benzylideneamino.
_SIMPLE_YLIDENE = re.compile(r"\(((?:meth|eth|benz|cyclo(?:prop|but|pent|hex|hept|oct))ylidene)\)(?=amino)")


def _carbamate_locants(name):
    """P-65.2.1.1: carbamic acid has one nitrogen atom, so dimethylcarbamate needs no locant."""
    from .formatting import format_prefixes
    from .modified_acid_names import split_prefixes

    head, _space, last = name.rpartition(" ")
    split = split_prefixes(last) if last.startswith("N") else None
    if not split or split[1] != "carbamate" or {locant for locant, _text in split[0]} != {"N"}:
        return name
    return f"{head} " + format_prefixes(split[0], omit_locants=True, hierarchical_enclosures=True,
                                        separate_unlocanted=True) + "carbamate"


_ONE_CARBON_SUFFIXES = re.compile(r"methane-1(?:,1)+-(?=(?:di|tri|tetr|bis\(|tris\(|tetrakis\()(?!yl)[^ ]*(?:ol|ine|\)|ic acid)$)")


def systematic_component_spelling(name: str) -> str:
    if "-pregn" in name or "-androst" in name or "-estr" in name or "-cholest" in name:
        # P-16.2.4.1: no hyphen stands between a prefix and the letters of its parent.
        name = _STEREOPARENT_JOIN.sub("", name)
    if ("oxycarbonyl" in name or "anylcarbonyl" in name or "phosphorylox" in name
            or "oylox" in name and "phosphor" in name):
        from .acyl_chain_prefixes import enclosed_oxy
        name = enclosed_oxy(name)
    if name.endswith("methan-1-one"):
        from .acyl_chain_prefixes import methanone_spelling
        name = methanone_spelling(name)
    if name.startswith("1") and name.endswith(("methanediol", "methanedithiol", "methanedisulfonic acid")):
        from .acyl_chain_prefixes import one_carbon_spelling
        name = one_carbon_spelling(name)
    if "methane-1,1,1" in name:
        # P-14.3.4.1: methanetriyl; all the free valences are on one atom.
        name = name.replace("methane-1,1,1-triyl", "methanetriyl").replace("methane-1,1,1,1-tetrayl", "methanetetrayl")
        head, word, rest = name.partition("methanetriyl ")
        if word and head and " " not in head:
            from .acyl_chain_prefixes import one_carbon_spelling
            name = one_carbon_spelling(head + "methylene").removesuffix("methylene") + word + rest
    if name.startswith("methane-1,1"):
        name = _ONE_CARBON_SUFFIXES.sub("methane", name)     # P-14.3.4.2 (a): methanediamine, methanetriperoxol
    if "ylidene)amino" in name:
        fixed = _SIMPLE_YLIDENE.sub(r"\1", name)
        if fixed != name:
            from .prefix_presentation import normalize_enclosing_marks
            name = normalize_enclosing_marks(fixed)
    if name.endswith("carbamate") and " N" in name:
        name = _carbamate_locants(name)
    if "triazin" in name:
        name = _TRIAZINE.sub(_systematic_triazine, name)
    if "furyl" in name or "thienyl" in name:
        name = _FURYL_THIENYL.sub(
            lambda match: f'{"furan" if match[2] == "furyl" else "thiophen"}-{match[1]}-yl', name)
    if "chinolin" in name:
        name = name.replace("hydro-chinolin]", "hydroquinoline]").replace("chinolin", "quinolin")
    if "cbz" in name:
        name = _CBZ.sub("[(benzyloxy)carbonyl]", name)
    if "fmoc" in name:
        name = _FMOC.sub("[(9H-fluoren-9-ylmethoxy)carbonyl]", name)
    if "ylcarbonyl" in name:
        name = _ALKYL_CARBONYL.sub(r"\1", name)
    if "oxoisoindolin-2-yl" in name:
        name = _ISOINDOLINYL_DIOXO.sub("1,3-dioxo", name)
    if name.count("lambda") > 1:
        name = _REPEATED_BONDING_NUMBER.sub(r"\1", name)
    if "hydro-" in name:
        name = _HYDRO_FUSION_JOIN.sub("", name)
    if "bis(" in name or "tris(" in name or "tetrakis(" in name:
        name = _SIMPLE_MULTIPLICATION.sub(lambda m: _SIMPLE_MULTIPLIERS[m[1]] + m[2], name)
    if name.endswith(("an", "in")) and _WHOLE_RING_STEM.search(name):
        name += "e"
    if "aza-spiro[" in name:
        name = _REPLACEMENT_SPIRO_JOIN.sub("", name)
    if "chroman" in name:
        name = _CHROMANYL.sub(lambda m: _hydro(
            m, "3,4-dihydro-1H-2-benzopyran" if m[1] else "3,4-dihydro-2H-1-benzopyran"), name)
    if "chromen" in name:
        name = _CHROMENE.sub(_systematic_chromene, name)
    if "coumaran" in name:
        name = _COUMARANYL.sub(lambda m: _hydro(m, "2,3-dihydro-1-benzofuran"), name)
    if "isothiazol" in name:
        name = _BENZISOTHIAZOLE.sub("1,2-benzothiazol", name)
    if "(hydroxy)" in name:
        # P-16.5.1.1: a simple prefix cited first in its unit is not enclosed.
        fixed = _LEADING_HYDROXY.sub("hydroxy", name)
        if fixed != name:
            from .prefix_presentation import normalize_enclosing_marks

            name = normalize_enclosing_marks(fixed)
    if "carbazol-9-yl" in name:
        name = _BARE_CARBAZOLYL.sub("9H-carbazol", name)
    if "ylcarbonyl" in name:
        name = _CARBOXYALKANOYL.sub(_carboxyalkanoyl, name)
    return retained_indole_spelling(name)
