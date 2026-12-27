"""Rebuild the graph of a bridged fused name (P-25.4) apart from the namer.

The fused parent and its locants come from OPSIN's CML; this module adds the
bridges, whose words it reads from their published meaning, and settles hydrogen
from the 'hydro' and indicated hydrogen citations. The result is a graph with
all bonds single and the hydrogen count of each atom, which is the same for
every Kekule form of one compound.
"""
from __future__ import annotations

import re
import subprocess
import xml.etree.ElementTree as ElementTree

from rdkit import Chem

_VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "Se": 2, "Te": 2, "P": 3, "As": 3, "Si": 4, "B": 3, "Ge": 4, "Sb": 3, "Sn": 4}
_TIMES = {"": 1, "di": 2, "tri": 3, "tetra": 4, "bis": 2, "tris": 3, "tetrakis": 4}
_ALKANO = {"methano": 1, "ethano": 2, "propano": 3, "butano": 4, "pentano": 5, "hexano": 6, "heptano": 7, "octano": 8}
_ROOTS = {"eth": 2, "prop": 3, "but": 4, "pent": 5, "hex": 6, "oct": 8, "non": 9, "dec": 10, "hept": 7}
_ONE = {"azano": "N", "sulfano": "S", "selano": "Se", "tellano": "Te", "epoxy": "O", "epithio": "S", "episeleno": "Se", "epitelluro": "Te", "epimino": "N", "phosphano": "P",
        "arsano": "As", "silano": "Si", "germano": "Ge", "borano": "B", "stibano": "Sb", "stannano": "Sn"}
_TWO = {"diazano": "N", "disulfano": "S", "diselano": "Se", "epidioxy": "O", "epidithio": "S", "diazeno": "N", "biimino": "N"}
_RINGS = {"furano": "OCCCC", "thiopheno": "SCCCC", "pyridino": "NCCCCC"}
_HYDRO = {"di": 2, "tetra": 4, "hexa": 6, "octa": 8, "deca": 10, "dodeca": 12, "tetradeca": 14, "hexadeca": 16,
          "octadeca": 18, "icosa": 20, "docosa": 22, "tetracosa": 24}
_HALO = {"fluoro": "F", "chloro": "Cl", "bromo": "Br"}
_LOCANT = r"\d+[a-z]?(?:\^\d+)?"


_REPLACED = {"oxa": "O", "thia": "S", "selena": "Se", "aza": "N", "phospha": "P", "sila": "Si"}


def _replacements(name):
    """(name without 'a' prefixes, [(locant, element)]) (P-25.5.1)."""
    rows = []
    pattern = (rf"((?:{_LOCANT},)*{_LOCANT})-(di|tri|tetra|penta)?({'|'.join(_REPLACED)})"
               rf"(?=-|{'|'.join(_REPLACED)})-?")

    def take(match):
        rows.extend((locant, _REPLACED[match[3]]) for locant in match[1].split(","))
        return ""
    return re.sub(pattern, take, name), rows


def fused_frames(names, java, jar):
    """OPSIN's (elements, bonds) by locant for each fused parent name, or None."""
    done = subprocess.run([str(java), "-jar", str(jar), "-ocml"], input="\n".join(names) + "\n",
                          capture_output=True, text=True, check=True)
    space, rows = "{http://www.xml-cml.org/schema}", []
    for molecule in ElementTree.fromstring(done.stdout[done.stdout.index("<cml"):]).iter(space + "molecule"):
        atoms = molecule.find(space + "atomArray")
        labels = {}
        for atom in atoms if atoms is not None else ():
            if atom.get("elementType") != "H":
                texts = [label.get("value") for label in atom.findall(space + "label")
                         if label.get("dictRef") == "cmlDict:locant"]
                labels[atom.get("id")] = atom.get("elementType"), next((t for t in texts if t[0].isdigit()), "")
        if not labels or any(not locant for _, locant in labels.values()):
            rows.append(None)
            continue
        bonds = {frozenset(labels[i][1] for i in bond.get("atomRefs2").split())
                 for bond in molecule.find(space + "bondArray") if set(bond.get("atomRefs2").split()) <= set(labels)}
        rows.append(({locant: element for element, locant in labels.values()}, bonds))
    return rows


def split(name):
    """(halogens, hydro, indicated, bridges, fused parent name)."""
    halogens, hydro, indicated, bridges = [], None, [], []
    rest = _replacements(name.replace("′", "'"))[0]
    while match := re.match(rf"((?:{_LOCANT},)*{_LOCANT})-(di|tri|tetra)?(fluoro|chloro|bromo)-?", rest):
        halogens += [(locant, _HALO[match[3]]) for locant in match[1].split(",")]
        rest = rest[match.end():]
    if match := re.match(rf"(?:((?:{_LOCANT},)*{_LOCANT})-)?((?:{'|'.join(sorted(_HYDRO, key=len, reverse=True))}))hydro-?", rest):
        hydro = match[1].split(",") if match[1] else _HYDRO[match[2]]
        rest = rest[match.end():]
    if match := re.match(rf"((?:{_LOCANT}H,)*{_LOCANT}H)-", rest):
        indicated = [locant[:-1] for locant in match[1].split(",")]
        rest = rest[match.end():]
    while match := re.match(rf"((?:{_LOCANT}(?:,{_LOCANT})+)(?::{_LOCANT}(?:,{_LOCANT})+)*)-", rest):
        body = _bridge(rest[match.end():])
        if body is None:
            break
        times, word, length = body
        pairs = [tuple(pair.split(",")) for pair in match[1].split(":")]
        if len(pairs) != times or any(len(pair) != _heads(word) for pair in pairs):
            raise ValueError(name)
        bridges.append((pairs, word))
        rest = rest[match.end() + length:].removeprefix("-")
    return halogens, hydro, indicated, bridges, rest


def _bridge(text):
    """(count, word, length) of the bridge at the start of `text`, or None."""
    for times in ("tetrakis", "tris", "bis", "tetra", "tri", "di", ""):
        if text.startswith(times):
            word = _word(text[len(times):])
            if word is not None:
                return _TIMES[times], word[0], len(times) + word[1]
    return None


def _heads(word):
    return len(word[0][2]) if word[0][0] == "many" else 2


def _many(text):
    """A carbon chain with three or more bonds outwards, each cited at its chain atom."""
    if single := re.match(r"\((epiphosphanetriyl|episilanetriyl|epinitrilo)\)", text):
        symbol = {"p": "P", "s": "Si", "n": "N"}[single[1][3]]
        return [("many", (symbol,), ((1, 1),) * 3, (), 0)], single.end()
    if pair := re.match(r"\((epoxy|sulfano|azano|selano)methan(triyl|ediylylidene)\)", text):
        # As in (epoxymethanetriyl) of P-25.4.3.4.2 (e): the heteroatom, then the bonds of the carbon atom.
        slots = ((1, 1), (2, 1), (2, 1 if pair[2] == "triyl" else 2))
        return [("many", _ONE[pair[1]] + "C", slots, (), 0)], pair.end()
    if pair := re.match(r"\((epoxy|sulfano|azano|selano)(eth|prop|but|pent|hex)(?:an|\[(\d)\]en)e\[1,(\d),(\d)\]triyl\)", text):
        # The first free valence of the carbon chain holds the heteroatom.
        size = _ROOTS[pair[2]]
        slots = ((1, 1), (int(pair[4]) + 1, 1), (int(pair[5]) + 1, 1))
        return [("many", _ONE[pair[1]] + "C" * size, slots, (int(pair[3]) + 1,) if pair[3] else (), 0)], pair.end()
    match = re.match(r"\(epi(meth|eth|prop|but|pent|hex)a?((?:\[[\d,]+\])?)(?:di)?(?:ane?|en?e?)"
                     r"((?:(?:\[[\d,]+\])?(?:di|tri|tetra)?(?:ylidene|yl))+)\)", text)
    if not match:
        return None
    size = 1 if match[1] == "meth" else _ROOTS[match[1]]
    slots = []
    for places, times, kind in re.findall(r"(\[[\d,]+\])?(di|tri|tetra)?(ylidene|yl)", match[3]):
        sites = [int(i) for i in places[1:-1].split(",")] if places else [1] * _TIMES[times]
        if len(sites) != _TIMES[times] or size > 1 and not places:
            return None
        slots += [(site, 2 if kind == "ylidene" else 1) for site in sites]
    if len(slots) < 3:
        return None
    doubles = tuple(int(i) for i in match[2][1:-1].split(",")) if match[2] else (1,) if match[0].startswith("(epiethene") else ()
    return [("many", "C" * size, tuple(slots), doubles, 0)], match.end()


def _word(text):
    if many := _many(text):
        return many
    if text.startswith("(["):
        inner = _word(text[1:])
        if inner is not None and text[1 + inner[1]] == ")":
            return inner[0], inner[1] + 2
    if text.startswith("("):
        parts, here = [], 1
        special = re.match(r"\((metheno|azeno|epiethanylylidene|epiethanediylidene"
                           r"|epi(prop|but|pent|hex)(?:\[(\d+)\]en|an)(?:\[1\]yl\[\d+\]ylidene|\[1,\d+\]diylidene))\)", text)
        if special:
            return _special(special), special.end()
        while text[here] != ")":
            part = _simple(text[here:], bool(parts))
            if part is None:
                return None
            parts.append(part[0])
            here += part[1]
        return parts, here + 1
    part = _simple(text, False)
    return ([part[0]], part[1]) if part else None


def _special(match):
    word = match[1]
    if word in ("metheno", "azeno"):
        return [("chain", "C" if word == "metheno" else "N", (), 1, 2)]
    if word.startswith("epieth"):
        return [("chain", "CC", (), 1 if "yly" in word else 2, 2)]
    return [("chain", "C" * _ROOTS[match[2]], (int(match[3]),) if match[3] else (), 2 if "diyl" in word else 1, 2)]


def _simple(text, later):
    """((kind, elements, double bonds, first bond, last bond), length) of one simple bridge."""
    if match := re.match(r"\[(\d),(\d)\](benzeno|epicyclo(prop|but|pent|hept|oct)a)", text):
        size = {None: 6, "prop": 3, "but": 4, "pent": 5, "hept": 7, "oct": 8}[match[4]]
        return ("cycle", "C" * size, (int(match[1]), int(match[2])), 1, 1), match.end()
    if match := re.match(r"\[(\d),(\d)\](furano|thiopheno|pyridino)", text):
        return ("ring", _RINGS[match[3]], (int(match[1]), int(match[2])), 1, 1), match.end()
    if later and text.startswith("epietheno"):
        return ("chain", "CC", (1,), 1, 1), 9
    if match := re.match(r"(prop|but|pent|hex|hept|oct|non|dec)(a)?\[([\d,]+)\](?:di|tri)?eno", text):
        return ("chain", "C" * _ROOTS[match[1]], tuple(map(int, match[3].split(","))), 1, 1), match.end()
    if text.startswith("etheno"):
        return ("chain", "CC", (1,), 1, 1), 6
    if text.startswith("azeno"):
        return ("chain", "N", (), 2, 1), 5
    words = [(word, "C" * size) for word, size in _ALKANO.items()] + list(_ONE.items()) + [
        (word, element * 2) for word, element in _TWO.items()]
    for word, elements in words:
        # Later parts of a composite bridge drop 'epi'.
        forms = [word] + ([word[3:]] if later and word.startswith("epi") else []) + (["oxy"] if later and word == "epoxy" else [])
        for form in sorted(forms, key=len, reverse=True):
            if text.startswith(form):
                return ("chain", elements, (1,) if word == "diazeno" else (), 1, 1), len(form)
    return None


def rebuild(name, frame):
    """The hydrogen-counted graph of the name, given the frame of its fused parent."""
    from .graph_matching import perfect_matching

    halogens, hydro, indicated, bridges, _ = split(name)
    frame = _interior(frame, name)
    elements, bonds = dict(frame[0]), {pair: 1 for pair in frame[1]}
    replaced = _replacements(name)[1]
    fused, fixed, loose, cycles = set(elements), {}, [], []
    # Dependent bridges are written first but read last: their heads are bridge atoms.
    waiting = [(pair, word) for pairs, word in bridges for pair in pairs]
    number = max(int(re.match(r"\d+", locant)[0]) for locant in elements)
    while waiting:
        ready = [row for row in waiting if set(row[0]) <= set(elements)]
        if not ready:
            raise ValueError(name)
        waiting = [row for row in waiting if row not in ready]
        for pair, word in sorted(ready, key=lambda row: sorted(map(_order, row[0]), reverse=True), reverse=True):
            number = _add(elements, bonds, fixed, loose, cycles, pair, word, number)
    # Atoms of a carbon ring take double bonds and hydrogen like the fused system, but apart from it.
    fused |= {i for cycle in cycles for i in cycle}
    for locant, element in replaced:
        if elements[locant] != "C":
            raise ValueError(name)
        elements[locant] = element
    for choice in range(2 ** len(loose)):
        trial = dict(bonds)
        for k, (atom, one, two) in enumerate(loose):
            trial[frozenset((atom, (one, two)[choice >> k & 1]))] = 2
        spent = {}
        for pair, order in trial.items():
            for i in pair:
                spent[i] = spent.get(i, 0) + order
        free = {i: _VALENCE[elements[i]] - spent[i] for i in elements}
        able = {i for i in fused if free[i] > 0}
        if isinstance(hydro, int):
            if loose:
                raise ValueError(f"no locants for hydrogen beside a polyvalent bridge: {name}")
            if len(able) != hydro + len(indicated):
                continue
            saturated = able
        else:
            saturated = set(hydro or ()) | set(indicated)
        if not saturated <= able:
            continue
        double = perfect_matching(able - saturated, [p for p in trial if p <= able - saturated and all(
            len(p & cycle) != 1 for cycle in cycles)])
        if double is None:
            continue
        hydrogens = {i: free[i] - (i in able - saturated) - fixed.get(i, 0) for i in elements}
        for locant, _ in halogens:
            hydrogens[locant] -= 1
        if min(hydrogens.values()) < 0:
            raise ValueError(name)
        return _graph(elements, trial, hydrogens, halogens)
    raise ValueError(name)


def _interior(frame, name):
    """OPSIN letters interior atoms after the periphery; the name may write 4b^1 for one."""
    wanted = set(re.findall(r"\d+[a-z]\^\d+", name))
    inner = [i for i in frame[0] if not i.isdigit()
             and all(not j.isdigit() for pair in frame[1] if i in pair for j in pair)]
    if len(wanted) != 1 or len(inner) != 1:
        return frame
    new = {i: i for i in frame[0]} | {inner[0]: wanted.pop()}
    return {new[i]: symbol for i, symbol in frame[0].items()}, {frozenset(new[i] for i in pair) for pair in frame[1]}


def _order(locant):
    match = re.match(r"(\d+)(.*)", locant)
    return int(match[1]), match[2]


def _add(elements, bonds, fixed, loose, cycles, pair, word, number):
    """Number the bridge from the higher of its two bridgeheads (P-25.4.4)."""
    if word[0][0] == "many":
        _, symbols, slots, places, _ = word[0]
        high = [max((_order(head) for (site, _), head in zip(slots, pair) if site == end), default=(0, ""))
                for end in (1, len(symbols))]
        order = range(1, len(symbols) + 1) if high[0] >= high[1] else range(len(symbols), 0, -1)
        names = {atom: str(number + k) for k, atom in enumerate(order, 1)}
        elements.update((names[atom], symbols[atom - 1]) for atom in order)
        bonds.update((frozenset((names[k], names[k + 1])), 2 if k in places else 1) for k in range(1, len(symbols)))
        for (site, times), head in zip(slots, pair):
            bonds[frozenset((names[site], head))] = times
        return number + len(symbols)
    first_high = _order(pair[0]) > _order(pair[1])
    parts = list(word)
    keys, inner, doubles, ends = [], [], [], []
    for k, (kind, symbols, places, left, right) in enumerate(parts):
        keys.append([(k, n) for n in range(len(symbols))])
        if kind in ("ring", "cycle"):
            size = len(symbols)
            inner += [((k, n), (k, (n + 1) % size)) for n in range(size)]
            ends.append(((k, places[0] - 1), (k, places[1] - 1)))
        else:
            inner += [((k, n), (k, n + 1)) for n in range(len(symbols) - 1)]
            doubles += [((k, n - 1), (k, n)) for n in places]
            ends.append(((k, 0), (k, len(symbols) - 1)))
    inner += [(one[1], two[0]) for one, two in zip(ends, ends[1:])]
    sequence = []
    for k in range(len(parts)) if first_high else reversed(range(len(parts))):
        row = keys[k]
        start, other = ends[k] if first_high else ends[k][::-1]
        if parts[k][0] in ("ring", "cycle"):
            symbols, size = parts[k][1], len(row)
            turns = [[(start[1] + step * n) % size for n in range(size)] for step in (1, -1)]
            turn = min(turns, key=lambda t: ([n for n, i in enumerate(t) if symbols[i] != "C"], t.index(other[1])))
            row = [(k, i) for i in turn]
        elif not first_high:
            row = row[::-1]
        sequence += row
    label = {}
    for atom in sequence:
        number += 1
        label[atom] = str(number)
        elements[str(number)] = parts[atom[0]][1][atom[1]]
    for one, two in inner:
        bonds[frozenset((label[one], label[two]))] = 1
    for one, two in doubles:
        bonds[frozenset((label[one], label[two]))] = 2
    for k, (kind, symbols, _, _, _) in enumerate(parts):
        if kind == "cycle":
            # Cycloprop-1-ene has its hydrogen at C-3, whatever hydro prefixes follow.
            cycles.append(frozenset(label[k, n] for n in range(2 if len(symbols) == 3 else len(symbols))))
        if kind == "ring":
            k = [row[0] for row in parts].index("ring")
            for n, symbol in enumerate(symbols):
                if symbol in "CN":
                    fixed[label[k, n]] = 1  # one ring double bond on each atom
    left, right = parts[0][3], parts[-1][4]
    if (left, right) == (1, 2) and len(label) == 1:
        loose.append((label[0, 0], *pair))  # the double bond may be at either head
        left = right = 1
    if (left, right) == (1, 2) and len(parts) == 1 and len(label) > 1:
        pass
    bonds[frozenset((label[ends[0][0]], pair[0]))] = left
    bonds[frozenset((label[ends[-1][1]], pair[1]))] = right
    return number


def _graph(elements, bonds, hydrogens, halogens):
    mol, place = Chem.RWMol(), {}
    for locant, symbol in elements.items():
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(hydrogens[locant])
        place[locant] = mol.AddAtom(atom)
    for pair in bonds:
        one, two = pair
        mol.AddBond(place[one], place[two], Chem.BondType.SINGLE)
    for locant, symbol in halogens:
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        mol.AddBond(place[locant], mol.AddAtom(atom), Chem.BondType.SINGLE)
    return Chem.MolToSmiles(mol)


def hydrogen_graph(smiles):
    """The same picture of an input structure."""
    source = Chem.MolFromSmiles(smiles)
    mol = Chem.RWMol()
    for atom in source.GetAtoms():
        copy = Chem.Atom(atom.GetSymbol())
        copy.SetNoImplicit(True)
        copy.SetNumExplicitHs(atom.GetTotalNumHs())
        mol.AddAtom(copy)
    for bond in source.GetBonds():
        mol.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return Chem.MolToSmiles(mol)
