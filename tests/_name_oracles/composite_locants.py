"""Test-only reading of names with composite locants, which OPSIN 2.9 rejects.

A phane name (P-26) is expanded node by node: OPSIN reads every component and
every prefix by itself, with its atom locants, and the phane skeleton joins
them. An assembly of three or more rings (P-28.3) is rewritten with primed
locants. Only the name is an input, never the original molecule, and no naming
code of the package under test is imported. Anything outside the grammar gives
None. Configurations are fixed by trying them against the written CIP labels.
"""
from itertools import product
import re

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

_ROOTS = dict(zip(('prop but pent hex hept oct non dec undec dodec tridec tetradec pentadec hexadec '
                   'heptadec octadec nonadec icos henicos docos tricos tetracos').split(), range(3, 25)))
_LOCANT = r"\d+[a-z]?'*(?:\^\d+[a-z]?'*)?"
_LOCANTS = rf"{_LOCANT}(?:,{_LOCANT})*"
_AMPLIFICANTS = r"\d+(?:,\d+)*\([\d,a-z]+\)(?:,\d+(?:,\d+)*\([\d,a-z]+\))*-[a-z\[\](),\d'H-]*?a"
_PHANE = re.compile(
    rf"(?P<head>.*?)(?P<units>{_AMPLIFICANTS}(?:-{_AMPLIFICANTS})*)-?"
    r"(?P<ring>cyclo|bicyclo\[\d+\.\d+\.\d+\]|spiro\[\d+\.\d+\])?(?P<root>" + "|".join(_ROOTS) + r")aphan(?P<tail>e?(?:-.*)?)$")
_UNIT = re.compile(r"-?(\d+(?:,\d+)*\([\d,a-z]+\)(?:,\d+(?:,\d+)*\([\d,a-z]+\))*)-(.*?a)(?=-?\d+(?:,\d+)*\(|$)")
_MULTIPLIERS = {'di': 2, 'tri': 3, 'tetra': 4, 'penta': 5, 'hexa': 6, 'hepta': 7, 'octa': 8,
                'bis': 2, 'tris': 3, 'tetrakis': 4, 'pentakis': 5, 'hexakis': 6}
_ELEMENTS = {'oxa': 8, 'thia': 16, 'selena': 34, 'tellura': 52, 'aza': 7, 'phospha': 15, 'arsa': 33,
             'sila': 14, 'germa': 32, 'stanna': 50, 'bora': 5}
_SUFFIXES = ('carboxylic acid', 'carboxamide', 'carbonitrile', 'carbaldehyde', 'sulfonic acid',
             'sulfonamide', 'one', 'thione', 'imine', 'ol', 'thiol', 'amine')
_ASSEMBLY = re.compile(r"(?<![\d^])([1-9])\^(\d+[a-z]?)")

_SPIRO_ENE = re.compile(r"(?P<front>.*spiro\[[a-z]+-\d+,\d+'-.*)ane\]-(?P<locants>(?:\d+'(?:\(\d+'\))?,)*\d+'\(\d+'\)"
                        r"(?:,\d+'(?:\(\d+'\))?)*)-(?P<count>[a-z]+?)en(?:e$|(?P<suffix>-.*))")


# [2(3')Z,3E]-…[2,3'-biindolyliden]-…: the double bond joins the two cited atoms of the assembly.
_ASSEMBLY_YLIDENE = re.compile(r"\[(?P<labels>[^\[\]]*\([^\[\]]*)\]-(?P<rest>.*\[(?P<a>\d+[a-z]?),(?P<b>\d+[a-z]?')-bi[a-z]+yliden.*)")


def _split(text):
    """Top-level fields of a prefix string: (locants, word)."""
    fields, start, depth, i = [], 0, 0, 0
    field = re.compile(rf"-?({_LOCANT}(?:H?,{_LOCANT})*)(H|lambda\d|)-")
    while i < len(text):
        if text[i] in '([{':
            depth += 1
        elif text[i] in ')]}':
            depth -= 1
        elif depth == 0 and (i == 0 or text[i] == '-' or text[i - 1] == '-') and (match := field.match(text, i)):
            fields.append([match[1], match[2], match.end(), i])
            i = match.end()
            continue
        i += 1
    if not fields or fields[0][3]:
        return None
    ends = [f[3] for f in fields[1:]] + [len(text)]
    return [(f[0].replace('H', '').split(','), f[1], text[f[2]:end].strip('-')) for f, end in zip(fields, ends)]


def _located(parse, name):
    """Molecule with a ``locant`` property from extended SMILES."""
    value = parse(name) if name else ''
    if not value:
        return None
    text, _, labels = value.partition(' |')
    mol = Chem.MolFromSmiles(text, sanitize=False)
    if mol is None:
        return None
    labels = labels.strip('|$').removeprefix('_AV:').split(';')
    if len(labels) != mol.GetNumAtoms():
        return None
    mol.UpdatePropertyCache(strict=False)
    Chem.Kekulize(mol)
    for atom, label in zip(mol.GetAtoms(), labels):
        atom.SetProp('locant', label.split(',')[0])
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    return mol


def _repeat(word, count):
    """The unit of a multiplied word."""
    if count == 1:
        return word
    for term, number in _MULTIPLIERS.items():
        if number == count and word.startswith(term) and len(word) > len(term):
            return word[len(term):]
    return None


class _Graph:
    def __init__(self):
        self.mol, self.at = Chem.RWMol(), {}

    def add(self, part, skip=()):
        order = {a.GetIdx(): self.mol.AddAtom(a) for a in part.GetAtoms() if a.GetIdx() not in skip}
        for bond in part.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a in order and b in order:
                self.mol.AddBond(order[a], order[b], bond.GetBondType())
        return order

    def take(self, index, count):
        atom = self.mol.GetAtomWithIdx(index)
        if atom.GetNumExplicitHs() < count:
            raise ValueError('no hydrogen to replace')
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() - count)

    def join(self, a, b, order=1):
        self.take(a, order)
        self.take(b, order)
        self.bond(a, b, order)

    def bond(self, a, b, order):
        self.mol.AddBond(a, b, {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}[order])

    def attach(self, parse, word, sites, suffix=False):
        name = 'bismuthan' + ('e' if word[0] not in 'aeiou' else '') + word if suffix else f'({word})bismuthane'
        part = _located(parse, name)
        if part is None:
            raise ValueError(word)
        bismuth, = [a for a in part.GetAtoms() if a.GetAtomicNum() == 83]
        bond, = bismuth.GetBonds()
        order = int(bond.GetBondTypeAsDouble())
        root = bond.GetOtherAtomIdx(bismuth.GetIdx())
        for site in sites:
            new = self.add(part, {bismuth.GetIdx()})
            self.take(site, order)
            self.bond(site, new[root], order)


def _skeleton(ring, size):
    if not ring or ring == 'cyclo':
        edges = [(i, i + 1) for i in range(1, size)]
        return edges + ([(size, 1)] if ring else [])
    numbers = [int(n) for n in re.findall(r'\d+', ring)]
    if ring.startswith('spiro'):
        small = numbers[0]
        return ([(i, i + 1) for i in range(1, size)] + [(small + 1, 1), (size, small + 1)])
    main = sum(numbers[:2]) + 2
    edges = [(i, i + 1) for i in range(1, main)] + [(main, 1)]
    if numbers[2]:
        edges += [(i, i + 1) for i in range(main + 1, size)] + [(1, main + 1), (size, numbers[0] + 2)]
    else:
        edges += [(1, numbers[0] + 2)]
    return edges


def _phane(match, parse):
    size = _ROOTS.get(match['root'])
    if size is None:
        return None
    head, tail = match['head'], match['tail']
    stereo = ''
    if block := re.match(rf"\(((?:{_LOCANT}[RSrsEZ],?)+)\)-", head):
        stereo, head = block[1], head[block.end():]
    fields = _split(head) if head else []
    if fields is None:
        return None
    # A lambda, hydro or indicated hydrogen field belongs to a component.
    marks = {}
    substituents, atoms = [], {}
    for locants, hydrogen, word in fields:
        if hydrogen.startswith('lambda'):
            for loc in locants:
                marks.setdefault(int(loc.partition('^')[0]), []).append(('l' + hydrogen[-1], loc.partition('^')[2]))
            if word:
                return None
            continue
        if hydrogen:
            for loc in locants:
                marks.setdefault(int(loc.partition('^')[0]), []).append(('H', loc.partition('^')[2]))
            if word:
                return None
            continue
        if word.endswith('hydro'):
            for loc in locants:
                marks.setdefault(int(loc.partition('^')[0]), []).append(('hydro', loc.partition('^')[2]))
            continue
        unit = _repeat(word, len(locants))
        if unit in _ELEMENTS:
            atoms.update((int(loc), _ELEMENTS[unit]) for loc in locants)
        elif unit:
            substituents.append((locants, unit.strip('()[]{}') if unit[0] in '([{' and _closed(unit) else unit))
        else:
            return None
    # The suffix part: added hydrogen, unsaturation, principal groups.
    pi, suffixes = [], []
    if pair := re.search(rf"({_LOCANT})\(({_LOCANT})H\)-", tail):
        # The suffix atom and the added hydrogen are a dihydro pair of the component.
        for loc in pair.groups():
            marks.setdefault(int(loc.partition('^')[0]), []).append(('hydro', loc.partition('^')[2]))
        tail = tail[:pair.end(1)] + tail[pair.end() - 1:]
    pieces = re.findall(rf"-((?:{_LOCANT}(?:\({_LOCANT}\))?,?)+)-([a-z ]+?)(?=-|\(|$)|\(((?:{_LOCANT}H,?)+)\)", tail)
    for locants, word, added in pieces:
        if added:
            for loc in added.replace('H', '').split(','):
                marks.setdefault(int(loc.partition('^')[0]), []).append(('H', loc.partition('^')[2]))
            continue
        locants = re.findall(rf"{_LOCANT}(?:\({_LOCANT}\))?", locants)
        bare = _repeat(word, len(locants)) or ''
        bare = bare if len(locants) == 1 else bare.lstrip('a') if bare.startswith(('aene', 'aen', 'ayne')) else bare
        if bare in ('ene', 'en', 'yne', 'yn'):
            pi += [(loc, 2 if bare.startswith('en') else 3) for loc in locants]
        elif bare in _SUFFIXES:
            suffixes.append((locants, bare))
        else:
            return None
    # Suffixes in -one on mancude components need their added hydrogen.
    nodes = {}
    for unit in _UNIT.finditer(match['units']):
        spots = re.findall(r'((?:\d+,)*\d+)\(([\d,a-z]+)\)', unit[1])
        numbers = [(int(n), links.split(',')) for group, links in spots for n in group.split(',')]
        word = _repeat(unit[2], len(numbers))
        if not word:
            return None
        for number, links in numbers:
            nodes[number] = (word.strip('()') if word[0] == '(' else word, links)
    graph, where = _Graph(), {}
    for number in range(1, size + 1):
        if number not in nodes:
            element = atoms.get(number, 6)
            atom = Chem.Atom(element)
            valence = {8: 2, 16: 2, 34: 2, 52: 2, 7: 3, 15: 3, 33: 3, 5: 3}.get(element, 4)
            for kind, _ in marks.get(number, ()):
                valence = int(kind[1:]) if kind.startswith('l') else valence
            atom.SetNumExplicitHs(valence)
            atom.SetNoImplicit(True)
            where[str(number)] = graph.mol.AddAtom(atom)
            continue
        word, _ = nodes[number]
        by = {}
        for kind, loc in marks.get(number, ()):
            by.setdefault(kind, []).append(loc)
        candidates = [word[:-1] + 'e', word[:-1]]
        lead = ''.join(','.join(f'{loc}{kind.replace("l", "lambda")}' for loc in locs) + '-'
                       for kind, locs in by.items() if kind.startswith('l'))
        hydro = by.get('hydro', [])
        if hydro:
            lead = ','.join(hydro) + '-' + {2: 'di', 4: 'tetra', 6: 'hexa', 8: 'octa', 10: 'deca',
                                           12: 'dodeca'}[len(hydro)] + 'hydro' + ('-' + lead if lead else '')
            lead += '-' if by.get('H') and not lead.endswith('-') else ''
        lead += ','.join(loc + 'H' for loc in by['H']) + '-' if by.get('H') else ''
        part = next((p for text in candidates if (p := _located(parse, lead + text)) is not None), None)
        if part is None:
            return None
        for i, new in graph.add(part).items():
            where[f"{number}^{part.GetAtomWithIdx(i).GetProp('locant')}"] = new
    links = {n: list(row[1]) for n, row in nodes.items()}
    skeleton = _skeleton(match['ring'], size)
    follow = {}
    # P-26.4.2.1: component locants are cited in the order of the skeleton.
    for a, b in skeleton:
        follow.setdefault(a, []).append(b)
        follow.setdefault(b, []).append(a)
    for n, row in follow.items():
        row.sort()

    def site(n, other):
        if n not in links:
            return where[str(n)]
        return where[f'{n}^{links[n][follow[n].index(other)]}']

    orders = {}
    for loc, order in pi:
        if base := re.fullmatch(rf"({_LOCANT})\(({_LOCANT})\)", loc):
            ends = [int(base[k].partition('^')[0]) for k in (1, 2)]
            if ends[0] != ends[1]:      # P-31.1.6.1 (2): 6(7^5) is a bond of the simplified skeleton
                orders[frozenset(ends)] = order
                continue
            pair = (where[base[1]], where[base[2]])
        elif '^' in loc:
            head_, _, end = loc.partition('^')
            pair = (where[loc], where[f'{head_}^{int(end) + 1}'])
        else:
            n = int(loc)
            pair = (site(n, n + 1), site(n + 1, n))
            orders[frozenset((n, n + 1))] = order
            continue
        graph.take(pair[0], order - 1)
        graph.take(pair[1], order - 1)
        graph.mol.GetBondBetweenAtoms(*pair).SetBondType(
            Chem.BondType.DOUBLE if order == 2 else Chem.BondType.TRIPLE)
    for a, b in skeleton:
        graph.join(site(a, b), site(b, a), orders.get(frozenset((a, b)), 1))
    for locants, word in substituents:
        graph.attach(parse, word, [where[loc] for loc in locants])
    for locants, word in suffixes:
        graph.attach(parse, word, [where[loc] for loc in locants], suffix=True)
    mol = graph.mol.GetMol()
    for index, atom in enumerate(mol.GetAtoms()):
        atom.SetNoImplicit(True)
    Chem.SanitizeMol(mol)
    places = {loc: i for loc, i in where.items()}
    return _configured(mol, places, stereo)


def _closed(text):
    """Whether the first mark closes at the end of the text."""
    depth = 0
    for i, char in enumerate(text):
        depth += (char in '([{') - (char in ')]}')
        if not depth:
            return i == len(text) - 1
    return False


def _configured(mol, places, stereo):
    """The unique configuration that carries the written labels."""
    labels = {places[item[:-1]]: item[-1] for item in stereo.split(',') if item}
    if not labels:
        return Chem.MolToSmiles(mol)
    if len(labels) > 8 or any(label in 'EZ' for label in labels.values()):
        return None
    found = set()
    for tags in product((Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW), repeat=len(labels)):
        trial = Chem.Mol(mol)
        for i, tag in zip(labels, tags):
            trial.GetAtomWithIdx(i).SetChiralTag(tag)
        rdCIPLabeler.AssignCIPLabels(trial)
        if all(trial.GetAtomWithIdx(i).HasProp('_CIPCode') and trial.GetAtomWithIdx(i).GetProp('_CIPCode') == label
               for i, label in labels.items()):
            found.add(Chem.MolToSmiles(trial))
    return found.pop() if len(found) == 1 else None


def recover_composite_locants(name, parse_located):
    """SMILES of a phane or assembly name with composite locants, or None."""
    text = name.replace('′′′', "'''").replace('′′', "''").replace('′', "'").replace('λ', 'lambda')
    if match := _PHANE.match(text):
        try:
            return _phane(match, parse_located)
        except (KeyError, ValueError, IndexError, RuntimeError):
            return None
    if '(azano' in text:
        # OPSIN knows the bridge under its other name, epimino (P-25.4.2.1.2).
        value = parse_located(text.replace('(azano', '(epimino'))
        return value.partition(' |')[0] or None
    if match := _SPIRO_ENE.match(text):
        # OPSIN reads 1'(12') only unprimed, inside its own spiro component.
        inside = match['locants'].replace("'", '')
        value = parse_located(f"{match['front']}a-{inside}-{match['count']}ene]{match['suffix'] or ''}")
        return value.partition(' |')[0] or None
    if match := _ASSEMBLY_YLIDENE.fullmatch(text):
        # OPSIN reads the descriptor of that bond with its lower locant only.
        joint = f"{match['a']}({match['b']})"
        if match['labels'].count(joint) != 1 or match['labels'].count('(') != 1:
            return None
        value = parse_located(f"({match['labels'].replace(joint, match['a'])})-{match['rest']}")
        return value.partition(' |')[0] or None
    if '^' not in text or not re.search(r"-(?:ter|quater|quinque|sexi)[a-z(\[]", text):
        return None
    primed = _ASSEMBLY.sub(lambda m: m[2] + "'" * (int(m[1]) - 1), text)
    value = parse_located(primed)
    return value.partition(' |')[0] or None
