"""P-67 names on one mononuclear noncarbon acid, read ligand by ligand.

The acid is found from its centre: the number of multiple-bonded groups and of
substituents (hydrogen, organyl or hydride groups) selects the parent acid of
P-67.1.1, and every other ligand is an acid group or a replacement of one
(P-67.1.2). The class of the name follows P-41: a free acid, then an
anhydride, an ester, an acid halide or pseudohalide, an amide, a hydrazide.
Ligands of a lower class than the one named become infixes; acyl and other
acid residues beside a free acid become prefixes on the acid with one acid
group fewer.

Every heavy atom must be owned once. The reader declines rings at the centre,
stereochemistry, isotopes, radicals, and any other group of the molecule that
is as senior as the acid class it found.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field

from .branch_rules import collect_subtree
from .constants import MULT
from .formatting import (_is_composite_substituent_name, enclose_name_unit, format_prefixes, multiply_component,
                         prefix_alphabetization_key)
from .naming_methods import MethodDecision
from .heteroatom_prefixes import branch_prefix

RULE = 'P-67.1.1/P-67.1.2/P-67.1.3/P-41'

CHALCOGENS = {8: 'O', 16: 'S', 34: 'Se', 52: 'Te'}
_REPLACE = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_HALIDES = {9: 'fluorid', 17: 'chlorid', 35: 'bromid', 53: 'iodid'}
_HALIDE_ORDER = ('fluorid', 'chlorid', 'bromid', 'iodid')
_SYMBOL = {5: 'B', 7: 'N', 14: 'Si', 15: 'P', 16: 'S', 33: 'As', 34: 'Se', 51: 'Sb', 52: 'Te'}
# (element, multiple bonds, acid sites): the stem by number of substituents.
_GROUP15 = {15: ('phosphor', 'phosphon', 'phosphin'), 33: ('arsor', 'arson', 'arsin'),
            51: ('stibor', 'stibon', 'stibin'), 7: ('nitror', 'azon', 'azin')}
_GROUP16 = {16: 'sulfur', 34: 'selen', 52: 'tellur'}
_HALOGEN = {9: 'fluor', 17: 'chlor', 35: 'brom', 53: 'iod'}
CENTRES = frozenset({5, 7, 9, 14, 15, 16, 17, 33, 34, 35, 51, 52, 53})

ACID, ANHYDRIDE, ESTER, HALIDE, AMIDE, HYDRAZIDE = range(6)


@dataclass
class Ligand:
    """One ligand of the centre.

    ``kind`` is oxo, imido, hydrazono, nitrido, acid, anion, ester, anhydride,
    peroxy, halide, amide, hydrazide or substituent; ``word`` its infix;
    ``cuts`` the (branch root, host) pairs that need names.
    """
    kind: str
    word: str = ''
    atoms: frozenset = frozenset()
    chalcogens: tuple = ()             # P-67.1.3.2 element locants
    cuts: tuple = ()
    double: bool = False
    pseudo: str = ''

    def become_substituent(self):
        self.kind, self.word, self.chalcogens, self.atoms = 'substituent', '', (), frozenset()


@dataclass
class Centre:
    atom: int
    ligands: list = field(default_factory=list)
    hydrogens: int = 0

    def of(self, *kinds):
        return [row for row in self.ligands if row.kind in kinds]


def order(mol, a, b):
    return mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble()


def _others(atom, *blocked):
    return [n for n in atom.GetNeighbors() if n.GetIdx() not in blocked]


def is_acyl_carbon(mol, atom, blocked):
    """A carbon atom that makes a chalcogen link to it an anhydride."""
    if atom.GetAtomicNum() != 6 or atom.GetIsAromatic():
        return False
    return any(order(mol, atom.GetIdx(), n.GetIdx()) >= 2
               and n.GetAtomicNum() in (7, 8, 16, 34, 52) for n in _others(atom, blocked))


def is_acid_centre(mol, atom, blocked):
    """A noncarbon atom that forms an acid with the chalcogen ``blocked``."""
    number = atom.GetAtomicNum()
    if number in _HALOGEN:
        return True
    if number not in CENTRES or atom.IsInRing():
        return False
    if number == 7:
        return any(n.GetAtomicNum() == 8 and (order(mol, atom.GetIdx(), n.GetIdx()) == 2
                                              or n.GetFormalCharge() == -1)
                   for n in _others(atom, blocked))
    if number in _GROUP16:
        return any(order(mol, atom.GetIdx(), n.GetIdx()) == 2 for n in _others(atom, blocked))
    return number != 14


def _pseudohalide(mol, atom, centre):
    """Infix, class word stem and atoms of a pseudohalide ligand."""
    idx, number = atom.GetIdx(), atom.GetAtomicNum()
    rest = _others(atom, centre)
    if len(rest) != 1 or atom.GetTotalNumHs():
        return None
    second = rest[0]
    if number == 6 and order(mol, idx, second.GetIdx()) == 3 and second.GetAtomicNum() == 7 \
            and second.GetDegree() == 1:
        return 'cyanid', frozenset({idx, second.GetIdx()})
    if number == 7 and second.GetAtomicNum() == 6 and second.GetDegree() == 1 \
            and order(mol, idx, second.GetIdx()) == 3:
        return 'isocyanid', frozenset({idx, second.GetIdx()})
    tail = _others(second, idx)
    if len(tail) != 1 or tail[0].GetDegree() != 1 or second.GetTotalNumHs():
        return None
    atoms = frozenset({idx, second.GetIdx(), tail[0].GetIdx()})
    last = tail[0].GetAtomicNum()
    if number == 7 and second.GetAtomicNum() == 7 and last == 7:
        return 'azid', atoms
    if (number == 7 and second.GetAtomicNum() == 6 and last in CHALCOGENS
            and order(mol, idx, second.GetIdx()) == 2):
        return 'iso' + {8: '', 16: 'thio', 34: 'seleno', 52: 'telluro'}[last] + 'cyanatid', atoms
    if (number in CHALCOGENS and second.GetAtomicNum() == 6 and last == 7
            and order(mol, second.GetIdx(), tail[0].GetIdx()) == 3):
        return {8: '', 16: 'thio', 34: 'seleno', 52: 'telluro'}[number] + 'cyanatid', atoms
    return None


def _chalcogen_ligand(mol, atom, centre):
    idx, number = atom.GetIdx(), atom.GetAtomicNum()
    word = _REPLACE.get(number, '')
    symbol = CHALCOGENS[number]
    rest = _others(atom, centre)
    if atom.GetFormalCharge() == -1 and not rest:
        return Ligand('anion', word, frozenset({idx}), (symbol,))
    if atom.GetFormalCharge() or len(rest) > 1:
        return None
    if not rest:
        return (Ligand('acid', word, frozenset({idx}), (symbol,))
                if atom.GetTotalNumHs() == 1 else None)
    second = rest[0]
    if order(mol, idx, second.GetIdx()) != 1:
        return None
    if second.GetAtomicNum() in CHALCOGENS and not second.GetFormalCharge():
        # P-67.1.2.3.2: the peroxoic acids and their chalcogen analogues.
        tail = _others(second, idx)
        if any(order(mol, second.GetIdx(), t.GetIdx()) != 1 for t in second.GetNeighbors()):
            return Ligand('substituent', cuts=((idx, centre),))
        pair = Counter((number, second.GetAtomicNum()))
        words = [_REPLACE[z] for z in (34, 16, 52) if pair[z]]
        if len(words) > 1 or len(tail) > 1:
            return None
        text = ('di' if max(pair.values()) == 2 and words else '') + ''.join(words) + 'peroxo'
        atoms = frozenset({idx, second.GetIdx()})
        locant = (symbol + CHALCOGENS[second.GetAtomicNum()],)
        if not tail and second.GetTotalNumHs() == 1:
            return Ligand('acid', text, atoms, locant)
        if tail and tail[0].GetAtomicNum() == 6 and not is_acyl_carbon(mol, tail[0], second.GetIdx()):
            return Ligand('ester', text, atoms, locant, ((tail[0].GetIdx(), second.GetIdx()),))
        if tail and is_acid_centre(mol, tail[0], second.GetIdx()):
            return Ligand('anhydride', '', frozenset(), (), ((idx, centre),))
        return None
    if second.GetAtomicNum() == 6 and not is_acyl_carbon(mol, second, idx) \
            and not any(b.GetBondTypeAsDouble() == 3 for b in second.GetBonds()) or (
                # P-65.6.3.4.1: a ring nitrogen atom counts as an organyl group.
                second.GetAtomicNum() == 7 and second.IsInRing() and not second.GetFormalCharge()) or (
                second.GetAtomicNum() in (14, 32, 50, 82) and all(
                    n.GetAtomicNum() in (1, 6, second.GetAtomicNum()) for n in _others(second, idx))):
        return Ligand('ester', word, frozenset({idx}), (symbol,), ((second.GetIdx(), idx),))
    if is_acyl_carbon(mol, second, idx) or is_acid_centre(mol, second, idx):
        return Ligand('anhydride', word, frozenset({idx}), (symbol,), ((idx, centre),))
    return Ligand('substituent', cuts=((idx, centre),))


def _nitrogen_ligand(mol, atom, centre):
    idx = atom.GetIdx()
    if atom.GetFormalCharge() or atom.IsInRing() or atom.GetIsAromatic():
        return None
    rest = _others(atom, centre)
    nitrogens = [n for n in rest if n.GetAtomicNum() == 7]
    bond = order(mol, idx, centre)
    if bond == 3:
        return Ligand('nitrido', 'nitrid', frozenset({idx}), double=True)
    if bond == 2:
        if len(rest) > 1:
            return None
        if nitrogens and not nitrogens[0].GetFormalCharge() and order(mol, idx, nitrogens[0].GetIdx()) == 1:
            far = nitrogens[0]
            cuts = tuple((n.GetIdx(), far.GetIdx()) for n in _others(far, idx))
            if any(order(mol, a, b) != 1 for a, b in cuts):
                return None
            return Ligand('hydrazono', 'hydrazon', frozenset({idx, far.GetIdx()}), (), cuts, True)
        cuts = tuple((n.GetIdx(), idx) for n in rest)
        if any(order(mol, a, b) != 1 for a, b in cuts):
            return None
        return Ligand('imido', 'imid', frozenset({idx}), (), cuts, True)
    if any(order(mol, idx, n.GetIdx()) != 1 for n in rest):
        # A ylidene group on the amide nitrogen would take the N locant.
        if len(rest) != 1:
            return None
        if rest[0].GetAtomicNum() != 6:
            return None
        return Ligand('amide', 'amid', frozenset({idx}), (), ((rest[0].GetIdx(), idx),))
    if len(nitrogens) == 1 and not nitrogens[0].GetFormalCharge() and not nitrogens[0].IsInRing():
        far = nitrogens[0]
        if not any(n.GetAtomicNum() == 7 for n in _others(far, idx)):
            cuts = (*((n.GetIdx(), idx) for n in rest if n.GetIdx() != far.GetIdx()),
                    *((n.GetIdx(), far.GetIdx()) for n in _others(far, idx)))
            return Ligand('hydrazide', 'hydrazid', frozenset({idx, far.GetIdx()}), (), cuts)
    return Ligand('amide', 'amid', frozenset({idx}), (), tuple((n.GetIdx(), idx) for n in rest))


def read_centre(mol, atom, bridges=()):
    """Classify every ligand of an acid centre, or return None."""
    centre, number = atom.GetIdx(), atom.GetAtomicNum()
    if number not in CENTRES or atom.IsInRing() or atom.GetIsotope() or atom.GetNumRadicalElectrons():
        return None
    out = Centre(centre, [], atom.GetTotalNumHs())
    if out.hydrogens and number not in (5, 7, 15, 33, 51):
        return None
    dative = 0
    for neighbour in atom.GetNeighbors():
        idx = neighbour.GetIdx()
        if idx in bridges:
            continue
        bond, z = order(mol, centre, idx), neighbour.GetAtomicNum()
        if atom.GetFormalCharge() > 0 and bond == 1 and z == 8 and neighbour.GetDegree() == 1 \
                and neighbour.GetFormalCharge() == -1 and dative < atom.GetFormalCharge():
            dative += 1
            out.ligands.append(Ligand('oxo', '', frozenset({idx}), ('O',), (), True))
            continue
        if z in CHALCOGENS and bond == 2:
            if neighbour.GetDegree() != 1 or neighbour.GetFormalCharge():
                return None
            ligand = Ligand('oxo', _REPLACE.get(z, ''), frozenset({idx}), (CHALCOGENS[z],), (), True)
        elif bond == 1 and z in _HALIDES and neighbour.GetDegree() == 1:
            ligand = Ligand('halide', _HALIDES[z], frozenset({idx}))
        elif bond != 1 and z != 7:
            return None
        else:
            pseudo = _pseudohalide(mol, neighbour, centre) if bond == 1 else None
            if pseudo is not None:
                ligand = Ligand('halide', pseudo[0], pseudo[1])
            elif z == 7 and bond == 1 and number in (15, 33, 51) and neighbour.IsInRing() \
                    and not neighbour.GetFormalCharge():
                # P-67.1.2.4.2: (piperidin-1-yl)phosphonic acid, a ring on the central atom.
                ligand = Ligand('substituent', cuts=((idx, centre),))
            elif z == 7:
                ligand = _nitrogen_ligand(mol, neighbour, centre)
            elif z in CHALCOGENS and bond == 1:
                ligand = _chalcogen_ligand(mol, neighbour, centre)
            elif z in (6, 14, 15, 32, 33, 50, 51, 82, 83):
                ligand = Ligand('substituent', cuts=((idx, centre),))
            else:
                return None
        if ligand is None:
            return None
        out.ligands.append(ligand)
    if atom.GetFormalCharge() != dative:
        return None
    return out


_NON_SITES = ('substituent', 'oxo', 'imido', 'hydrazono', 'nitrido')


def parent_acid(number, centre, bridges=0):
    """(stem, higher state, style) of the parent acid; style is infix or prefix."""
    subs = centre.hydrogens + len(centre.of('substituent'))
    nitrido = len(centre.of('nitrido'))
    doubles = len([row for row in centre.ligands if row.double]) - nitrido
    sites = len(centre.ligands) - doubles - nitrido - len(centre.of('substituent')) + bridges
    if nitrido:
        doubles, sites = doubles + nitrido, sites + nitrido
    if number in _GROUP15:
        if number == 7 and doubles == 2 and not subs and sites == 1:
            return 'nitr', True, 'prefix'
        if number == 7 and doubles == 1 and not subs and sites == 1:
            return 'nitr', False, 'prefix'
        if doubles > 1 or subs > 2 or subs + sites != 3 or not sites:
            return None
        if number == 7 and not doubles and (subs > 1 or not subs and sites != 3):
            return None                      # hydroxylamine and its derivatives
        stem = _GROUP15[number][subs]
        if number == 7 and not doubles and not subs:
            stem = 'azor'
        return stem, bool(doubles), 'infix'
    if number == 5:
        if doubles or subs > 2 or subs + sites != 3 or not sites:
            return None
        return ('bor', 'boron', 'borin')[subs], True, 'infix'
    if number == 14:
        return ('silic', True, 'prefix') if not (doubles or subs) and sites == 4 else None
    if number in _GROUP16:
        if subs or sites != 2 or doubles not in (1, 2):
            return None
        return _GROUP16[number], doubles == 2, 'infix'
    if subs or sites != 1 or doubles > 3:
        return None
    return _HALOGEN[number], doubles, 'halogen'


def join_infixes(stem, words):
    """P-67.1.2.3: alphabetical infixes, with o before a consonant."""
    text = stem
    for word, count in sorted(Counter(words).items()):
        compound = word.endswith('peroxo') and word != 'peroxo'
        unit = (('', 'bis', 'tris', 'tetrakis')[count - 1] + '(' + word) if compound else (
            (MULT[count] if count > 1 else '') + word)
        if text[-1] not in 'aeio' and unit[0] not in 'aeiou':
            text += 'o'
        text += unit
    return text


def _ending(stem, words, higher, ion):
    if ion and not words and stem in ('phosphor', 'sulfur'):
        return stem[:-2] + ('ate' if higher else 'ite')      # phosphate, sulfite
    text = join_infixes(stem, words)
    ending = ('ate' if ion else 'ic') if higher else ('ite' if ion else 'ous')
    if text.endswith('peroxo') and '(' in text:
        return text + ending + ')'
    if ending == 'ous' and text.endswith('o'):
        text = text[:-1]                     # phosphonothious acid
    return text + ending


def _prefix_ending(stem, words, higher, ion, style):
    """Acids whose replacements are prefixes: silicic, nitric, nitrous, halogen."""
    grouped = []
    for word, count in sorted(Counter(words).items()):
        unit = {'amid': 'amido', 'imid': 'imido', 'hydrazid': 'hydrazido'}.get(word, word)
        unit = re.sub(r'atid$', 'ato', unit)
        unit = re.sub(r'id$', 'ido' if word in ('azid', 'cyanid', 'isocyanid') else 'o', unit)
        grouped.append((MULT[count] if count > 1 else '') + unit)
    head = ''.join(grouped)
    if style == 'halogen':
        from .halogen_oxoacids import ADJECTIVES
        return head, stem
    if stem == 'silic':
        return head + ('silicate' if ion else 'silicic')
    return head + stem + (('ate' if ion else 'ic') if higher else ('ite' if ion else 'ous'))


def acid_word(number, centre, words, ion=False):
    """The adjective (or anion name) of the parent acid with its replacements."""
    parent = parent_acid(number, centre)
    if parent is None:
        return ''
    stem, higher, style = parent
    if style == 'halogen':
        if words:
            return ''
        from .halogen_oxoacids import ADJECTIVES
        rows = ADJECTIVES[number]
        if higher >= len(rows):
            return ''
        word = rows[higher]
        return re.sub('ous$', 'ite', re.sub('ic$', 'ate', word)) if ion else word
    if style == 'prefix':
        return _prefix_ending(stem, words, higher, ion, style)
    if stem in ('selen', 'tellur') and words:
        return ''
    return _ending(stem, words, higher, ion)


# ---------------------------------------------------------------- the rest


def organic_rank(mol, owned, compared=(), shared=-1):
    """P-41 rank of the most senior characteristic group outside ``owned``.

    Returns the constants above, 6 for anything lower, -1 for a carboxylic or
    sulfonic acid or for a group that is not understood. ``compared`` holds
    acid centres already ranked against the one being named. ``shared`` is the
    rank of an acyl group on a nitrogen atom of ``owned``.
    """
    best = 9
    for atom in mol.GetAtoms():
        idx, number = atom.GetIdx(), atom.GetAtomicNum()
        if idx in owned or idx in compared:
            continue
        if number in (16, 34, 52) and any(order(mol, idx, n.GetIdx()) == 2 for n in atom.GetNeighbors()) \
                and not atom.GetIsAromatic():
            rank = _acyl_rank(mol, atom, owned, shared)
        elif is_acyl_carbon(mol, atom, -1):
            rank = _acyl_rank(mol, atom, owned, shared)
        elif number in CENTRES - {7, 9, 16, 17, 34, 35, 52, 53}:
            rank = _centre_rank(mol, atom, owned)
        elif number == 7 and atom.GetFormalCharge() == 1 and any(
                n.GetTotalNumHs() and n.GetAtomicNum() == 8 for n in atom.GetNeighbors()):
            rank = -1
        elif number in _HALOGEN and atom.GetDegree() > 1:
            rank = -1
        else:
            continue
        best = min(best, rank)
    return best


def _acyl_rank(mol, atom, owned, shared):
    rank = 6
    for n in atom.GetNeighbors():
        z, bond = n.GetAtomicNum(), order(mol, atom.GetIdx(), n.GetIdx())
        if bond != 1:
            continue
        if z in CHALCOGENS:
            if n.GetDegree() == 1:
                return -1
            if n.IsInRing():
                continue                      # a lactone is a heterocycle
            if n.GetIdx() in owned:
                continue                      # this anhydride is the class being named
            other = _others(n, atom.GetIdx())[0]
            if atom.GetAtomicNum() == 6 and other.GetAtomicNum() == 7 and not other.IsInRing():
                continue                      # an acylated oxime is a pseudoketone (P-65.6.3.4.1)
            rank = min(rank, ANHYDRIDE if is_acyl_carbon(mol, other, n.GetIdx()) or is_acid_centre(mol, other, n.GetIdx())
                       else ESTER)
        elif z in _HALIDES:
            rank = min(rank, HALIDE)
        elif z == 7 and not n.IsInRing():
            if n.GetIdx() in owned:
                rank = min(rank, shared)      # an amide of two acids
            else:
                rank = min(rank, HYDRAZIDE if any(m.GetAtomicNum() == 7 for m in n.GetNeighbors())
                           else AMIDE)
    return rank


def _centre_rank(mol, atom, owned):
    for n in atom.GetNeighbors():
        if n.GetAtomicNum() in CHALCOGENS and order(mol, atom.GetIdx(), n.GetIdx()) == 1:
            if n.GetDegree() == 1 and atom.GetAtomicNum() != 14:
                return -1
            if atom.GetAtomicNum() != 14 and not n.IsInRing():
                return ESTER if n.GetIdx() not in owned else 6
        if n.GetAtomicNum() in _HALIDES and atom.GetAtomicNum() not in (5, 14):
            return HALIDE
    return 6


# ---------------------------------------------------------------- the name


class Declined(Exception):
    pass


def branch(mol, Chem, root, host, used):
    """Name one branch and record its atoms; every atom is used once."""
    atoms = frozenset(collect_subtree(mol, root, host))
    if atoms & used:
        raise Declined
    found = branch_prefix(mol, Chem, root, host)
    if found is None:
        raise Declined
    text = found[0]
    used.update(atoms)
    return text


def unambiguous_esters(ligands, replaced_bridge):
    """Every acid group is esterified and no other chalcogen could carry one."""
    return not replaced_bridge and not any(
        row.kind in ('acid', 'anion') or row.kind == 'oxo' and row.word for row in ligands) and not any(
        row.kind == 'oxo' for row in ligands)


def ester_words(rows, uniform):
    """Alphabetical organyl words; ``rows`` holds (locant, organyl)."""
    from .heteroatom_prefixes import enclosed
    grouped = {}
    for locant, text in rows:
        grouped.setdefault(text, []).append(locant)
    out = []
    for text, locants in sorted(grouped.items(), key=lambda row: prefix_alphabetization_key(row[0])):
        count = len(locants)
        word = text if count == 1 else multiply_component(
            text, count, nature='compound' if _is_composite_substituent_name(text) else None)
        if not word:
            raise Declined
        if not uniform and count == 1 and text != 'tert-butyl':
            word = enclosed(word)               # 4-(1,3-dioxan-2-yl) 2-methyl, OO-(cyanomethyl)
        out.append(word if uniform else ','.join(sorted(locants)) + '-' + word)
    return out


def acyl_acid(mol, Chem, root, bridge):
    """The adjective of the acid whose acyl group is ``root``."""
    from .centre_operations import _engine_name
    atoms = collect_subtree(mol, root, bridge)
    part = Chem.RWMol(mol)
    part.GetAtomWithIdx(bridge).SetAtomicNum(8)
    keep = {*atoms, bridge}
    if part.GetBondBetweenAtoms(root, bridge).GetBondTypeAsDouble() != 1:
        raise Declined
    for idx in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        part.RemoveAtom(idx)
    unit = part.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        raise Declined
    name = _engine_name(unit)
    match = re.fullmatch(r'(\S+)(?: O-| )acid', name)
    if not match:
        raise Declined
    return match.group(1), frozenset(atoms)


def substituent_text(centre_rows, nitrogen_rows, symbol, omit_all, free_nitrogen=False):
    """Prefixes on the centre and on nitrogen, with P-66.1.1.3 locants."""
    if not nitrogen_rows and not free_nitrogen or omit_all:
        rows = [('', text) for text in centre_rows + [t for _, t in nitrogen_rows]]
        return format_prefixes(rows, omit_locants=True, hierarchical_enclosures=True,
                               separate_unlocanted=True)
    rows = [(symbol, text) for text in centre_rows] + nitrogen_rows
    text = format_prefixes(rows, hierarchical_enclosures=True)
    if symbol == 'B':                        # element locants are alphabetical
        text = re.sub(r"(?<![^-])((?:N'*,)+)B(?=-)", r'B,\1', text).replace(',-', '-')
    return text


def nitrogen_locants(groups):
    """Lowest locants for substituted nitrogen atoms (P-66.1.1.3.1.1).

    ``groups`` lists, for each amide or imide nitrogen, its substituents. The
    more substituted nitrogen atoms come first, then the alphabetical order.
    """
    ordered = sorted(groups, key=lambda texts: (
        -len(texts), [prefix_alphabetization_key(t) for t in sorted(texts, key=prefix_alphabetization_key)]))
    rows = []
    for rank, texts in enumerate(ordered):
        rows += [('N' + "'" * rank, text) for text in texts]
    return rows


def _nitrogen_rows(mol, Chem, centre, used):
    groups, hydrazides = [], []
    capacity = 0
    for ligand in centre.of('amide', 'imido'):
        texts = [branch(mol, Chem, root, host, used) for root, host in ligand.cuts]
        capacity += 2 if ligand.kind == 'amide' else 1
        if ligand.kind == 'amide' and ligand.cuts and order(mol, *ligand.cuts[0]) == 2:
            capacity -= 1
        groups.append(texts)
    for ligand in centre.of('hydrazide', 'hydrazono'):
        near = [branch(mol, Chem, r, h, used) for r, h in ligand.cuts if order_near(mol, h, centre.atom)]
        far = [branch(mol, Chem, r, h, used) for r, h in ligand.cuts if not order_near(mol, h, centre.atom)]
        hydrazides.append((near, far))
    if hydrazides and any(a or b for a, b in hydrazides):
        if groups:
            raise Declined
        if len(hydrazides) == 1:
            near, far = hydrazides[0]
            if centre.of('hydrazono') and near:
                raise Declined
            rows = [('N', t) for t in near] + [("N'", t) for t in far]
        else:
            ordered = sorted(hydrazides, key=lambda row: (
                [1] * len(row[0]) + [2] * len(row[1]), row))
            rows = []
            for rank, (near, far) in enumerate(ordered):
                rows += [('1' + "'" * rank, t) for t in near] + [('2' + "'" * rank, t) for t in far]
        return rows, False
    rows = nitrogen_locants(groups)
    full = bool(rows) and len(rows) == capacity and len({t for _, t in rows}) == 1
    return rows, full


def order_near(mol, host, centre):
    return mol.GetBondBetweenAtoms(host, centre) is not None


_CLASS = {'acid': ACID, 'anion': ACID, 'anhydride': ANHYDRIDE, 'ester': ESTER, 'halide': HALIDE,
          'amide': AMIDE, 'hydrazide': HYDRAZIDE}
_HYDROGEN = {0: (), 1: ('hydrogen',), 2: ('dihydrogen',), 3: ('trihydrogen',)}


def name_centre(mol, Chem, centre):
    """The complete name of ``mol`` on one centre, and its class."""
    atom = mol.GetAtomWithIdx(centre.atom)
    number, symbol = atom.GetAtomicNum(), _SYMBOL.get(atom.GetAtomicNum(), '')
    ranks = [_CLASS[row.kind] for row in centre.ligands if row.kind in _CLASS]
    if not ranks:
        raise Declined
    rank = min(ranks)
    if rank == ACID or centre.of('ester') and centre.of('anion'):
        # A free acid is senior to the anhydride: the acyloxy group is a
        # prefix on the acid with one acid group fewer.
        for ligand in centre.of('anhydride'):
            ligand.become_substituent()
    else:
        # P-65.7.2: a cyanate of an acid is its anhydride with cyanic acid.
        for ligand in centre.of('halide'):
            if ligand.word.endswith('cyanatid') and not ligand.word.startswith('iso'):
                ligand.kind, ligand.pseudo = 'anhydride', ligand.word[:-4] + 'ic'
                rank = ANHYDRIDE
    if parent_acid(number, centre) is None:
        raise Declined
    retained = ''
    if (number == 16 and rank < AMIDE and len(centre.of('oxo')) == 2 and centre.of('amide')
            and not any(row.word for row in centre.of('oxo'))):
        halides = [row.word for row in centre.of('halide')]
        if rank != HALIDE or len(halides) != 1 or halides[0] not in _HALIDE_ORDER:
            raise Declined                   # the retained sulfamic acid
        retained = 'sulfamoyl'               # P-67.1.2.5.1: its acid halides
    if number == 5 and rank >= HALIDE or number == 14 and rank >= HALIDE:
        raise Declined                       # P-67.1.2.5/P-68: named as hydrides
    if number == 51 and rank == HALIDE:
        from .halogen_oxoacids import organic_stibane_halide
        if organic_stibane_halide(atom):
            raise Declined                   # P-69.1
    if number == 7 and rank > ACID and (rank != HALIDE or not centre.of('oxo')):
        raise Declined
    if (number in _HALOGEN) and rank > ANHYDRIDE:
        raise Declined
    used = {centre.atom}
    for ligand in centre.ligands:
        if ligand.atoms & used:
            raise Declined
        used.update(ligand.atoms)
    texts = [branch(mol, Chem, *ligand.cuts[0], used) for ligand in centre.of('substituent')]
    nitrogen, full = _nitrogen_rows(mol, Chem, centre, used)
    replaced = [row.word for row in centre.of('oxo', 'imido', 'hydrazono', 'nitrido') if row.word]
    elements = {c for row in centre.of('oxo', 'acid', 'anion', 'ester') for c in row.chalcogens}
    prefix = substituent_text(texts, nitrogen, symbol, full and not texts and rank == AMIDE,
                              bool(centre.of('imido', 'amide')))
    if prefix and number in _HALOGEN | {14: 0}:
        raise Declined
    lower = [row for row in centre.ligands if _CLASS.get(row.kind, -1) > rank]

    def word(rows, ion=False):
        words = replaced + [row.word for row in rows if row.word]
        text = acid_word(number, centre, words, ion)
        if not text:
            raise Declined
        return prefix + text

    if rank in (ACID, ESTER):
        sites = centre.of('acid', 'anion', 'ester')
        infixes = [row for row in centre.of('halide', 'amide', 'hydrazide')]
        esters = [(row.chalcogens[0], branch(mol, Chem, *row.cuts[0], used)) for row in centre.of('ester')]
        acids, anions = centre.of('acid'), centre.of('anion')
        uniform = len(elements) < 2
        if not esters and not anions:
            name = word(sites + infixes) + ' ' + _acid_locants(centre, elements, number) + 'acid'
        else:
            name = ' '.join([*ester_words(esters, uniform), *_HYDROGEN[len(acids)],
                             word(sites + infixes, ion=True)])
    elif rank == ANHYDRIDE:
        name = _anhydride(mol, Chem, centre, used, word, lower)
    elif rank == HALIDE:
        name = f"{prefix}{retained} {halides[0]}e" if retained else _halide(
            number, centre, word, lower, prefix, replaced)
    else:
        kind = 'amide' if rank == AMIDE else 'hydrazide'
        rows = centre.of(kind)
        name = (word([row for row in lower]) + ' '
                + (MULT[len(rows)] if len(rows) > 1 else '') + kind)
    if used != {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}:
        raise Declined
    return name, rank


CHALCOGEN_ORDER = _ELEMENT_ORDER = ('O', 'S', 'Se', 'Te')


def _acid_locants(centre, elements, number):
    """P-67.1.2.4.1.1: element symbols that place the acid hydrogen."""
    doubles = [c for row in centre.of('oxo') for c in row.chalcogens]
    acids = [row.chalcogens[0] for row in centre.of('acid')]
    if any(len(c) > 2 or c in ('OO', 'OS', 'SO', 'SS') for c in acids):
        peroxy = [c for c in acids if c not in ('O', 'S', 'Se', 'Te', 'OO')]
        return ','.join(peroxy) + '-' if peroxy else ''
    if len(elements) < 2 or not doubles or number == 7 and len(acids) > 1:
        return ''
    if any(c != 'O' for c in acids) and 'O' in doubles:
        acids = [c for c in acids if c != 'O']
    return ','.join(sorted(acids, key=_ELEMENT_ORDER.index)) + '-'


def _anhydride(mol, Chem, centre, used, word, lower):
    rows = centre.of('anhydride')
    for row in rows:
        if row.pseudo:
            row.word = row.pseudo[:-6]       # thio in thiocyanic
    kinds = {row.word for row in rows}
    if len(kinds) != 1 or lower and any(row.kind == 'ester' for row in lower):
        raise Declined
    words = []
    for row in rows:
        if row.pseudo:
            words.append('cyanic')
            continue
        bridge = row.cuts[0][0]
        if not row.atoms:
            raise Declined
        outer = _others(mol.GetAtomWithIdx(bridge), centre.atom)[0]
        text, atoms = acyl_acid(mol, Chem, outer.GetIdx(), bridge)
        if atoms & used:
            raise Declined
        used.update(atoms)
        words.append(text)
    own = word(lower)
    grouped = Counter(words)
    kind = {'': '', 'thio': 'thio', 'seleno': 'seleno', 'telluro': 'telluro'}[kinds.pop()]
    if own in grouped:
        raise Declined
    parts = sorted([*grouped, own], key=prefix_alphabetization_key)
    count = len(rows)
    return ' '.join(parts) + ' ' + (MULT[count] if count > 1 else '') + kind + 'anhydride'


def _halide(number, centre, word, lower, prefix, replaced):
    rows = centre.of('halide')
    halogens = [row for row in rows if row.word in _HALIDE_ORDER]
    chosen = halogens or rows
    if not halogens and len({row.word for row in rows}) > 1:
        raise Declined
    infixes = lower + [row for row in rows if row not in chosen]
    words = []
    for text, count in sorted(Counter(row.word for row in chosen).items()):
        text = re.sub('atid$', 'ate', text) if text.endswith('atid') else text + 'e'
        words.append((MULT[count] if count > 1 else '') + text)
    ending = ' '.join(words)
    oxo = centre.of('oxo')
    if not (infixes or replaced or prefix or centre.hydrogens):
        # P-67.1.2.5.1: the retained acyl names of phosphoric and sulfuric acids.
        acyl = {(15, 1): 'phosphoryl', (16, 2): 'sulfuryl', (16, 1): 'thionyl',
                (7, 2): 'nitryl', (7, 1): 'nitrosyl'}.get((number, len(oxo)))
        if acyl:
            return acyl + ' ' + ending
    return word(infixes) + ' ' + ending


def _plain(mol):
    """No annotation but configured carbon atoms and double bonds, which the branches cite."""
    return (mol.GetNumHeavyAtoms() <= 80 and not mol.GetStereoGroups()
            and not any(a.GetIsotope() or a.GetNumRadicalElectrons()
                        or int(a.GetChiralTag()) and a.GetAtomicNum() != 6
                        or a.HasQuery() for a in mol.GetAtoms())
            and not any(int(b.GetStereo()) > 1 and not {
                            b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()} <= {6, 7} for b in mol.GetBonds()))


def _cites_configuration(mol, Chem, name):
    from .component_mapping import _general_branch_stereo_is_cited

    if not any(int(a.GetChiralTag()) for a in mol.GetAtoms()) and not any(
            int(b.GetStereo()) > 1 for b in mol.GetBonds()):
        return True
    return _general_branch_stereo_is_cited(mol, Chem, frozenset(range(mol.GetNumAtoms())), name)


_P42_ELEMENTS = (7, 15, 33, 51, 5, 14, 16, 34, 52, 9, 17, 35, 53)


def _joined_by_nitrogen(mol, first, second):
    around = [{n.GetIdx() for n in mol.GetAtomWithIdx(c.atom).GetNeighbors() if n.GetAtomicNum() == 7}
              for c in (first, second)]
    return bool(around[0] & around[1])


def _seniority(mol, centre, joined=False):
    """P-67.3.1, then P-42.3 to P-42.5, for centres that all carry a free acid group."""
    number = mol.GetAtomWithIdx(centre.atom).GetAtomicNum()
    substituted = bool(centre.hydrogens or centre.of('substituent'))
    doubles = sum(row.double for row in centre.ligands)
    sites = sum(row.kind in _CLASS for row in centre.ligands)
    acids = len(centre.of('acid', 'anion')) if joined else 0
    return (-acids, not substituted, _P42_ELEMENTS.index(number), -doubles, -sites,
            -len(centre.of("acid", "anion")))


def _replacement_rank(mol, centre):
    """P-65.5.1: oxygen before its replacements, then the lighter halogens."""
    chalcogens = sorted(CHALCOGEN_ORDER.index(c) for row in centre.of('oxo') for c in row.chalcogens
                        if c in CHALCOGEN_ORDER)
    halides = sorted(mol.GetAtomWithIdx(i).GetAtomicNum() for row in centre.of('halide')
                     for i in row.atoms)
    return chalcogens, -len(halides), halides


def seniority_class(mol, centre, rank):
    """``rank``, or that of the esters for an ester that keeps acidic hydrogen atoms.

    P-67.1.3.2 and P-67.2.5.2 name 'methyl dihydrogen phosphate' among the esters
    (class 9), so it ranks after the esters of a senior acid (P-41, P-42).
    """
    from .polyol_ester_words import partial_ester_atoms

    return ESTER if rank == ACID and centre.atom in partial_ester_atoms(mol) else rank


def noncarbon_acid_decision(mol, Chem):
    """Name ``mol`` on its only noncarbon acid centre, or return None."""
    if not _plain(mol):
        return None
    found = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() not in CENTRES or atom.IsInRing() or atom.GetDegree() == 1 and (
                atom.GetAtomicNum() in _HALOGEN and next(iter(atom.GetNeighbors())).GetAtomicNum() != 8):
            continue
        centre = read_centre(mol, atom)
        if centre is None:
            continue
        ranks = [_CLASS[row.kind] for row in centre.ligands if row.kind in _CLASS]
        if ranks and parent_acid(atom.GetAtomicNum(), centre) is not None:
            found.append((seniority_class(mol, centre, min(ranks)), centre))
    if not found:
        return None
    best = min(rank for rank, _ in found)
    senior = [centre for rank, centre in found if rank == best]
    acidic = best == ACID or best == ESTER and any(centre.of('acid') for centre in senior)
    if len(senior) > 1 and acidic:
        from .acid_class_seniority import acid_class_decision
        ranked = acid_class_decision(mol, Chem)
        if ranked is not None and _cites_configuration(mol, Chem, ranked.name):
            return ranked
        for centre in senior:
            for ligand in centre.of('anhydride'):
                ligand.become_substituent()
        joined = len(senior) == 2 and _joined_by_nitrogen(mol, *senior)
        senior.sort(key=lambda centre: _seniority(mol, centre, joined))
        if _seniority(mol, senior[0], joined) == _seniority(mol, senior[1], joined):
            return None
    elif len(senior) > 1 and best != ANHYDRIDE:
        keys = sorted(((_seniority(mol, centre), _replacement_rank(mol, centre)), k)
                      for k, centre in enumerate(senior))
        if keys[0][0] == keys[1][0] or best not in (HALIDE, ESTER):
            return None
        senior = [senior[keys[0][1]]]
    for centre in senior[:1] if acidic else senior:
        try:
            name, rank = name_centre(mol, Chem, centre)
            break
        except (Declined, KeyError, IndexError):
            continue
    else:
        return None
    if not _cites_configuration(mol, Chem, name):
        return None
    owned = {centre.atom}.union(*(row.atoms for row in centre.ligands))
    # P-41: a phosphoramidic acid and its esters rank before the amide of the acyl group.
    if organic_rank(mol, owned, {row.atom for _, row in found},
                    AMIDE if rank in (ACID, ESTER) else -1) <= seniority_class(mol, centre, rank):
        return None
    charges = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned
    if charges:
        from .acid_class_seniority import _nitro_charges
        if charges - _nitro_charges(mol):
            return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive' if name.endswith('acid') else 'functional-class',
                          frozenset({centre.atom}), heavy, RULE,
                          component_roles=(('source-noncarbon-acid', heavy, ()),))
