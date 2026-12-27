"""Whether a name or prefix states the charge and the nuclides of its atoms at all (Blue Book P-72, P-73, P-74, P-82).

Every ionic centre has a word of its own: an ending such as -ium, -ide or -ate, or a prefix such as
azaniumyl, oxido and carboxylato. A text without any such word has lost the charge of its structure.
The test is one-sided: a text with a charge word may still state too few charges.
"""
from __future__ import annotations

import re

from .molecule_cache import mol_cache_dict

_CATIONIC = re.compile(r'ium|onia|uron')
_ANIONIC = re.compile(r'at[eo]|id[eo](?!n)|idyl|id-|anid|olate|[a-z]ite\b')
# P-65.1.6, P-66.1 and P-61.7: words of neutral classes that look like those of anions, and fusion prefixes.
_NEUTRAL = re.compile(r'(?:am|im|anil|az|hydraz|pyr|pyrim|acr|perox|anhydr|lact|pept)id[eo]|cyanat[eo]')
# Names of ions that hold none of these words: the anions of P-65.2.2 (cyanate, thiocyanate), choline, and the
# amides of thiophosphoryl and sulfonyl whose deprotonated forms have no other construction here.
_ION_NAME = re.compile(r'^(?:thio|seleno|telluro)?cyanate$|choline$|phosphoryltriamide$|^sulfonylamide$')


def _unbalanced(mol):
    """(cationic, anionic) atoms with a charge that no neighbour balances; both empty beside metal atoms."""
    cache = mol_cache_dict(mol, 'unbalanced_charges')
    if 'atoms' not in cache:
        plus, minus = set(), set()
        for atom in mol.GetAtoms():
            charge = atom.GetFormalCharge()
            if charge and not any(n.GetFormalCharge() * charge < 0 for n in atom.GetNeighbors()):
                (plus if charge > 0 else minus).add(atom.GetIdx())
        if any(mol.GetAtomWithIdx(i).GetAtomicNum() not in {5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 52, 53}
               for i in plus | minus):
            plus, minus = set(), set()
        cache['atoms'] = plus, minus
    return cache['atoms']


def _without_oxides(mol, name):
    """``name`` less one 'oxido' for each O(-) whose charge a neighbour balances, nitro groups apart."""
    if 'oxido' not in name:
        return name
    paired = sum(a.GetFormalCharge() == -1 and a.GetAtomicNum() == 8 and any(
        n.GetFormalCharge() > 0 and not any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetAtomicNum() == 8
                                            for b in n.GetBonds()) for n in a.GetNeighbors()) for a in mol.GetAtoms())
    return re.sub('(?<!di)(?<!tri)oxido', '', name, count=paired) if paired else name


def _missing(plus, minus, text):
    return bool(plus and not _CATIONIC.search(text) or minus and not _ANIONIC.search(_NEUTRAL.sub('', text)))


def drops_charge(mol, name):
    """Whether the name of the one-component structure ``mol`` has no word for its cations or for its anions."""
    plus, minus = _unbalanced(mol)
    return bool((plus or minus) and name and not _ION_NAME.search(name) and ' ' not in name.replace(' acid', '') and _missing(
        plus, minus, _without_oxides(mol, name) if minus else name))


def prefix_drops_charge(mol, root, parent, text):
    """The same for the prefix ``text`` of the branch at ``root``."""
    plus, minus = _unbalanced(mol)
    if not text or not (plus or minus):
        return False
    from .branch_rules import collect_subtree

    inside = set(collect_subtree(mol, root, parent))
    return parent not in inside and _missing(plus & inside, minus & inside, text)


_SUPERSCRIPT = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹', '0123456789')
_INDICATED = re.compile(r"(?<=\d)\((?:\d+[a-z]?'*H,?)+\)(?=-)|(?<![\d(])(?:\d+[a-z]?'*H,)*\d+[a-z]?'*H(?=-)")      # 2H-, 1(2H)-: no label
_TIMES = {'di': 2, 'tri': 3, 'tetra': 4, 'penta': 5, 'hexa': 6, 'bis': 2, 'tris': 3, 'tetrakis': 4, 'pentakis': 5,
          'hexakis': 6}
_MULTIPLIED = re.compile(r'(di|tri|tetra|penta|hexa|bis|tris|tetrakis|pentakis|hexakis)(?=[(\[{])')
_WORDS = re.compile(r'(di|tri|)(deuter|trit[io]|proti|proton)')         # P-81.3
_MASSES = {'deuter': '2H', 'triti': '3H', 'trito': '3H', 'proti': '1H', 'proton': '1H'}


def drops_isotope(mol, name):
    """P-82.2: whether the name of ``mol`` states fewer labelled atoms of a nuclide than the structure has."""
    needed = {}
    for atom in mol.GetAtoms():
        if atom.GetIsotope():
            key = f'{atom.GetIsotope()}{atom.GetSymbol()}'
            needed[key] = needed.get(key, 0) + 1
    if not needed or not name:
        return False
    from .modified_acid_names import _enclosed_end

    text = _INDICATED.sub('', name.translate(_SUPERSCRIPT))
    spans = [(match.end(), _enclosed_end(text, match.end()), _TIMES[match[1]]) for match in _MULTIPLIED.finditer(text)]

    def stated(at, number):
        for start, end, times in spans:
            number *= times if start <= at < end else 1
        return number

    words = [(_MASSES[match[2]], stated(match.start(), _TIMES.get(match[1], 1)))
             for match in _WORDS.finditer(text)]
    return any(count > sum(stated(match.start(), int(match[1] or 1))
                           for match in re.finditer(rf'(?<!\d){key}(\d*)(?![a-z])', text))
               + sum(number for word, number in words if word == key) for key, count in needed.items())
