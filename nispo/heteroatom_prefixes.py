"""Prefixes for branches rooted at a noncarbon atom (P-67.1.4, P-68).

Each prefix is composed from the branch root outward: the chalcogen links
(oxy, sulfanyl, peroxy, disulfanyl), the hydride prefixes (boranyl, silyl,
phosphanyl, amino, hydrazinyl), and the acyl prefixes of noncarbon acids
(phosphono, hydroxyphosphonoyl, dimethoxyphosphoryl, phosphorodichloridoyl).
Carbon branches keep the general writer. ``None`` means that some part of the
branch has no rule here.
"""
from __future__ import annotations

import re

from .branch_rules import collect_subtree
from .component_mapping import mapped_general_branch
from .constants import MULT
from .formatting import alkyl_to_alkoxy, enclose_name_unit, format_prefixes

_CHALCOGEN = {16: 'sulfan', 34: 'selan', 52: 'tellan'}
_HALO = {9: 'fluoro', 17: 'chloro', 35: 'bromo', 53: 'iodo'}
_HYDRIDE = {5: ('boran', 3), 14: ('sil', 4), 15: ('phosphan', 3), 32: ('germ', 4), 33: ('arsan', 3),
            50: ('stann', 4), 51: ('stiban', 3), 82: ('plumb', 4), 83: ('bismuthan', 3)}
_ACYL = {15: 'phosph', 33: 'ars', 51: 'stib'}
_ONO = {15: 'phosphono', 33: 'arsono', 51: 'stibono'}
_REPLACE = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_REPLACEMENT = re.compile(r'\d-?(?:\w*,)*(?:di|tri|tetra|penta)?(?:oxa|aza|thia|selena|tellura|phospha|arsa|bora|sila|'
                          r'germa|stanna|stiba|plumba)(?:[a-z]*?)(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec)an')
_SIMPLE = frozenset({
    'hydroxy', 'amino', 'hydroperoxy', 'fluoro', 'chloro', 'bromo', 'iodo', 'cyano', 'azido',
    'methoxy', 'ethoxy', 'propoxy', 'butoxy', 'phenoxy', 'silyl', 'germyl', 'stannyl', 'plumbyl',
    'phosphanyl', 'arsanyl', 'stibanyl', 'bismuthanyl', 'boranyl', 'sulfanyl', 'selanyl', 'tellanyl',
    'phosphono', 'arsono', 'stibono', 'borono', 'sulfo', 'sulfino', 'nitro', 'nitroso', 'phenyl',
    'selenono', 'selenino', 'tellurono', 'tellurino', 'phosphonato', 'arsonato', 'sulfonato', 'sulfinato',
    'isocyanato', 'isothiocyanato', 'isocyano', 'sulfamoyl', 'phosphinoyl', 'hydrazinyl', 'diazenyl'})


def _order(mol, a, b):
    return mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble()


def enclosed(text):
    """The unit as the first part of a longer prefix."""
    if text in _SIMPLE or re.fullmatch(r'[a-z]+yl', text) and not is_compound(text) \
            and not re.search('ylcarbam', text):
        return text
    if text.startswith('(') and text.endswith(')') and _spans(text):
        return text
    return enclose_name_unit(text)


def _spans(text):
    depth = 0
    for i, char in enumerate(text):
        depth += (char in '([{') - (char in ')]}')
        if not depth and i < len(text) - 1:
            return False
    return True


def is_compound(text):
    from .formatting import _prefix_needs_parentheses
    return _prefix_needs_parentheses(text)


def joined(texts):
    """Unlocanted prefixes on one atom."""
    texts = [f'({text})' if re.fullmatch(r'[a-z]+ylimino', text) else text for text in texts]
    return format_prefixes([('', text) for text in texts], omit_locants=True,
                           hierarchical_enclosures=True, separate_unlocanted=True)


def branch_prefix(mol, Chem, root, host):
    """(name, atoms) of the branch, or None."""
    text = _name(mol, Chem, root, host, 0)
    return (text, frozenset(collect_subtree(mol, root, host))) if text else None


def _name(mol, Chem, root, host, depth):
    atom = mol.GetAtomWithIdx(root)
    if depth > 12:
        return None
    if not (atom.GetAtomicNum() == 6 or atom.IsInRing() or atom.GetFormalCharge()
            or atom.GetIsotope() or atom.GetNumRadicalElectrons()):
        text = _hetero(mol, Chem, atom, host, depth)
        if text:
            return text
    if atom.GetAtomicNum() == 6 and not atom.IsInRing():
        from .replacement_substituent_chains import replacement_chain_prefix
        text = replacement_chain_prefix(mol, Chem, root, host)
        if text:
            return text
    text, owned = '', frozenset(collect_subtree(mol, root, host))
    if atom.GetAtomicNum() == 6 and mol.GetAtomWithIdx(host).GetAtomicNum() == 7:
        from .modified_acid_prefixes import modified_acid_prefix
        row = modified_acid_prefix(mol, Chem, root, host)
        if row and row[1] == owned and row[0].endswith(('hydrazonoyl', 'carboximidoyl')):
            return row[0]
    if atom.GetAtomicNum() == 6 and not atom.IsInRing() and not any(
            mol.GetAtomWithIdx(i).GetIsotope() or int(mol.GetAtomWithIdx(i).GetChiralTag())
            or any(int(b.GetStereo()) for b in mol.GetAtomWithIdx(i).GetBonds()) for i in owned):
        from .acyclic_parent_scope import may_hold_replacement_chain
        from .centre_parents import neutral_carbon_prefix
        if not (may_hold_replacement_chain(mol) and _REPLACEMENT.search(
                mapped_general_branch(mol, Chem, root, host)[0])):
            text = neutral_carbon_prefix(mol, Chem, root, host)
    if not text:
        text, owned = mapped_general_branch(mol, Chem, root, host)
    if atom.GetAtomicNum() == 6 and not atom.IsInRing() and (
            not text or _REPLACEMENT.search(text) and sum(
                mol.GetAtomWithIdx(i).GetAtomicNum() not in (1, 6) for i in owned) < 4):
        from .heteroatom_multiplicative import alkyl_prefix
        text, owned = alkyl_prefix(mol, Chem, root, host), collect_subtree(mol, root, host)
    if not text or ' ' in text or frozenset(owned) != frozenset(collect_subtree(mol, root, host)):
        return None
    if not atom.IsInRing() and _REPLACEMENT.search(text):
        return None
    from .preferred_functional_classes import _SIMPLE_ACYLOXY
    return _SIMPLE_ACYLOXY.get(text, text)


def _children(atom, host):
    return [n for n in atom.GetNeighbors() if n.GetIdx() != host]


def _hetero(mol, Chem, atom, host, depth):
    number, root = atom.GetAtomicNum(), atom.GetIdx()
    order = _order(mol, root, host)
    kids = _children(atom, host)

    def name(child):
        return _name(mol, Chem, child.GetIdx(), root, depth + 1)

    if number in _HALO and not kids and order == 1:
        return _HALO[number]
    if number == 8:
        return _oxygen(mol, Chem, atom, kids, order, name, depth)
    if number in _CHALCOGEN:
        return _chalcogen(mol, Chem, atom, kids, order, name, depth)
    if number == 7:
        return _nitrogen(mol, atom, kids, order, name, host,
                         lambda i, j: _name(mol, Chem, i, j, depth + 1))
    if number in _HYDRIDE:
        return _hydride(mol, Chem, atom, kids, order, name)
    return None


def _oxygen(mol, Chem, atom, kids, order, name, depth):
    if order == 2:
        return 'oxo' if not kids else None
    if not kids:
        return 'hydroxy' if atom.GetTotalNumHs() == 1 else None
    if len(kids) != 1 or _order(mol, atom.GetIdx(), kids[0].GetIdx()) != 1:
        return None
    child = kids[0]
    if child.GetAtomicNum() == 8 and not child.GetFormalCharge():
        far = _children(child, atom.GetIdx())
        if not far:
            return 'hydroperoxy'
        text = _name(mol, Chem, far[0].GetIdx(), child.GetIdx(), depth + 1)
        if not text or far[0].GetAtomicNum() == 8:
            return None
        return enclosed(text) + 'peroxy'
    text = name(child)
    if not text:
        return None
    if child.GetAtomicNum() == 6:
        text = alkyl_to_alkoxy(text)
        from .preferred_functional_classes import _SIMPLE_ACYLOXY
        return _SIMPLE_ACYLOXY.get(text, text)
    return enclosed(text) + 'oxy'


def _chalcogen(mol, Chem, atom, kids, order, name, depth):
    number, root = atom.GetAtomicNum(), atom.GetIdx()
    stem = _CHALCOGEN[number]
    doubles = [k for k in kids if _order(mol, root, k.GetIdx()) == 2]
    singles = [k for k in kids if k not in doubles]
    if order == 2:
        return stem + 'ylidene' if not kids else None
    if not doubles:
        if len(singles) > 1 or atom.GetTotalValence() != 2:
            return None
        if not singles:
            return stem + 'yl'
        # A run of the same element is one hydride chain (P-68.4.1.1).
        run, last, child = 1, root, singles[0]
        while child.GetAtomicNum() == number and child.GetDegree() <= 2 and child.GetTotalValence() == 2:
            run += 1
            far = _children(child, last)
            last = child.GetIdx()
            if not far:
                return MULT[run] + stem + 'yl'
            child = far[0]
        text = _name(mol, Chem, child.GetIdx(), last, depth + 1)
        if not text or run > 9:
            return None
        return enclosed(text) + (MULT[run] if run > 1 else '') + stem + 'yl'
    if number != 16 and any(k.GetAtomicNum() != 8 for k in doubles) or len(singles) != 1:
        return None
    if any(k.GetDegree() != 1 for k in doubles) or len(doubles) > 2:
        return None
    base = {16: 'sulf', 34: 'selen', 52: 'tellur'}[number] + ('on' if len(doubles) == 2 else 'in')
    elements = sorted(k.GetAtomicNum() for k in doubles)
    child = singles[0]
    if set(elements) == {8}:
        if child.GetAtomicNum() == 8 and child.GetDegree() == 1:
            return base[:-2] + ('o' if len(doubles) == 2 else 'ino') if number == 16 else base + 'o'
        if child.GetAtomicNum() == 6:
            return None                      # methanesulfonyl: the general writer
        if child.GetAtomicNum() == 7:
            if len(doubles) != 2 or number != 16 or child.GetTotalValence() != 3 or child.IsInRing():
                return None
            texts = [_name(mol, Chem, k.GetIdx(), child.GetIdx(), depth + 1)     # P-65.3.2.3
                     for k in _children(child, root)]
            return joined(texts) + 'sulfamoyl' if all(texts) else None
        ending = 'yl'
    elif number == 16 and set(elements) <= {8, 16, 34} and child.GetAtomicNum() != 6:
        words = [_REPLACE[z] for z in elements if z != 8]
        ending = ('di' if len(words) == 2 else '') + words[0] + 'yl'
        if len(set(words)) > 1:
            return None
        ending = 'o' + ending if ending.startswith('d') else 'o' + ending
    else:
        return None
    text = name(child)
    return enclosed(text) + base + ending if text else None


def preferred_hydride_prefix(mol, Chem, root, host):
    """The hydride prefixes that the general branch writers lack, or ''."""
    atom = mol.GetAtomWithIdx(root)
    if atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or _order(mol, root, host) != 1:
        return ''
    kids = _children(atom, host)
    if any(k.GetFormalCharge() and not is_nitro(mol, k) for k in kids):
        return ''
    if atom.GetAtomicNum() == 7:
        wanted = _hydrazine_chain(mol, atom, host) is not None
    else:
        doubles = [k for k in kids if _order(mol, root, k.GetIdx()) != 1]
        wanted = atom.GetTotalValence() == 5 and (
            not doubles or len(doubles) == 1 and doubles[0].GetAtomicNum() in _REPLACE
            and len(kids) == 3 and (
                all(k.GetAtomicNum() == 6 for k in kids if k is not doubles[0])
                or all(k.GetAtomicNum() in _HALO for k in kids if k is not doubles[0])))
    if not wanted:
        return ''
    if any(a.GetIsotope() or int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(
            int(b.GetStereo()) for b in mol.GetBonds()):
        return ''
    row = branch_prefix(mol, Chem, root, host)
    return row[0] if row else ''


def hydride_run_prefix(mol, Chem, root, host):
    """P-68.4.1.1, P-63.3.1, P-14.1: trisulfanyl, methyldisulfanyl, methylperoxy, 1lambda4-disulfan-1-yl.

    Atoms of one chalcogen, or of phosphorus with a lambda valence, that follow
    each other from ``root`` are one hydride chain, never links cited one by one."""
    first = mol.GetAtomWithIdx(root)
    number = first.GetAtomicNum()
    standard = 3 if number == 15 else 2
    if _order(mol, root, host) != 1 or mol.GetAtomWithIdx(host).GetAtomicNum() == number:
        return ''
    path, last = [root], host
    while True:
        here = mol.GetAtomWithIdx(path[-1])
        if (here.IsInRing() or here.GetFormalCharge() or here.GetIsotope() or int(here.GetChiralTag())
                or here.GetNumRadicalElectrons()
                or any(b.GetBondTypeAsDouble() != 1 for b in here.GetBonds())):
            return ''
        onward = [n.GetIdx() for n in here.GetNeighbors()
                  if n.GetAtomicNum() == number and n.GetIdx() != last]
        if len(onward) > 1:
            return ''
        if not onward:
            break
        last = path[-1]
        path.append(onward[0])
    valences = [mol.GetAtomWithIdx(i).GetTotalValence() for i in path]
    size, plain = len(path), all(v == standard for v in valences)
    if size < 2 or size > 9 or plain and number == 15:
        return ''
    from .component_mapping import mapped_branch
    rows = []
    for k, i in enumerate(path, 1):
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in path or n.GetIdx() == host or n.GetAtomicNum() == 1 and not n.GetIsotope():
                continue
            text = mapped_branch(mol, Chem, n.GetIdx(), i)[0]
            if not text or ' ' in text or text == 'cyano':
                return ''
            rows.append((str(k), text))
    if number == 8:                          # hydroperoxy has its own writers
        return enclosed(rows[0][1]) + 'peroxy' if size == 2 and plain and rows else ''
    stem = 'phosphan' if number == 15 else _CHALCOGEN[number]
    if plain:
        return (enclosed(rows[0][1]) if rows else '') + MULT[size] + stem + 'yl'
    marks = ','.join(f'{k}lambda{v}' for k, v in enumerate(valences, 1) if v != standard)
    prefix = format_prefixes(rows, hierarchical_enclosures=True) if rows else ''
    return f'{prefix}{"-" if prefix else ""}{marks}-{MULT[size]}{stem}an-1-yl'.replace('anan-', 'an-')


def is_nitro(mol, atom):
    """A terminal nitro or nitroso group, which is not a chain atom."""
    return atom.GetAtomicNum() == 7 and atom.GetDegree() > 1 and sum(
        n.GetAtomicNum() == 8 and n.GetDegree() == 1 and (
            n.GetFormalCharge() == -1 or _order(mol, atom.GetIdx(), n.GetIdx()) == 2)
        for n in atom.GetNeighbors()) == atom.GetDegree() - 1


def _hydrazine_chain(mol, atom, host):
    """Nitrogen atoms of a saturated chain that starts at ``atom``, or None.

    Acyl groups other than carbamoyl make a hydrazido prefix instead, and a
    bare hydrazinyl group needs no writer of its own."""
    path, substituted, last = [atom.GetIdx()], False, host
    while True:
        here = mol.GetAtomWithIdx(path[-1])
        if (here.IsInRing() or here.GetFormalCharge() or here.GetTotalValence() != 3
                or here.GetNumRadicalElectrons()
                or any(b.GetBondTypeAsDouble() != 1 for b in here.GetBonds())):
            return None
        onward = []
        for n in here.GetNeighbors():
            i = n.GetIdx()
            if i in path or i == last or i == host:
                continue
            if n.GetAtomicNum() == 7:
                if is_nitro(mol, n):
                    substituted = True
                else:
                    onward.append(i)
                continue
            substituted = True
            if n.GetAtomicNum() != 6:
                return None
            orders = [m for m in n.GetNeighbors()
                      if _order(mol, i, m.GetIdx()) > 1 and m.GetAtomicNum() != 6]
            if orders and (n.IsInRing() or orders[0].GetAtomicNum() == 7 or not any(
                    m.GetAtomicNum() == 7 and m.GetIdx() != here.GetIdx() and not any(
                        k.GetAtomicNum() == 7 for k in m.GetNeighbors())
                    for m in n.GetNeighbors())):
                return None
        if len(onward) > 1:
            return None
        if not onward:
            break
        last = here.GetIdx()
        path.append(onward[0])
    return tuple(path) if len(path) > 2 or len(path) == 2 and substituted else None


def _nitrogen(mol, atom, kids, order, name, host=None, namer=None):
    if len(kids) == 1 and order == 1 and kids[0].GetAtomicNum() == 6 and kids[0].GetDegree() == 2 \
            and _order(mol, atom.GetIdx(), kids[0].GetIdx()) == 2:
        far = next(n for n in kids[0].GetNeighbors() if n.GetIdx() != atom.GetIdx())
        if far.GetDegree() == 1 and _order(mol, kids[0].GetIdx(), far.GetIdx()) == 2 and (
                far.GetAtomicNum() in (8, *_REPLACE)):
            return 'iso' + _REPLACE.get(far.GetAtomicNum(), '') + 'cyanato'
    if order == 2 and len(kids) == 1 and kids[0].GetAtomicNum() == 7 and not kids[0].IsInRing() \
            and kids[0].GetTotalValence() == 3 and _order(mol, atom.GetIdx(), kids[0].GetIdx()) == 1 \
            and not kids[0].GetFormalCharge():
        far = _children(kids[0], atom.GetIdx())
        texts = [namer(k.GetIdx(), kids[0].GetIdx()) for k in far] if namer else [None]
        if any(k.GetAtomicNum() == 7 for k in far) or not all(texts):
            return None
        return (enclosed(texts[0]) if len(texts) == 1 else joined(texts)) + 'hydrazinylidene'
    if order != 1 or atom.GetTotalValence() != 3 or any(
            _order(mol, atom.GetIdx(), k.GetIdx()) != 1 for k in kids):
        return None
    if not kids:
        return 'amino'
    path = _hydrazine_chain(mol, atom, host)
    if path is not None and namer is not None and len(path) < 7:
        rows = []
        for k, i in enumerate(path, 1):
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() in path or n.GetIdx() == host:
                    continue
                text = namer(n.GetIdx(), i)
                if not text:
                    return None
                rows.append((str(k), text))
        stem = 'hydrazin' if len(path) == 2 else {3: 'triazan', 4: 'tetraazan', 5: 'pentaazan',
                                                  6: 'hexaazan'}[len(path)]
        return format_prefixes(rows, hierarchical_enclosures=True) + stem + '-1-yl'
    if all(k.GetAtomicNum() == 6 for k in kids) or any(k.GetAtomicNum() == 7 for k in kids):
        return None                          # the general writer has these
    texts = [name(k) for k in kids]
    return joined(texts) + 'amino' if all(texts) else None


def _hydride(mol, Chem, atom, kids, order, name):
    number, root = atom.GetAtomicNum(), atom.GetIdx()
    stem, standard = _HYDRIDE[number]
    bonding = atom.GetTotalValence()
    doubles = [k for k in kids if _order(mol, root, k.GetIdx()) == 2]
    singles = [k for k in kids if k not in doubles]
    if any(_order(mol, root, k.GetIdx()) != 1 for k in singles):
        return None
    if number == 5 and order == 1 and len(singles) == 2 and all(
            k.GetAtomicNum() == 8 and k.GetDegree() == 1 for k in singles):
        return 'borono'
    if number in _ACYL and bonding == 5 and len(doubles) == 1 and order == 1:
        if number == 15 and any(k.GetAtomicNum() == 8 and any(
                n.GetAtomicNum() == 15 and n.GetIdx() != root for n in k.GetNeighbors()) for k in singles):
            from .branch.functional_groups import _phosphoxanyl
            inside = {k.GetIdx() for k in kids}
            host = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in inside)
            text = _phosphoxanyl(mol, atom, host)
            if text:
                return text
        return _acyl(mol, atom, doubles[0], singles, name)
    if any(k.GetAtomicNum() == number for k in kids):
        return None                          # part of a longer hydride chain
    texts = [name(k) for k in kids]
    if not all(texts):
        return None
    if bonding != standard:
        stem = f'lambda{bonding}-' + stem
    ending = {1: 'yl', 2: 'ylidene', 3: 'ylidyne'}.get(order)
    prefix = joined(texts)
    if ending is None:
        return None
    return prefix + ('-' if prefix and stem.startswith('lambda') else '') + stem + ending


def _acyl(mol, atom, double, singles, name):
    """P-67.1.4.1: acyl prefixes of the pentavalent acids."""
    number = atom.GetAtomicNum()
    stem, z = _ACYL[number], double.GetAtomicNum()
    hydrogens = atom.GetTotalNumHs()
    kinds = [k.GetAtomicNum() for k in singles]
    hydroxyl = [k for k in singles if k.GetAtomicNum() == 8 and k.GetDegree() == 1]
    if z == 8 and double.GetDegree() == 1 and len(hydroxyl) == 2 and not hydrogens:
        return _ONO[number]
    if z in _REPLACE and double.GetDegree() == 1:
        infix = _REPLACE[z]
    elif z == 8 and double.GetDegree() == 1:
        infix = ''
    elif z == 7 and double.GetDegree() == 1 and double.GetTotalNumHs() == 1:
        infix = 'imid'
    else:
        return None
    # Halogen and unsubstituted amide groups alone are infixes of the acid.
    if not hydrogens and len(singles) == 2 and all(
            z in _HALO or z == 7 and k.GetDegree() == 1 for z, k in zip(kinds, singles)):
        words = {}
        for z in kinds:
            word = 'amid' if z == 7 else _HALO[z] + 'id'
            word = word.replace('oid', 'id')
            words[word] = words.get(word, 0) + 1
        if infix:
            words[infix] = 1
        from .noncarbon_acids import join_infixes
        text = join_infixes(stem + 'or', [w for w, n in words.items() for _ in range(n)])
        return text + ('yl' if infix and infix != 'imid' and text.endswith('o') else 'oyl')
    texts = [name(k) for k in singles]
    if not all(texts):
        return None
    middle = 'or' if not hydrogens else ('on' if hydrogens == 1 else 'in')
    if infix and all(z == 6 for z in kinds) and not hydrogens:
        middle = 'in'                        # dimethylphosphinothioyl
    if infix == 'imid':
        body = stem + middle + 'imidoyl'
    elif infix:
        body = stem + middle + 'o' + infix + 'yl'
    else:
        body = stem + middle + ('yl' if middle == 'or' else 'oyl')
    return joined(texts) + body
