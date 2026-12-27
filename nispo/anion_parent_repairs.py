"""The senior anion as the parent of a zwitterion or polyanion (P-41, P-72.6, P-72.7, P-73.6, P-74.1.3).

Anions (class 4) rank before cations and every neutral class. A general route
that cites the anion as a prefix, or its carboxylate as oxido and oxo, is
renamed from a related anion or acid: each cationic group and each junior
anion is exchanged for a halogen that the molecule lacks, and the senior
anions are written as their acids when the anion itself has no such name.
"""
from __future__ import annotations

import re
from itertools import islice, permutations

_CARBOXYLATE, _SULFONATE, _SULFINATE, _PHOSPHONATE, _PHOSPHINATE, _PHOSPHATE, _SULFATE, _OLATE = range(8)
# (class, anionic centres, atoms of the group from the carbon atom, prefix); P-72.6.1 and P-72.6.2.
_ANIONS = (
    (_CARBOXYLATE, 1, '[#6][CX3](=[OX1])[OX1-]', 'carboxylato'),
    (_SULFONATE, 1, '[$([#6]),$([NX3;R])][SX4](=[OX1])(=[OX1])[OX1-]', 'sulfonato'),
    (_SULFINATE, 1, '[#6][SX3](=[OX1])[OX1-]', 'sulfinato'),
    (_PHOSPHONATE, 2, '[#6][PX4](=[OX1])([OX1-])[OX1-]', 'phosphonato'),
    (_PHOSPHONATE, 1, '[#6][PX4](=[OX1])([OX1-])[OX2H1]', 'hydroxy(oxido)phosphoryl'),
    # P-67.1.4.1.1.5: a hydrogen atom on phosphorus makes the prefix one of phosphonoyl.
    (_PHOSPHINATE, 1, '[#6,#7;!$([#7]=*)][PX4H1](=[OX1])[OX1-]', 'oxidophosphonoyl'),
    (_PHOSPHINATE, 1, '[#6,#7;!$([#7]=*)][PX4H1](=[SX1])[OX1-]', 'oxidophosphonothioyl'),
    (_PHOSPHINATE, 1, '[#6][OX2;!R][PX4H1](=[OX1])[OX1-]', '(oxidophosphonoyl)oxy'),
    (_PHOSPHATE, 2, '[#6][OX2;!R][PX4](=[OX1])([OX1-])[OX1-]', 'phosphonatooxy'),
    (_PHOSPHATE, 1, '[#6][OX2;!R][PX4](=[OX1])([OX1-])[OX2H1]', '[hydroxy(oxido)phosphoryl]oxy'),
    (_SULFATE, 1, '[#6][OX2;!R][SX4](=[OX1])(=[OX1])[OX1-]', 'sulfonatooxy'),
    (_OLATE, 1, '[#6;!$([#6]=[O,S,N])][OX1-]', 'oxido'),
)
_ACID = '[#6][CX3](=[OX1])[OX2H1]'
_PHOSPHONIC = '[#6][PX4](=[OX1])([OX2H1])[OX2H1]'
_EQUAL_PHOSPHONATES = re.compile(r'((?:bis|tris|tetrakis)\()(phosphonate\))$')
_ALPHA_AMINO = '[NX3,NX4+][CX4][CX3](=[OX1])[OX1-]'
_AMIDINIUM = '[CX4;!R][CX3;!R](=[NX3+;!R])[NX3+0]'
_ENDING = re.compile(r'(?:ate|olate|oxide)[)\]}]*$')
# Forms that no preferred name of these ions has.
_JUNIOR_END = re.compile(r'phosphin(?:othio)?ate[)\]}]*$')
_DOUBTFUL = re.compile(
    r"azonia|(?<![\d,])(?P<k>\d+)-oxido-(?:\d+,)*(?P=k)(?:,\d+)*-(?:di|tri|tetra)?oxo(?!.*(?P=k)(?:λ|lambda))"
    r"|yl[)\]}]?(?:sulfinate|sulfonate)[)\]}]*$|(?<!oxy)carbonyl[)\]}]amino|benzoyl[)\]}]amino"
    r"|oxido(?:carbonyl|sulf[io]nyl)|\(oxido\)\(oxo\)")
_AMIDINIUM_METHYL = re.compile(r'amino\([a-zN0-9-]*(?:azan|amin)iumylidene\)methyl[)\]}](?!amino|sulfanyl|oxy)')
_CARBOXY, _SULFO, _PHOSPHONO = (re.compile(word + r'(?!l|n)') for word in ('carboxy', 'sulfo', 'phosphono'))
_LETTERS = {35: 'b', 53: 'i', 17: 'c', 9: 'f'}


class _Anion:
    def __init__(self, kind, centres, atoms, word):
        self.kind, self.centres, self.atoms, self.word = kind, centres, atoms, word


def _anions(mol):
    """Every anionic group with its carbon atom, or None for a charge outside the table."""
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches

    rows, seen = [], set()
    for kind, centres, query, word in _ANIONS:
        for atoms in _matches(mol, query):
            ends = {i for i in atoms if mol.GetAtomWithIdx(i).GetFormalCharge() < 0}
            if not ends & seen:
                seen |= ends
                rows.append(_Anion(kind, centres, atoms, word))
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0}
    return rows if charged == seen | charged & _nitro_charges(mol) else None


def _seniors(mol, rows):
    """P-72.7 (a) and (e): the anionic groups of the parent class, or [] when that needs the parents themselves."""
    from .class_followups import _matches

    kinds = {}
    for row in rows:
        kinds.setdefault((row.centres, row.kind), []).append(row)
    if len(kinds) == 1:
        return rows
    amino = {atoms[2] for atoms in _matches(mol, _ALPHA_AMINO)}
    acids = [row for row in rows if row.kind == _CARBOXYLATE]
    if any(row.atoms[1] in amino for row in acids) and not any(row.kind == _PHOSPHONATE and row.centres == 2 for row in rows):
        return acids                        # P-103.1: an amino acid keeps its parent beside a phosphate group
    if max(centres for centres, _kind in kinds) == 2:
        double = [key for key in kinds if key[0] == 2]
        most = max(len(group) for key, group in kinds.items() if key[0] == 1) if len(kinds) > len(double) else 0
        return kinds[min(double, key=lambda key: key[1])] if most < 2 else []
    return kinds[min(kinds, key=lambda key: key[1])]


def _cation_cuts(mol, Chem, seniors):
    """[(host, root)] of the bonds that part the cationic groups from every senior anion."""
    from .acid_class_seniority import _nitro_charges
    from .branch_rules import collect_subtree
    from .class_followups import _matches
    from .senior_class_repairs import _cation_cut

    cuts, chains, nitro = {}, [], _nitro_charges(mol)
    amidinium = {atoms[2]: atoms[1] for atoms in _matches(mol, _AMIDINIUM)}
    ends = [row.atoms[1] for row in seniors]
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if atom.GetFormalCharge() <= 0 or idx in nitro:
            continue
        if any(n.GetFormalCharge() < 0 for n in atom.GetNeighbors()):
            return None
        if idx in amidinium:
            chains.append((amidinium[idx], idx))        # P-44.3: its carbon atom belongs to the chain
            continue
        found = {_cation_cut(mol, Chem, idx, end) for end in ends}
        if None in found:
            continue                        # the ion stays in the parent (P-74.1.2)
        if len(found) != 1:
            return None
        host, root = found.pop()
        branch = set(collect_subtree(mol, root, host))
        if host in branch or any(end in branch for end in ends):
            return None
        cuts[host, root] = branch
    outer = [cut for cut, branch in cuts.items() if not any(
        cut[0] in other for key, other in cuts.items() if key != cut)]
    inner = set().union(*(cuts[cut] for cut in outer)) if outer else set()
    return outer, [pair for pair in chains if pair[0] not in inner]


def _swapped(text, words):
    """``text`` with the markers exchanged in every unit and the prefixes in their order again, or ''."""
    from .formatting import enclose_name_unit, format_prefixes
    from .modified_acid_names import split_prefixes
    from .senior_class_repairs import _HEAD, _unlocanted

    if not any(word in text for word in words):
        return text
    if text in words:
        return words[text]
    if ' ' in text:
        parts = [_swapped(part, words) for part in text.split(' ')]
        return ' '.join(parts) if all(parts) else ''
    for word in words:
        if text.startswith(word + 'aminoacet'):     # P-16.5.1.1: one compound prefix of acetic acid
            unit, rest = _swapped(word + 'amino', words), _swapped(text[len(word) + 5:], words)
            return enclose_name_unit(unit) + rest if unit and rest else ''
    head = _HEAD.match(text)
    if head:
        body = _swapped(text[head.end():], words)
        return head[0] + body if body else ''
    split = split_prefixes(text)
    omit = split is None or not split[0]
    if omit:
        split = _unlocanted(text)
        if split is None or not split[0]:
            return _swapped_units(text, words)
    rows = [(locant, _swapped(unit, words)) for locant, unit in split[0]]
    parent = _swapped_units(split[1], words)
    if not parent or not all(unit for _locant, unit in rows):
        return ''
    return (format_prefixes(rows, hierarchical_enclosures=True, omit_locants=omit, separate_unlocanted=omit)
            + ('-' if parent[:1].isdigit() else '') + parent)


def _swapped_units(text, words):
    """The same for a word that is no list of prefixes: a leading marker, or enclosed units in a fixed order."""
    from .formatting import _prefix_needs_parentheses
    from .modified_acid_names import _CLOSING, _enclosed_end

    if not any(word in text for word in words):
        return text
    first = next((word for word in words if text.startswith(word)), None)
    if first is not None and not any(word in text[len(first):] for word in words):
        new = words[first]
        return (f'({new})' if _prefix_needs_parentheses(new) else new) + text[len(first):]
    out, at, units = '', 0, 0
    while at < len(text):
        if text[at] in _CLOSING:
            end = _enclosed_end(text, at)
            unit = _swapped(text[at + 1:end - 1], words) if end > 0 else ''
            if not unit:
                return ''
            units += 1
            out += text[at] + unit + text[end - 1]
            at = end
        else:
            out += text[at]
            at += 1
    # Several units side by side would need their order of citation again.
    one = units == 1 or re.search(r'(?:bis|tris)[(\[{].*[)\]}]$', text)
    return out if one and not any(word in out for word in words) else ''


def _anion_words(text):
    """The anion of an acid whose every acid group is ionized, or ''."""
    text = _CARBOXY.sub('carboxylato', text)
    text = _PHOSPHONO.sub('phosphonato', _SULFO.sub('sulfonato', text))
    return re.sub(r'ic acid([)\]}]*)$', r'ate\1', text) if re.search(r'ic acid[)\]}]*$', text) else ''


def _labelled(source, related, Chem, ignored):
    """``related`` with every centre drawn so that it has the CIP descriptor of ``source``, or None.

    A marker can change the rank of a branch, though not the descriptor the name of the ion has to cite.
    """
    from .senior_class_repairs import _configuration, _same_labels

    if _same_labels(source, related, Chem, ignored):
        return related
    place = {a.GetIntProp('_source'): a.GetIdx() for a in related.GetAtoms()}
    wanted = {place[i]: label for i, label in _configuration(source, Chem).items() if i in place and i not in ignored}
    found = {i: label for i, label in _configuration(related, Chem).items() if i in wanted}
    if found.keys() != wanted.keys():
        return None
    copy = Chem.RWMol(related)
    for i, label in wanted.items():
        if found[i] != label:
            if {found[i], label} != {'R', 'S'}:
                return None
            copy.GetAtomWithIdx(i).InvertChirality()
    copy = copy.GetMol()
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return copy if _same_labels(source, copy, Chem, ignored) else None


def _related(mol, Chem, cuts, chains, seniors, neutral):
    """The name of the ion with ``cuts`` [(host, root, text)] exchanged, or ''."""
    from .branch_rules import collect_subtree
    from .class_followups import _free_markers, _name, marker_left

    texts = list(dict.fromkeys(text for _host, _root, text in cuts))
    free = _free_markers(mol)
    if len(texts) > len(free):
        return ''
    # =NH2(+) of a chain is written as =S, or as =Se beside another sulfur atom: both are plain prefixes.
    elements = {a.GetAtomicNum() for a in mol.GetAtoms()}
    double, ylidene = (16, 'sulfanylidene') if 16 not in elements else (34, 'selanylidene')
    if chains and double in elements:
        return ''
    # The marker nearest in the alphabet keeps the order of citation; another one may keep the CIP ranks.
    orders = sorted(permutations(free, len(texts)), key=lambda rows: sum(
        abs(ord(_LETTERS[row[0]]) - ord(text.lstrip('([{')[0])) for row, text in zip(rows, texts)))
    for rows in islice(orders, 8):
        words = {word: text for (_number, word), text in zip(rows, texts)}
        numbers = {text: number for (number, _word), text in zip(rows, texts)}
        copy, removed = Chem.RWMol(mol), set()
        for atom in copy.GetAtoms():
            atom.SetIntProp('_source', atom.GetIdx())
        source = Chem.Mol(copy)
        for host, root, text in cuts:
            atom = copy.GetAtomWithIdx(root)
            atom.SetAtomicNum(numbers[text])
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(False)
            atom.SetIsAromatic(False)
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            removed |= set(collect_subtree(mol, root, host)) - {root}
        for _carbon, nitrogen in chains:
            atom = copy.GetAtomWithIdx(nitrogen)
            if atom.GetDegree() != 1:
                return ''
            atom.SetAtomicNum(double)
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(0)
            words[ylidene] = 'azaniumylidene'
        if neutral:
            for row in seniors:
                for i in row.atoms:
                    atom = copy.GetAtomWithIdx(i)
                    if atom.GetFormalCharge() < 0:
                        atom.SetFormalCharge(0)
                        atom.SetNoImplicit(False)
        for i in sorted(removed, reverse=True):
            copy.RemoveAtom(i)
        related = copy.GetMol()
        if Chem.SanitizeMol(related, catchErrors=True):
            return ''
        related = _labelled(source, related, Chem, {root for _host, root, _text in cuts})
        if related is None:
            continue
        text = _name(Chem.RWMol(related), Chem)
        if neutral:
            text = _anion_words(text)
        text = _swapped(text, words) if text else ''
        return '' if not text or marker_left(text, words) or chains and re.search('thio|selen', text) else text
    return ''


def exchanged_name(mol, Chem, cuts):
    """The name of ``mol`` with the branches ``cuts`` [(host, root, text)] cited as those prefixes, or ''."""
    return _related(mol, Chem, cuts, [], [], False)


def _settled(name):
    return bool(name) and _ENDING.search(name) is not None and not _DOUBTFUL.search(name)


def anion_parent_name(mol, Chem, name):
    """P-74.0 and P-72.6: the name on the senior anion when ``name`` lacks it or misspells its groups, or ''."""
    from .branch_rules import collect_subtree
    from .class_followups import _matches
    from .phane_ring_ions import cationic_phane_arm
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    if not any(a.GetFormalCharge() < 0 for a in mol.GetAtoms()):
        return ''
    chain = _AMIDINIUM_METHYL.search(name) is not None and bool(_matches(mol, _AMIDINIUM))
    junior = _JUNIOR_END.search(name) is not None and bool(
        _matches(mol, '[#6]C(=O)[OX1-]') or _matches(mol, '[#6]S(=O)[OX1-]'))     # P-41: those acids are senior
    if _settled(name) and not chain and not junior and not re.search('phosphonato(?!oxy)', name) and (
            'iumyl' not in name or 'phan-' in name or mol.GetRingInfo().NumRings() < 4):
        return ''
    if (mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    rows = _anions(mol)
    seniors = _seniors(mol, rows) if rows else []
    found = _cation_cuts(mol, Chem, seniors) if seniors else None
    if found is None:
        return ''
    cations, chains = found
    phane = cationic_phane_arm(mol, Chem, seniors[0].atoms[1])
    if phane is None and _settled(name) and not chain and not junior and 'phosphonato' not in name:
        return ''
    if phane and phane[0] not in {i for row in seniors for i in row.atoms[1:]} and not chains:
        within = set(collect_subtree(mol, phane[1], phane[0]))      # P-52.2.5.3: one phane with its centres
        cations = [phane[:2]] + [cut for cut in cations if cut[0] not in within and phane[1] not in collect_subtree(
            mol, cut[1], cut[0])]
    cuts = [(host, root, phane[2] if phane and (host, root) == phane[:2] else _arm(mol, Chem, root, host))
            for host, root in cations]
    if not all(text for *_bond, text in cuts) or any(_DOUBTFUL.search(text) for *_bond, text in cuts):
        return ''
    others = [(row.atoms[0], row.atoms[1], row.word) for row in rows if row not in seniors]
    acids = [(atoms[0], atoms[1], 'carboxy') for atoms in _matches(mol, _ACID)]
    if seniors[0].kind == _PHOSPHONATE:
        acids += [(atoms[0], atoms[1], 'phosphono') for atoms in _matches(mol, _PHOSPHONIC)]
        if len(seniors) > 1:
            # P-51.3.1 and P-65.6.2.3: equal groups are multiplied, each with its own hydrogen.
            text = _related(mol, Chem, cuts + others + acids, chains, seniors, True)
            if _EQUAL_PHOSPHONATES.search(text):
                new = text if seniors[0].centres == 2 else _EQUAL_PHOSPHONATES.sub(r'\1hydrogen \2', text)
                return normalize_enclosing_marks(new) if new != name else ''
            others += [(row.atoms[0], row.atoms[1], row.word) for row in seniors[1:]]
    if any(row.kind not in {_CARBOXYLATE, _SULFONATE, _SULFINATE} and not (row.kind == _PHOSPHONATE and row.centres == 2)
           for row in seniors):
        ways = ((cuts, False), (cuts + others, False), (cuts + others + acids, False))
    else:
        ways = ((cuts, False), (cuts + others + acids, True))
    for group, neutral in ways:
        if not neutral and not group and not chains:
            continue
        text = _related(mol, Chem, group, chains, seniors, neutral)
        if text and text != name and _settled(text):
            return normalize_enclosing_marks(text)
    return ''
