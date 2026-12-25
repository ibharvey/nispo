"""P-62.5: amine N-oxides beside other amine or amine oxide groups.

The oxide is named on its amine, 'amine N-oxide'. Every other amino group is
a prefix, and a second oxide is an oxo-lambda5-azanyl prefix. The amine is
named with a halogen in place of each of those groups, which then gives way
to the prefix of the group.
"""
from __future__ import annotations

import re

from .formatting import _is_composite_substituent_name, enclose_name_unit, format_prefixes, prefix_alphabetization_key
from .modified_acid_names import _others, arm_text, order, split_prefixes
from .naming_methods import MethodDecision

RULE = 'P-62.5/P-41'
_MARKERS = ((35, 'bromo'), (17, 'chloro'), (9, 'fluoro'), (53, 'iodo'))


def _oxide(mol, atom):
    """The oxygen of an acyclic amine oxide nitrogen, or None."""
    if atom.GetAtomicNum() != 7 or atom.IsInRing() or atom.GetTotalValence() + atom.GetFormalCharge() != 5:
        return None
    oxygens = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1 and (
        n.GetFormalCharge() == -1 == -atom.GetFormalCharge() or order(mol, atom.GetIdx(), n.GetIdx()) == 2)]
    others = [n for n in atom.GetNeighbors() if n.GetAtomicNum() != 8]
    if len(oxygens) != 1 or len(others) + 1 != atom.GetDegree() or any(
            n.GetAtomicNum() != 6 or order(mol, atom.GetIdx(), n.GetIdx()) != 1 for n in others):
        return None
    return oxygens[0].GetIdx()


def _prefix(mol, Chem, nitrogen, host, oxygen):
    rows = [arm_text(mol, Chem, n.GetIdx(), nitrogen) for n in _others(mol, mol.GetAtomWithIdx(nitrogen), host)
            if n.GetIdx() != oxygen]
    if not all(rows) or oxygen is None and len(rows) > 2:
        return ''
    if oxygen is None:
        return _run(rows) + 'amino'
    return _run([*rows, 'oxo']) + '-lambda5-azanyl'


def _run(texts):
    """Substituents of one atom, without locants: ethyl(methyl)(oxo)."""
    from .formatting import multiply_component
    parts = []
    for text in sorted(set(texts), key=prefix_alphabetization_key):
        count = texts.count(text)
        word = multiply_component(text, count) if count > 1 else text
        if count == 1 and (parts or not text.isalpha() or _is_composite_substituent_name(text)):
            word = enclose_name_unit(text)
        parts.append(word)
    return ''.join(parts)


def amine_oxide_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 80 or len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups()
            or any(int(a.GetChiralTag()) or a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    oxides = {a.GetIdx(): o for a in mol.GetAtoms() for o in (_oxide(mol, a),) if o is not None}
    if not oxides:
        return None
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()}
    if charged - set(oxides) - set(oxides.values()):
        return None
    amines = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.IsInRing()
              and a.GetIdx() not in oxides}
    for idx in amines:
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetTotalValence() != 3 or any(
                b.GetBondTypeAsDouble() != 1 or b.GetOtherAtom(atom).GetAtomicNum() != 6 or any(
                    c.GetBondTypeAsDouble() == 2 and not c.GetIsAromatic()
                    and c.GetOtherAtom(b.GetOtherAtom(atom)).GetAtomicNum() != 6
                    for c in b.GetOtherAtom(atom).GetBonds()) for b in atom.GetBonds()):
            return None
    if len(oxides) + len(amines) < 2 or any(
            a.GetAtomicNum() not in {1, 6, 7, 8, 9, 17, 35, 53} for a in mol.GetAtoms()):
        return None
    from .polyester_names import _ring_key
    hosts = {n: min((c.GetIdx() for c in mol.GetAtomWithIdx(n).GetNeighbors() if c.GetAtomicNum() == 6),
                    key=lambda i: _ring_key(mol, i)) for n in oxides}
    best = min(_ring_key(mol, h) for h in hosts.values())
    names = [_name(mol, Chem, n, oxides, amines) for n, h in hosts.items() if _ring_key(mol, h) == best]
    if not names or not all(names):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(min(names) + ' N-oxide', 'functional-class', frozenset(oxides), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _name(mol, Chem, center, oxides, amines):
    from .branch_rules import collect_subtree
    from .modified_acid_prefixes import _named
    from .prefix_presentation import normalize_enclosing_marks
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    markers = [row for row in _MARKERS if row[0] not in present]
    copy, removed, words = Chem.RWMol(mol), {oxides[center]}, {}
    for nitrogen in sorted((set(oxides) | amines) - {center}):
        host = next(n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors()
                    if center in collect_subtree(mol, n.GetIdx(), nitrogen))
        prefix = _prefix(mol, Chem, nitrogen, host, oxides.get(nitrogen))
        if not prefix:
            return ''
        word = next((w for w, text in words.items() if text == prefix), None)
        if word is None:
            if len(words) == len(markers):
                return ''
            word = markers[len(words)][1]
            words[word] = prefix
        number = next(z for z, w in markers if w == word)
        copy.AddBond(host, copy.AddAtom(Chem.Atom(number)), Chem.BondType.SINGLE)
        branch = set(collect_subtree(mol, nitrogen, host))
        if branch & removed or center in branch:
            return ''
        removed |= branch
    copy.GetAtomWithIdx(center).SetFormalCharge(0)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    amine = copy.GetMol()
    if Chem.SanitizeMol(amine, catchErrors=True):
        return ''
    name = _named(Chem.MolToSmiles(amine))
    split = split_prefixes(name)
    if not name.endswith(('amine', 'aniline')) or split is None:
        return ''
    rows = [(loc, words.get(text, _nested(text, words))) for loc, text in split[0]]
    parent = split[1]
    if any(word in parent for word in words) or any(marker_left(text, words) for _loc, text in rows):
        return ''
    text = format_prefixes(rows, hierarchical_enclosures=True)
    return normalize_enclosing_marks(text + ('-' if parent[:1].isdigit() else '') + parent)


def _nested(text, words):
    """``text`` with each marker inside it exchanged for its prefix."""
    if not any(word in text for word in words):
        return text
    split = split_prefixes(text)
    if split is not None and split[0] and not any(word in split[1] for word in words):
        rows = [(loc, words.get(unit) or _nested(unit, words)) for loc, unit in split[0]]
        return format_prefixes(rows, hierarchical_enclosures=True) + ('-' if split[1][:1].isdigit() else '') + split[1]
    for word, prefix in words.items():
        text = re.sub(rf'{word}(?=[a-z])', lambda _m, new=prefix: new if new.isalpha() else f'({new})', text)
    return text


def marker_left(name, words):
    """A marker is an element the molecule lacks, so its word may never be returned."""
    return any(word in name for word in words) or fused_marker(name, words)


def fused_marker(name, words):
    """A marker inside a class word, as in carbonobromidoyl, cannot be exchanged."""
    return any(word[:-1] + 'id' in name for word in words if word in {'bromo', 'chloro', 'fluoro', 'iodo'})


def nitrile_oxide_prefix_decision(mol, Chem):
    """P-61.9: beside a carboxylic acid a nitrile oxide is a prefix."""
    from .modified_acid_prefixes import _named
    from .prefix_presentation import normalize_enclosing_marks
    query = Chem.MolFromSmarts('[#6][CX2]#[N+X2][OX1-]')
    matches = mol.GetSubstructMatches(query)
    acid = Chem.MolFromSmarts('[#6]C(=O)[OX2H1,OX1-]')
    if len(matches) != 1 or not mol.HasSubstructMatch(acid) or any(a.GetAtomicNum() == 35 for a in mol.GetAtoms()):
        return None
    _host, carbon, nitrogen, oxygen = matches[0]
    copy = Chem.RWMol(mol)
    copy.RemoveBond(carbon, nitrogen)
    copy.AddBond(carbon, copy.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    for idx in sorted((nitrogen, oxygen), reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return None
    name = _named(Chem.MolToSmiles(related))
    if name.count('(bromomethyl)') != 1 or not name.endswith(('acid', 'ate')):
        return None
    split = split_prefixes(name)
    if split is None or 'bromomethyl' not in [text for _loc, text in split[0]]:
        return None
    rows = [(loc, '(oxo-lambda5-azanylidyne)methyl' if text == 'bromomethyl' else text) for loc, text in split[0]]
    name = normalize_enclosing_marks(format_prefixes(rows, hierarchical_enclosures=True)
                                     + ('-' if split[1][:1].isdigit() else '') + split[1])
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset(), heavy, 'P-61.9/P-41',
                          component_roles=(('source-functional-graph', heavy, ()),))
