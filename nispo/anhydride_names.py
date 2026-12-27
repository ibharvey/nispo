"""P-65.7.7: anhydrides and thioanhydrides named on their acid components.

Cutting the bridge between two acyl groups gives the acids. One polybasic
acid with an anhydride bridge at every group is the centre of a di- or
trianhydride; the acids are cited in alphanumerical order, located on the
centre when their positions matter. Oxygen bridges precede sulfur ones, which
then stay in the names of the acids as acylsulfanyl prefixes.
"""
from __future__ import annotations

import re

from .analogue_configuration import mark_origins, with_original_descriptors
from .configuration_census import configuration_cited
from .constants import MULT, ROOTS
from .formatting import enclose_name_unit, prefix_alphabetization_key
from .modified_acid_names import _competes, _nitro_only, _unmodelled, order
from .naming_methods import MethodDecision

RULE = 'P-65.7.7'
_WORD = {8: '', 16: 'thio', 34: 'seleno', 52: 'telluro'}


def _acyl(mol, atom, bridge):
    """An acid residue: C(=O), C(=S), SO or SO2 bound to carbon."""
    number = atom.GetAtomicNum()
    if number not in {6, 16} or atom.IsInRing() or atom.GetFormalCharge():
        return False
    rest = [n for n in atom.GetNeighbors() if n.GetIdx() != bridge]
    doubles = [n for n in rest if order(mol, atom.GetIdx(), n.GetIdx()) == 2
               and n.GetDegree() == 1 and n.GetAtomicNum() in ({8, 16, 34} if number == 6 else {8})]
    others = [n for n in rest if all(n.GetIdx() != d.GetIdx() for d in doubles)]
    if not doubles or len(others) > 1 or number == 6 and len(doubles) != 1:
        return False
    return not others and number == 6 or len(others) == 1 and others[0].GetAtomicNum() == 6 and all(
        b.GetBondTypeAsDouble() < 3 for b in others[0].GetBonds())


def _bridges(mol):
    found = []
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() in _WORD and atom.GetDegree() == 2 and not atom.IsInRing()
                and not atom.GetFormalCharge() and atom.GetTotalValence() == 2):
            left, right = atom.GetNeighbors()
            if _acyl(mol, left, atom.GetIdx()) and _acyl(mol, right, atom.GetIdx()):
                found.append((atom.GetIdx(), left.GetIdx(), right.GetIdx()))
    return found


def _component(mol, Chem, start, blocked):
    """The acid that contains ``start``; every blocked bridge becomes OH."""
    atoms, pending, caps = set(), [start], []
    while pending:
        i = pending.pop()
        if i in atoms:
            continue
        atoms.add(i)
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in blocked:
                caps.append((i, n.GetIdx()))
            else:
                pending.append(n.GetIdx())
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    for i, _bridge in caps:
        copy.AddBond(i, copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    for i in atoms:
        copy.GetAtomWithIdx(i).SetIntProp('_source', i)
    for i in sorted(set(range(mol.GetNumAtoms())) - atoms, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return None
    # The centres keep the descriptors they have in the anhydride, also where OH changes the rank of C(O)S.
    acid = with_original_descriptors(mol, acid, Chem)
    return (acid, atoms, caps) if acid is not None else None


def _acid_word(acid, Chem):
    from .modified_acid_prefixes import _named
    copy = Chem.Mol(acid)
    for atom in copy.GetAtoms():
        atom.ClearProp('_source')
    name = _named(Chem.MolToSmiles(copy))
    match = re.fullmatch(r'(\S+ic\)?) (?:O-)?acid', name)
    if match:
        return match[1].replace('methane-1,1-di', 'methanedi')
    # A thioanhydride inside the acid takes the name its oxygen analogue has.
    sulfur = [b for b, _l, _r in _bridges(copy) if copy.GetAtomWithIdx(b).GetAtomicNum() == 16]
    if len(sulfur) != 1:
        return ''
    copy.GetAtomWithIdx(sulfur[0]).SetAtomicNum(8)
    name = _named(Chem.MolToSmiles(copy))
    match = re.fullmatch(r'(\S+ic\)?) acid', name)
    return match[1].replace('oxy)', 'sulfanyl)') if match and name.count('oxy') == name.count('oxy)') == 1 else ''


def located_diacid_word(acid, word):
    """P-65.7.6.1/2: a substituted dibasic acid between two others keeps the locant that
    P-14.3.4.4 omits from the name of the free acid."""
    if re.fullmatch(r'(?!\([\dRSrs,]+\)-)\D.*butane(?:dioic|bis\((?:di)?(?:thi|selen|tellur)oic\))', word) is None:
        return word
    hydrogens = [a.GetTotalNumHs() for a in acid.GetAtoms() if a.GetAtomicNum() == 6 and not a.IsInRing()
                 and sum(_is_acid_carbon(n) for n in a.GetNeighbors()) == 1
                 and sum(n.GetAtomicNum() == 6 and not _is_acid_carbon(n) and any(
                     map(_is_acid_carbon, n.GetNeighbors())) for n in a.GetNeighbors()) == 1]
    return '2-' + word if sorted(hydrogens) in ([0, 2], [1, 2]) else word


def _is_acid_carbon(atom):
    return atom.GetAtomicNum() == 6 and sum(n.GetAtomicNum() in _WORD for n in atom.GetNeighbors()) == 2


def _located(acid, Chem, word, caps):
    """Locants of the acid groups, for every symmetric numbering."""
    sources = {a.GetIdx(): a.GetIntProp('_source') for a in acid.GetAtoms() if a.HasProp('_source')}
    back = {v: k for k, v in sources.items()}
    hosts = {}
    for acyl, bridge in caps:
        idx = back[acyl]
        if re.search(r'carboxylic$|sulfonic$|sulfinic$', word):
            idx = next((n.GetIdx() for n in acid.GetAtomWithIdx(idx).GetNeighbors() if n.GetAtomicNum() == 6), idx)
        hosts[bridge] = idx
    from .api import _engine
    clean = Chem.Mol(acid.ToBinary())
    for atom in clean.GetAtoms():
        atom.ClearProp('_source')
    mapping = dict(_engine().name_mapped_result(clean)[1])
    rows = []
    for match in clean.GetSubstructMatches(clean, uniquify=False, maxMatches=48):
        row = {bridge: mapping.get(match[idx]) for bridge, idx in hosts.items()}
        if all(row.values()) and row not in rows:
            rows.append(row)
    return rows or _ring_numberings(clean, Chem, word, hosts)


def _ring_numberings(acid, Chem, word, hosts):
    """The numberings of one ring system that give the locants cited in the acid name."""
    cited = re.search(r'-([\da-z]+(?:,[\da-z]+)+)-[a-z]+(?:carboxylic|sulfonic|sulfinic)$', word)
    first = next(iter(hosts.values()))
    if not cited or not all(acid.GetAtomWithIdx(i).IsInRing() for i in hosts.values()):
        return []
    from .rooted_carbon_parents import hydride_numberings
    rows = []
    for hydride, mapping, *_rest in hydride_numberings(acid, Chem, first, frozenset(range(acid.GetNumAtoms())),
                                                      extended=True):
        row = {bridge: mapping.get(idx) for bridge, idx in hosts.items()}
        if (all(row.values()) and sorted(row.values()) == sorted(cited[1].split(',')) and row not in rows
                and word[:cited.start()].endswith((hydride, hydride.rstrip('e')))):
            rows.append(row)
    return rows


def _name(mol, Chem, bridges, center):
    kind = _WORD[mol.GetAtomWithIdx(bridges[0][0]).GetAtomicNum()]
    acid, atoms, caps = center
    own = {bridge for _a, bridge in caps}
    main = _acid_word(acid, Chem)
    if not main:
        return ''
    others = {}
    for bridge, left, right in bridges:
        if bridge in own:
            outside = right if left in atoms else left
            built = _component(mol, Chem, outside, {bridge})
            word = _acid_word(built[0], Chem) if built else ''
            if not word:
                return ''
            others.setdefault(word, []).append(bridge)
    count = len(own)
    ending = f'{kind}anhydride'
    if count > 1:
        ending = f'bis({ending})' if kind and count == 2 else MULT[count] + ending
    if count == 1:
        words = {main, *others}
        return ' '.join([*sorted(words, key=prefix_alphabetization_key), ending])
    if count == 2:
        main = located_diacid_word(acid, main)
    located = {}
    ranks = list(Chem.CanonicalRankAtoms(acid, breakTies=False))
    positions = {ranks[a.GetIdx()] for a in acid.GetAtoms() if a.HasProp('_source')
                 and a.GetIntProp('_source') in {i for i, _b in caps}}
    cited = sorted(others, key=prefix_alphabetization_key)
    if len(others) > 1 and (len(positions) > 1 or count > 2):
        rows = _located(acid, Chem, main, caps)
        if not rows:
            return ''

        def key(row):
            return [sorted(_number(row[b]) for b in others[w])
                    for w in cited]
        best = min(rows, key=key)
        located = {w: ','.join(sorted((best[b] for b in others[w]), key=_number)) + '-' for w in cited}
    entries = []
    for word in cited:
        number = len(others[word])
        text = word
        if number > 1:
            text = multiplied_acid(word, number)
        entries.append((prefix_alphabetization_key(word), located[word] + _own_unit(text) if word in located else text))
    if located and count == 2:
        # P-65.7.6.2: the acid groups are cited in their order in the structure.
        return ' '.join([entries[0][1], main, entries[1][1], ending])
    if located or len(others) == 1:
        return ' '.join([text for _k, text in entries] + [main, ending])
    entries.append((prefix_alphabetization_key(main), main))
    return ' '.join([text for _k, text in sorted(entries)] + [ending])


def multiplied_acid(word, number):
    """P-16.3.5: di for the word of an unsubstituted acid, bis with marks for a substituted or located one."""
    root = word.removesuffix('anoic')
    if word in {'acetic', 'formic', 'benzoic'} or root != word and root in ROOTS.values():
        return MULT[number] + word
    return {2: 'bis', 3: 'tris', 4: 'tetrakis'}[number] + enclose_name_unit(word)


def _own_unit(text):
    """A located acid group with locants or descriptors of its own is enclosed (P-65.7.6.2)."""
    return enclose_name_unit(text) if text[0].isdigit() or re.match(r'\([\dRSrsEZa-z,]+\)-', text) else text


def _number(locant):
    match = re.match(r'(\d*)(.*)', str(locant))
    return int(match[1] or 0), match[2]


@configuration_cited
def anhydride_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or _unmodelled(mol) and not _nitro_only(mol)):
        return None
    bridges = _bridges(mol)
    if not bridges or len(bridges) > 6:
        return None
    senior = min(mol.GetAtomWithIdx(b).GetAtomicNum() for b, _l, _r in bridges)
    bridges = [row for row in bridges if mol.GetAtomWithIdx(row[0]).GetAtomicNum() == senior]
    owned = {i for row in bridges for i in row}
    owned |= {n.GetIdx() for row in bridges for i in row[1:] for n in mol.GetAtomWithIdx(i).GetNeighbors()
              if n.GetAtomicNum() != 6}
    if _competes(mol, (), owned, 0):
        return None
    if len(bridges) == 2 and senior == 8:
        from .poly_anhydride_methods import poly_anhydride_decision
        decision = poly_anhydride_decision(mol, Chem)
        if decision is not None:
            return decision
    blocked, components, seen = {b for b, _l, _r in bridges}, [], set()
    for _bridge, left, right in bridges:
        for start in (left, right):
            if start not in seen:
                built = _component(mol, Chem, start, blocked)
                if built is None:
                    return None
                seen |= built[1]
                components.append(built)
    from .polyester_names import _ring_key
    most = max(len(caps) for _acid, _atoms, caps in components)
    if most > 4:
        return None
    central = [c for c in components if len(c[2]) == most]
    best = min(_ring_key(mol, c[2][0][0]) for c in central)
    names = [_name(mol, Chem, bridges, c) for c in central if _ring_key(mol, c[2][0][0]) == best]
    if not names or not all(names):
        return None
    name = min(names, key=prefix_alphabetization_key)
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(i for row in bridges for i in row[1:]), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
