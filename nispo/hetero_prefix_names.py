"""Carboxylic acids and esters that carry a group centred on a heteroatom.

A carboxylic acid, ester, alcohol or ketone is senior to every silane,
phosphane, borane or hydrazine class (P-41), so such a group is a prefix. The
compound is named with a halogen in its place, which then gives way to the
prefix: sulfur acyl groups as alkanesulfinyl or -sulfonothioyl (P-65.3.2),
the other elements as phosphanyl, silyl or lambda-convention prefixes
(P-68), and N-N groups as hydrazin-1-yl (P-68.3.1.2).
"""
from __future__ import annotations

import re

from .amine_oxide_names import _nested, _run, fused_marker, marker_left
from .formatting import format_prefixes, prefix_alphabetization_key
from .modified_acid_names import arm_text, order, split_prefixes
from .naming_methods import MethodDecision

RULE = 'P-41/P-65.3.2/P-68'
_MARKERS = ((35, 'bromo'), (17, 'chloro'), (9, 'fluoro'), (53, 'iodo'))
_HYDRIDE = {5: ('boranyl', 3), 14: ('silyl', 4), 32: ('germyl', 4), 50: ('stannyl', 4), 82: ('plumbyl', 4),
            15: ('phosphanyl', 3), 33: ('arsanyl', 3), 51: ('stibanyl', 3), 53: ('iodanyl', 1), 17: ('chloranyl', 1),
            35: ('bromanyl', 1)}
_CHALCOGEN_ACYL = {(1, 0): 'inyl', (0, 1): 'inothioyl', (2, 0): 'onyl', (1, 1): 'onothioyl', (0, 2): 'onodithioyl'}


def _around(mol, root, host):
    rows = [(n, order(mol, root, n.GetIdx())) for n in mol.GetAtomWithIdx(root).GetNeighbors() if n.GetIdx() != host]
    return [n for n, k in rows if k == 1], [n for n, k in rows if k == 2], any(k not in {1, 2} for _n, k in rows)


def prefix_text(mol, Chem, root, host):
    """The prefix of the group at ``root``, seen from ``host``."""
    return _own_text(mol, Chem, root, host) or arm_text(mol, Chem, root, host).replace('thioxo', 'sulfanylidene')


def _own_text(mol, Chem, root, host):
    atom = mol.GetAtomWithIdx(root)
    if atom.IsInRing() or atom.GetFormalCharge():
        return ''
    singles, doubles, other = _around(mol, root, host)
    if other:
        return ''
    number = atom.GetAtomicNum()
    if number in {16, 34}:
        return _chalcogen_acyl(mol, Chem, atom, singles, doubles)
    if number == 7:
        return _hydrazinyl(mol, Chem, atom, host, singles, doubles)
    if number not in _HYDRIDE:
        return ''
    word, standard = _HYDRIDE[number]
    valence = atom.GetTotalValence()
    if number in {9, 17, 35, 53} and valence == 1:
        return ''
    hydroxy = [n for n in singles if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
    if (number == 5 and len(hydroxy) == 2 or doubles and hydroxy and number != 53
            or number in {15, 33, 51} and valence == 5 and len(doubles) == 1):
        return ''  # borono, phosphono and phosphoryl
    texts = [prefix_text(mol, Chem, n.GetIdx(), root) for n in singles]
    for n in doubles:
        if n.GetDegree() != 1 or n.GetAtomicNum() not in {7, 8, 16, 34}:
            return ''
        texts.append({7: 'imino', 8: 'oxo', 16: 'sulfanylidene', 34: 'selanylidene'}[n.GetAtomicNum()])
    if not all(texts):
        return ''
    if number == 53 and len(doubles) and not singles:
        return ''  # iodosyl and iodyl
    texts = [t[1:-1] if t[0] == '(' and _closes(t) else t for t in texts]
    return _run(texts) + ('' if valence == standard else ('-' if texts else '') + f'lambda{valence}-') + word


def _closes(text):
    depth = 0
    for i, char in enumerate(text):
        depth += (char in '([{') - (char in ')]}')
        if not depth:
            return i == len(text) - 1
    return False


def _chalcogen_acyl(mol, Chem, atom, singles, doubles):
    from .branch_rules import collect_subtree
    from .modified_acid_prefixes import _named
    counts = [n.GetAtomicNum() for n in doubles]
    if len(singles) != 1 or any(n.GetDegree() != 1 or n.GetAtomicNum() not in {8, 16} for n in doubles):
        return ''
    ending = _CHALCOGEN_ACYL.get((counts.count(8), counts.count(16)))
    if ending is None:
        return ''
    stem, arm = {16: 'sulf', 34: 'selen'}[atom.GetAtomicNum()], singles[0]
    if arm.GetAtomicNum() == 16 and arm.GetDegree() == 1:
        return {(0, 2): 'trithio' + stem + 'o'}.get((counts.count(8), counts.count(16)), '')
    if arm.GetAtomicNum() == 8 and arm.GetDegree() == 1:
        return ''
    if arm.GetAtomicNum() != 6:
        if arm.GetAtomicNum() == 7 and counts == [8, 8] and not arm.IsInRing() and not arm.GetFormalCharge() and (
                arm.GetTotalValence() == 3 and all(b.GetBondTypeAsDouble() == 1 for b in arm.GetBonds())):
            texts = [prefix_text(mol, Chem, n.GetIdx(), arm.GetIdx()) for n in arm.GetNeighbors()   # P-66.1.1.4.2
                     if n.GetIdx() != atom.GetIdx()]
            if texts and all(texts) and all(n.GetAtomicNum() == 6 or n.GetIdx() == atom.GetIdx()
                                            for n in arm.GetNeighbors()):
                texts = [t[1:-1] if t[0] == '(' and _closes(t) else t for t in texts]
                return _run(texts) + 'sulfamoyl'
        text = prefix_text(mol, Chem, arm.GetIdx(), atom.GetIdx())
        if not text or arm.GetAtomicNum() == 7 and re.search('hydrazin|^amino$', text):
            return ''
        if arm.GetAtomicNum() == 7 and arm.IsInRing() and stem + ending == 'sulfonyl':
            from .branch.functional_groups import ring_acyl_spelling
            acyl = ring_acyl_spelling(text[1:-1] if text[0] == '(' and _closes(text) else text, 'sulfonyl')
            if acyl:
                return acyl
        return _run([text] if text.isalpha() else [text.strip('()') if text.count('(') == 1 and _closes(text) else text]
                    ) + stem + ending
    keep = set(collect_subtree(mol, arm.GetIdx(), atom.GetIdx())) | {atom.GetIdx(), *(n.GetIdx() for n in doubles)}
    copy = Chem.RWMol(mol)
    for n in doubles:
        copy.GetAtomWithIdx(n.GetIdx()).SetAtomicNum(8)
    copy.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(16)
    copy.AddBond(atom.GetIdx(), copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    for idx in sorted(set(range(mol.GetNumAtoms())) - keep, reverse=True):
        copy.RemoveAtom(idx)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    match = re.fullmatch(r'(.*)sulf(?:in|on)ic acid', _named(Chem.MolToSmiles(acid)))
    return match[1] + stem + ending if match else ''


def _sulfinothioyl(mol, nitrogen):
    """The sulfur atom of R-S(=S)-N or R-S(=O)(=S)-N, whose amides have no amido prefix."""
    found = [n for n in nitrogen.GetNeighbors() if n.GetAtomicNum() == 16 and n.GetTotalValence() in {4, 6} and any(
        m.GetAtomicNum() == 16 and m.GetDegree() == 1 and order(mol, n.GetIdx(), m.GetIdx()) == 2
        for m in n.GetNeighbors()) and any(m.GetAtomicNum() == 6 for m in n.GetNeighbors())]
    return found[0] if len(found) == 1 and nitrogen.GetTotalValence() == 3 and not nitrogen.IsInRing() and all(
        b.GetBondTypeAsDouble() == 1 for b in nitrogen.GetBonds()) else None


def _hydrazinyl(mol, Chem, atom, host, singles, doubles):
    if _sulfinothioyl(mol, atom) is not None:
        texts = [prefix_text(mol, Chem, n.GetIdx(), atom.GetIdx()) for n in singles]
        if not all(texts):
            return ''
        return (_run(texts) if len(texts) > 1 else f'({texts[0]})') + 'amino'
    second = [n for n in singles if n.GetAtomicNum() == 7]
    if doubles or len(second) != 1 or second[0].IsInRing() or second[0].GetFormalCharge():
        return ''
    far = second[0]
    others, ylidene, other = _around(mol, far.GetIdx(), atom.GetIdx())
    if other or len(ylidene) > 1:
        return ''
    for n in others:
        if n.GetAtomicNum() == 6 and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetAtomicNum() != 6
                                         for b in n.GetBonds()) and not any(
                b.GetBondTypeAsDouble() == 1 and b.GetOtherAtom(n).GetAtomicNum() == 7
                and b.GetOtherAtomIdx(n.GetIdx()) != far.GetIdx() for b in n.GetBonds()):
            return ''  # hydrazido prefix
        if n.GetAtomicNum() == 6 and any(m.GetAtomicNum() == 7 and m.GetIdx() != far.GetIdx() and any(
                k.GetAtomicNum() == 7 and k.GetIdx() != n.GetIdx() for k in m.GetNeighbors()) for m in n.GetNeighbors()):
            return ''  # carbonohydrazido prefixes
        if n.GetAtomicNum() not in {6, 7} or n.GetAtomicNum() == 7 and not n.GetFormalCharge():
            return ''
    if ylidene:
        return ''
    near = [n for n in singles if n.GetIdx() != far.GetIdx()]
    if any(n.GetAtomicNum() not in {6, 7} or n.GetAtomicNum() == 7 and not n.GetFormalCharge() for n in near):
        return ''
    rows = [('1', prefix_text(mol, Chem, n.GetIdx(), atom.GetIdx())) for n in near]
    rows += [('2', prefix_text(mol, Chem, n.GetIdx(), far.GetIdx())) for n in others]
    if not rows or not all(text for _loc, text in rows):
        return ''
    rows = [(loc, t[1:-1] if t[0] == '(' and _closes(t) else t) for loc, t in rows]
    return format_prefixes(rows, hierarchical_enclosures=True) + 'hydrazin-1-yl'


def _cuts(mol, atoms):
    """(host, root) of the outermost heteroatom groups seen from ``atoms``."""
    found, seen, pending = [], set(atoms), list(atoms)
    while pending:
        i = pending.pop()
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j in seen:
                continue
            seen.add(j)
            bond = mol.GetBondBetweenAtoms(i, j)
            exotic = (not bond.IsInRing() and bond.GetBondTypeAsDouble() == 1 and not n.IsInRing() and (
                n.GetAtomicNum() in _HYDRIDE and n.GetTotalValence() > 1
                or n.GetAtomicNum() in {16, 34} and n.GetTotalValence() > 2
                or n.GetAtomicNum() == 7 and not n.GetFormalCharge() and mol.GetAtomWithIdx(i).GetAtomicNum() == 6
                and _sulfinothioyl(mol, n) is not None
                or n.GetAtomicNum() == 7 and any(m.GetAtomicNum() == 7 and m.GetIdx() != i and not m.GetIsAromatic()
                                                 for m in n.GetNeighbors()) and not n.GetFormalCharge()))
            if exotic and mol.GetAtomWithIdx(i).GetAtomicNum() != 6 and not (
                    mol.GetAtomWithIdx(i).IsInRing() or any(m.GetAtomicNum() == 16 and m.GetDegree() == 1
                                                            for m in n.GetNeighbors())):
                return [], seen  # an amido or acyloxy prefix
            if exotic and n.GetAtomicNum() != 7 and any(
                    m.GetAtomicNum() == n.GetAtomicNum() and m.GetIdx() != i and not (
                        n.GetAtomicNum() == 16 and m.GetTotalValence() == 2 and all(
                            k.GetIdx() == j or k.GetAtomicNum() == 6 for k in m.GetNeighbors()))
                    for m in n.GetNeighbors()):
                return [], seen  # a homogeneous chain, P-68.1
            if exotic:
                found.append((i, j))
            else:
                pending.append(j)
    return found, seen


def hetero_prefix_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetIsotope() or a.GetNumRadicalElectrons() or int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    if any(a.GetFormalCharge() and a.GetAtomicNum() != 7 and not any(
            n.GetFormalCharge() == 1 for n in a.GetNeighbors()) for a in mol.GetAtoms()):
        return None
    carboxyl = mol.GetSubstructMatches(Chem.MolFromSmarts('[#6]C(=O)[OX2]'))
    if not carboxyl:
        return None
    acids = [m for m in carboxyl if mol.GetAtomWithIdx(m[3]).GetDegree() == 1]
    senior = acids or carboxyl
    if not acids and len(senior) != 1:
        return None
    found, seen = _cuts(mol, [senior[0][1]])
    if not found or _heteroatom_chain(mol) or any(set(m) - seen for m in senior):
        return None
    name = _marked_name(mol, Chem, found, len(senior))
    if not name or not name.endswith(' acid' if acids else 'ate'):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset(m[1] for m in senior), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _heteroatom_chain(mol):
    """Four heterounits may make a replacement chain (P-51.4.1)."""
    return sum(a.GetAtomicNum() not in {1, 6} and a.GetDegree() > 1 and not a.IsInRing()
               and sum(n.GetAtomicNum() == 6 for n in a.GetNeighbors()) == 2 for a in mol.GetAtoms()) > 3


def _marked_name(mol, Chem, found, acids):
    from .branch_rules import collect_subtree
    from .modified_acid_prefixes import _named
    from .prefix_presentation import normalize_enclosing_marks
    present = {a.GetAtomicNum() for a in mol.GetAtoms()}
    free, words, removed = [row for row in _MARKERS if row[0] not in present], {}, set()
    copy = Chem.RWMol(mol)
    texts = {row: _own_text(mol, Chem, row[1], row[0]) for row in found}
    if not any(texts.values()) or acids > 1 and len(set(texts.values())) > 1:
        return ''
    # The markers keep the alphabetical order of the real prefixes; of two that differ in
    # bonding number only, the higher one stays on the parent chain (P-45.3).
    def citation(row):
        number = re.match(r'(?:lambda|λ)(\d+)-', texts[row])
        word = texts[row][number.end():] if number else texts[row]
        return prefix_alphabetization_key(word), int(number.group(1)) if number else 0

    for host, root in sorted((row for row in found if texts[row]), key=citation):
        text = texts[host, root]
        if text not in words:
            if not free:
                return ''
            words[text] = free.pop(0)
        copy.AddBond(host, copy.AddAtom(Chem.Atom(words[text][0])), Chem.BondType.SINGLE)
        removed |= set(collect_subtree(mol, root, host))
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    name = _named(Chem.MolToSmiles(related))
    split = split_prefixes(name.split(' ', 1)[-1] if name.endswith('ate') else name)
    if split is None:
        return ''
    lead = name.split(' ', 1)[0] + ' ' if name.endswith('ate') and ' ' in name else ''
    back = {word: text for text, (_number, word) in words.items()}
    if fused_marker(name, back):
        return ''
    if any(word in lead or word in split[1] for word in back) and split[0]:
        return ''
    if not split[0]:
        body = split[1]
        word = next((w for w in back if re.match(rf'[(\[{{]*{w}', body)), None)
        if word is None or len(back) != 1 or body.count(word) != 1:
            return ''
        body = re.sub(rf'^{word}amino', f'({word}amino)', body)
        return normalize_enclosing_marks(lead + body.replace(word, _run([back[word]]) if back[word].isalpha()
                                                             else f'({back[word]})'))
    rows = []
    for locant, text in split[0]:
        text = back.get(text) or _nested(text, back)
        if marker_left(text, back):
            return ''
        rows.append((locant, text))
    parent = split[1]
    return normalize_enclosing_marks(lead + format_prefixes(rows, hierarchical_enclosures=True)
                                     + ('-' if parent[:1].isdigit() else '') + parent)
