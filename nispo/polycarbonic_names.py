"""P-65.2.3 and P-66: di-, tri- and tetracarbonic acids and their derivatives.

Carbonyl-type carbon atoms joined by one chalcogen, peroxy or NH bridge each
form a polynuclear carbonic acid. Its atoms are numbered alternately, carbon
at the odd positions and bridges at the even ones, and every replaced oxygen
is cited with its position. From five carbon atoms on the chain is a replacement chain with
principal groups at its ends (P-65.2.3.1.5).
"""
from __future__ import annotations

from .constants import MULT, ROOTS
from .formatting import format_prefixes, prefix_alphabetization_key
from .modified_acid_names import _competes, _others, arm_text, order
from .naming_methods import MethodDecision

RULE = 'P-65.2.3/P-65.5.2/P-66.1.6.2'
_CHALCOGEN = {16: 'thio', 34: 'seleno', 52: 'telluro'}
_HALIDE = {9: 'fluor', 17: 'chlor', 35: 'brom', 53: 'iod'}
_ENDS = ('acid', 'halide', 'pseudohalide', 'amide', 'hydrazide')


def _plain(atom):
    return not (atom.IsInRing() or atom.GetFormalCharge() or atom.GetIsotope()
                or atom.GetNumRadicalElectrons())


def _double(mol, carbon):
    """(kind, atoms) of the doubly bonded ligand of a carbonic carbon."""
    found = [n for n in carbon.GetNeighbors() if order(mol, carbon.GetIdx(), n.GetIdx()) == 2]
    if len(found) != 1 or not _plain(found[0]):
        return None
    atom = found[0]
    if atom.GetAtomicNum() in {8, 16, 34, 52} and atom.GetDegree() == 1:
        return atom.GetAtomicNum(), {atom.GetIdx()}
    if atom.GetAtomicNum() == 7:
        if atom.GetDegree() == 1:
            return 'imid', {atom.GetIdx()}
        other = _others(mol, atom, carbon.GetIdx())[0]
        if (other.GetAtomicNum() == 7 and other.GetDegree() == 1 and other.GetTotalNumHs() == 2):
            return 'hydrazon', {atom.GetIdx(), other.GetIdx()}
    return None


def _center(mol, atom):
    return (atom.GetAtomicNum() == 6 and _plain(atom) and atom.GetDegree() == 3
            and all(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()) and _double(mol, atom) is not None)


def _step(mol, carbon, ligand):
    """The next centre through one bridge: (centre, bridge atoms, kind)."""
    path, previous, current = [ligand], carbon, ligand
    while len(path) <= 2:
        if not _plain(current) or current.GetDegree() != 2:
            return None
        following = next(n for n in current.GetNeighbors() if n.GetIdx() != previous.GetIdx())
        if order(mol, current.GetIdx(), following.GetIdx()) != 1:
            return None
        if _center(mol, following):
            numbers = tuple(a.GetAtomicNum() for a in path)
            kind = {(8,): '', (7,): 'imido', (8, 8): 'peroxy', (16, 16): 'dithioperoxy',
                    (16,): 'thio', (34,): 'seleno', (52,): 'telluro'}.get(numbers)
            return None if kind is None else (following, {a.GetIdx() for a in path}, kind)
        previous, current = current, following
        path.append(current)
    return None


def _terminal(mol, carbon, ligand):
    """(class, word, prefix, replacements, atoms, arms) of an end group."""
    number, idx = ligand.GetAtomicNum(), ligand.GetIdx()
    if not _plain(ligand):
        return None
    others = _others(mol, ligand, carbon.GetIdx())
    if number in _HALIDE and not others:
        stem = _HALIDE[number]
        return 'halide', stem + 'ide', stem + 'o', (), {idx}, []
    if number in {8, 16, 34, 52}:
        own = (_CHALCOGEN[number],) if number != 8 else ()
        if not others:
            return ('acid', '', '', own, {idx}, []) if ligand.GetTotalNumHs() == 1 else None
        end = others[0]
        if (number == 8 and end.GetAtomicNum() == 8 and end.GetDegree() == 1 and _plain(end)
                and end.GetTotalNumHs() == 1):
            return 'acid', '', '', ('peroxy',), {idx, end.GetIdx()}, []
        return None
    if number != 7 or ligand.GetTotalValence() != 3:
        return None
    if len(others) == 1 and order(mol, idx, others[0].GetIdx()) == 2:
        carbonyl = others[0]
        end = _others(mol, carbonyl, idx)
        if (carbonyl.GetAtomicNum() == 6 and len(end) == 1 and end[0].GetDegree() == 1
                and order(mol, carbonyl.GetIdx(), end[0].GetIdx()) == 2 and end[0].GetAtomicNum() in {8, 16, 34}):
            word = {8: 'isocyanat', 16: 'isothiocyanat', 34: 'isoselenocyanat'}[end[0].GetAtomicNum()]
            return 'pseudohalide', word + 'e', word + 'ido', (), {idx, carbonyl.GetIdx(), end[0].GetIdx()}, []
        return None
    if any(order(mol, idx, n.GetIdx()) != 1 for n in others):
        return None
    beta = [n for n in others if n.GetAtomicNum() == 7]
    if len(beta) == 1 and beta[0].GetDegree() == 1 and len(others) == 1:
        return 'hydrazide', 'hydrazide', 'hydrazido', (), {idx, beta[0].GetIdx()}, []
    if beta or any(n.GetAtomicNum() != 6 or _center(mol, n) for n in others):
        return None
    return 'amide', 'amide', 'amido', (), {idx}, [(n.GetIdx(), idx) for n in others]


def _chain(mol):
    centers = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and _center(mol, a)}
    if len(centers) < 2:
        return None
    for start in sorted(centers):
        links = _links(mol, start)
        if links is None or len(links) != 1:
            continue
        path, bridges, previous, current = [start], [], None, start
        while True:
            following = [row for row in _links(mol, current) or () if row[0].GetIdx() != previous]
            if len(following) != 1 or following[0][0].GetIdx() in path:
                break
            previous, current = current, following[0][0].GetIdx()
            path.append(current)
            bridges.append(following[0])
        if len(path) >= 2:
            return path, bridges
    return None


def _links(mol, idx):
    carbon = mol.GetAtomWithIdx(idx)
    rows = []
    for ligand in carbon.GetNeighbors():
        if order(mol, idx, ligand.GetIdx()) == 1:
            row = _step(mol, carbon, ligand)
            if row is not None:
                rows.append(row)
    return rows


def _multiplied(count, word):
    return (MULT[count] if count > 1 else '') + word


def polycarbonic_decision(mol, Chem):
    if mol.GetNumHeavyAtoms() > 80 or len(Chem.GetMolFrags(mol)) != 1:
        return None
    found = _chain(mol)
    if found is None:
        return None
    path, bridges = found
    count, owned, doubles = len(path), set(path), []
    for idx in path:
        kind, atoms = _double(mol, mol.GetAtomWithIdx(idx))
        doubles.append(kind)
        owned |= atoms
    for _centre, atoms, _kind in bridges:
        owned |= atoms
    ends = []
    for idx in (path[0], path[-1]):
        carbon = mol.GetAtomWithIdx(idx)
        rest = [n for n in carbon.GetNeighbors() if n.GetIdx() not in owned]
        if len(rest) != 1:
            return None
        end = _terminal(mol, carbon, rest[0])
        if end is None:
            return None
        ends.append(end)
        owned |= end[4]
    from .branch_rules import collect_subtree
    arms = [[], []]
    # P-41: no acid, ester or amide competes with a diamide of a polycarbonic acid.
    plain = all(end[0] == 'amide' for end in ends) and not _competes(mol, (), owned, 2) and not any(
        a.GetFormalCharge() or a.GetIsotope() for a in mol.GetAtoms())
    for i, end in enumerate(ends):
        for root, blocked in end[5]:
            branch = set(collect_subtree(mol, root, blocked))
            text = arm_text(mol, Chem, root, blocked)
            if branch & owned or not text or ' ' in text or not plain and any(
                    mol.GetAtomWithIdx(j).GetAtomicNum() not in {6, 9, 17, 35, 53} for j in branch):
                return None  # a second class would need the P-41 comparison
            owned |= branch
            arms[i].append(text)
    if owned != {a.GetIdx() for a in mol.GetAtoms()}:
        return None
    name = (_replacement_chain(path, doubles, bridges, ends, arms) if count > 4
            else _polycarbonic(doubles, bridges, ends, arms))
    if not name:
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(path), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _polycarbonic(doubles, bridges, ends, arms):
    count = len(doubles)
    stem = 'carbonic'
    if any(end[0] == 'acid' for end in ends):
        if (count == 2 and bridges[0][2] == 'imido' and not any(end[3] for end in ends)
                and 'amide' in {end[0] for end in ends}):
            return ''  # a substituted carbamic acid, P-65.2.1.4
    elif set(doubles) in ({'imid'}, {'hydrazon'}):
        if any('peroxy' in kind for _c, _a, kind in bridges):
            return ''  # named as a peroxyanhydride of the carbamimidic acids
        stem = 'carbonimidic' if doubles[0] == 'imid' else 'carbonohydrazonic'
        doubles = [8] * count
    elif 'imid' in doubles:
        return ''  # urea and guanidine are the retained parents
    if 'hydrazon' in doubles:
        return ''
    senior = min(_ENDS.index(end[0]) for end in ends)
    if any(arms) and _ENDS[senior] != 'amide':
        return ''
    options = []
    for flip in (False, True):
        direction = -1 if flip else 1
        ds, bs, es, rs = doubles[::direction], bridges[::direction], ends[::direction], arms[::direction]
        rows, last = [], 2 * count - 1
        for i, kind in enumerate(ds):
            if kind != 8:
                rows.append((2 * i + 1, 'imido' if kind == 'imid' else _CHALCOGEN[kind]))
        for i, (_centre, _atoms, kind) in enumerate(bs):
            if kind:
                rows.append((2 * i + 2, kind))
        for position, end in ((1, es[0]), (last, es[1])):
            rows += [(position, word) for word in end[3]]
            if _ENDS.index(end[0]) != senior and end[2]:
                rows.append((position, end[2]))
        nitrogens = [(position, text) for position, texts in ((1, rs[0]), (last, rs[1])) for text in texts]
        grouped = {}
        for position, word in rows:
            grouped.setdefault(word, []).append(position)
        cited = sorted(grouped, key=prefix_alphabetization_key)
        key = (sorted(p for p, _w in rows), [sorted(grouped[w]) for w in cited],
               sorted(p for p, _t in nitrogens),
               [p for p, t in sorted(nitrogens, key=lambda row: (prefix_alphabetization_key(row[1]), row[0]))])
        options.append((key, grouped, cited, nitrogens, es))
    _key, grouped, cited, nitrogens, es = min(options, key=lambda row: row[0])
    acid = _ENDS[senior] == 'acid'
    replaceable = 2 * count + 1
    chalcogens = [w for w in cited if w in _CHALCOGEN.values()]
    everything = (acid and len(cited) == 1 == len(chalcogens)
                  and len(grouped[cited[0]]) == replaceable)
    # P-66.4.1.2.2: every bridge of an imidodicarbonimidic amide is NH.
    everything = everything or (stem == 'carbonimidic' and cited == ['imido']
                                and len(grouped['imido']) == count - 1)
    halogen_only = len(cited) == 1 and cited[0] in {'fluoro', 'chloro', 'bromo', 'iodo'}
    if everything:
        prefix = _multiplied(len(grouped[cited[0]]), cited[0])
    elif halogen_only:
        prefix = cited[0]
    else:
        prefix = '-'.join(','.join(map(str, sorted(grouped[w]))) + '-' + _multiplied(len(grouped[w]), w)
                          for w in cited)
    substituents = format_prefixes([(f'N^{p}', t) for p, t in nitrogens], hierarchical_enclosures=True)
    body = prefix + MULT[count] + stem
    if substituents:
        body = substituents + ('-' if prefix[:1].isdigit() else '') + body
    if acid:
        return body + ' acid'
    words = sorted(end[1] for end in es if _ENDS.index(end[0]) == senior)
    if len(words) == 2 and words[0] == words[1]:
        return f'{body} di{words[0]}'
    return body + ' ' + ' '.join(words)


def _replacement_chain(path, doubles, bridges, ends, arms):
    """A longer polycarbonic acid, named as a replacement chain."""
    kinds = {kind for _c, _a, kind in bridges}
    if len(kinds) != 1 or len(set(doubles)) != 1 or any(arms) or ends[0][0] != ends[1][0]:
        return ''
    element = {'': 'oxa', 'imido': 'aza'}.get(kinds.pop())
    length = 2 * len(path) - 1
    if element is None or length not in ROOTS or ends[0][3] or ends[1][3]:
        return ''
    word = {8: 'oxo', 'imid': 'imino'}.get(doubles[0])
    inner = range(3, length - 1, 2)
    evens = range(2, length, 2)
    if word is None or len(inner) not in MULT or len(evens) not in MULT:
        return ''
    multiplier = MULT[len(evens)]
    head = (','.join(map(str, inner)) + '-' + MULT[len(inner)] + word + '-'
            + ','.join(map(str, evens)) + '-' + multiplier + element + ROOTS[length] + 'ane')
    if ends[0][0] == 'acid' and doubles[0] == 8:
        return head + 'dioic acid'
    if ends[0][0] == 'amide':
        return f"{head}-1,{length}-di{'imidamide' if doubles[0] == 'imid' else 'amide'}"
    return ''
