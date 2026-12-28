"""P-67.2 di- and polynuclear noncarbon acids of one element.

The chain of like centres is read first: centres bonded directly give a
hypo- (or thionic) acid, and centres bridged by one chalcogen or nitrogen
atom, or by a dichalcogen, the di-, tri- and higher condensed acids. All
replacements are prefixes with chain locants (P-67.2.3). The classes and the
ligand reader are those of the mononuclear acids.
"""
from __future__ import annotations

from collections import Counter
from itertools import permutations, product

from .constants import MULT
from .formatting import format_prefixes, prefix_alphabetization_key
from .naming_methods import MethodDecision
from .noncarbon_acids import (
    _CLASS, _HYDROGEN, _HALIDE_ORDER, _REPLACE, _SYMBOL, ACID, ANHYDRIDE, ESTER, HALIDE, AMIDE,
    CHALCOGENS, Declined, _others, _plain, acyl_acid, branch, ester_words, order, organic_rank,
    parent_acid, read_centre, unambiguous_esters)

RULE = 'P-67.2.1/P-67.2.2/P-67.2.3'
_ELEMENTS = frozenset({5, 14, 15, 16, 33, 34, 51, 52})
_PREFIX = {'imid': 'imido', 'amid': 'amido', 'cyanid': 'cyano', 'isocyanid': 'isocyano',
           'azid': 'azido', 'fluorid': 'fluoro', 'chlorid': 'chloro', 'bromid': 'bromo',
           'iodid': 'iodo', 'hydrazid': 'hydrazido'}


def _is_chalcogen_bridge(mol, atom):
    """A sulfur, selenium or tellurium atom that is no acid centre itself."""
    return atom.GetAtomicNum() in CHALCOGENS and all(
        b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds())


def _links(mol, atom):
    """(next centre, bridge atoms, replacement word) for each link."""
    number, out = atom.GetAtomicNum(), []
    for near in atom.GetNeighbors():
        if order(mol, atom.GetIdx(), near.GetIdx()) != 1 or near.GetFormalCharge():
            continue
        if near.GetAtomicNum() == number and not _is_chalcogen_bridge(mol, near):
            out.append((near.GetIdx(), (), ''))
            continue
        z = near.GetAtomicNum()
        if near.GetDegree() != 2 or z not in CHALCOGENS and z != 7 or near.IsInRing():
            continue
        far = _others(near, atom.GetIdx())[0]
        if order(mol, near.GetIdx(), far.GetIdx()) != 1:
            continue
        if far.GetAtomicNum() == number and not _is_chalcogen_bridge(mol, far):
            out.append((far.GetIdx(), (near.GetIdx(),), 'imid' if z == 7 else _REPLACE.get(z, '')))
        elif z in (8, 16) and far.GetAtomicNum() == z and far.GetDegree() == 2:
            last = _others(far, near.GetIdx())[0]
            if last.GetAtomicNum() == number and order(mol, far.GetIdx(), last.GetIdx()) == 1:
                out.append((last.GetIdx(), (near.GetIdx(), far.GetIdx()),
                            'peroxy' if z == 8 else 'dithioperoxy'))
    return out


def _chains(mol):
    """Unbranched chains of like centres as (centres, bridges)."""
    seen, found = set(), []
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() not in _ELEMENTS or atom.IsInRing() or atom.GetIdx() in seen
                or _is_chalcogen_bridge(mol, atom)):
            continue
        if len(_links(mol, atom)) != 1:
            continue
        path, bridges, previous = [atom.GetIdx()], [], None
        while True:
            links = [row for row in _links(mol, mol.GetAtomWithIdx(path[-1])) if row[0] != previous]
            if not links:
                break
            if len(links) > 1 or links[0][0] in path:
                path = []
                break
            previous = path[-1]
            path.append(links[0][0])
            bridges.append(links[0][1:])
        seen.update(path)
        if len(path) > 1:
            found.append((path, bridges))
    return found


def _stem(number, direct, count, stem, higher, ion):
    from .noncarbon_acids import _ending
    if number == 16:
        if direct:
            return 'dithion' + (('ate' if ion else 'ic') if higher else ('ite' if ion else 'ous'))
        if not higher:
            raise Declined                   # sulfurous residues: a chain hydride
    text = _ending(stem, [], higher, ion)
    return ('hypo' if direct else '') + MULT[count] + text


def one_arrangement(where, ligands, esters, texts):
    """Whether the organyl groups can be placed on the centres in one way only."""
    names = {id(row): text for row, text in zip(esters, texts)}
    slots = [(place, names.get(id(row), '')) for place, row in ligands if row.kind in ('ester', 'acid', 'anion')]
    if len(slots) - len(esters) == 0 and len(set(texts)) == 1:
        return True
    if len(slots) > 7:
        return False
    # Replaced centres differ from each other, so a reversal counts only between equal ones.
    kinds = [tuple(sorted((row.kind, row.word) for p, row in ligands
                          if p == place and row.kind not in ('ester', 'acid', 'anion'))) for place in where]

    def picture(words):
        rows = [(kind, tuple(sorted(w for (p, _), w in zip(slots, words) if p == place)))
                for place, kind in zip(where, kinds)]
        return min(tuple(rows), tuple(reversed(rows)))

    return len({picture(words) for words in set(permutations([text for _, text in slots]))}) == 1


def one_placement(where, ligands, bridges, esters, texts):
    """The same for mixed chalcogens: an O-ester needs an oxygen atom of its centre, an S-ester a sulfur atom."""
    slots = {place: sum(p == place and row.kind in ('ester', 'acid', 'anion') for p, row in ligands) for place in where}
    atoms = {place: Counter(c for p, row in ligands if p == place for c in row.chalcogens) for place in where}
    kinds = [(slots[p], sorted(atoms[p].items()), sorted(row.word or '' for q, row in ligands if q == p and row.kind not in (
        'ester', 'acid', 'anion', 'oxo'))) for p in where]
    links = [word for _, word in bridges]
    mirrored = kinds == kinds[::-1] and links == links[::-1]
    groups = sorted((row.chalcogens[0], text) for row, text in zip(esters, texts))
    if len(where) ** len(groups) > 5000:
        return False
    found = set()
    for places in product(where, repeat=len(groups)):
        used = Counter((place, group[0]) for place, group in zip(places, groups))
        if any(places.count(p) > slots[p] for p in where) or any(n > atoms[p][c] for (p, c), n in used.items()):
            continue
        picture = tuple(tuple(g for g, p in zip(groups, places) if p == place) for place in where)
        found.add(min(picture, picture[::-1]) if mirrored else picture)
    return len(found) == 1


def _variant(mol, Chem, path, bridges):
    number = mol.GetAtomWithIdx(path[0]).GetAtomicNum()
    direct = [not atoms for atoms, _ in bridges]
    if any(direct) and (len(path) != 2 or number in (34, 52)):
        raise Declined
    direct = direct[0]
    count = len(path)
    if count > 9:
        raise Declined
    skip = {i for atoms, _ in bridges for i in atoms} | (set(path) if direct else set())
    centres = [read_centre(mol, mol.GetAtomWithIdx(i), skip) for i in path]
    if None in centres:
        raise Declined
    parents = [parent_acid(number, c, 1 if i in (0, count - 1) else 2) for i, c in enumerate(centres)]
    if None in parents or parents[0] != parents[-1] or len({p[1] for p in parents}) != 1:
        raise Declined
    if any(c.hydrogens or c.of('substituent') for c in centres[1:-1]):
        raise Declined
    stem, higher, _ = parents[0]
    step = 1 if direct else 2
    where = [1 + step * i for i in range(count)]
    ligands = [(where[i], row) for i, c in enumerate(centres) for row in c.ligands]
    ranks = [_CLASS[row.kind] for _, row in ligands if row.kind in _CLASS]
    if not ranks:
        raise Declined
    rank = min(ranks)
    if any(row.kind in ('nitrido', 'hydrazono', 'hydrazide') for _, row in ligands):
        raise Declined
    if rank == ACID and any(row.kind == 'anhydride' for _, row in ligands) or (
            rank == ANHYDRIDE and any(row.kind == 'ester' for _, row in ligands)):
        raise Declined
    if number in (5, 14) and rank >= HALIDE:
        raise Declined
    used = set(path)
    for atoms, _ in bridges:
        used.update(atoms)
    for _, row in ligands:
        if used & row.atoms:
            raise Declined
        used.update(row.atoms)

    prefixes, locanted = [], False           # replacement prefixes
    substituents = []
    for i, (atoms, word) in enumerate(bridges):
        if word:
            prefixes.append((where[i] + 1, _PREFIX.get(word, word)))
            locanted = True
        if word == 'imid':
            nitrogen = mol.GetAtomWithIdx(atoms[0])
            if nitrogen.GetTotalNumHs() != 1:
                raise Declined
    halides = [row for _, row in ligands if row.kind == 'halide']
    halogens = [row for row in halides if row.word in _HALIDE_ORDER]
    named = []
    for place, row in ligands:
        if row.kind == 'substituent':
            text = branch(mol, Chem, *row.cuts[0], used)
            substituents.append((_SYMBOL[number], place, text))
            continue
        texts = [branch(mol, Chem, *cut, used) for cut in row.cuts] if row.kind in (
            'imido', 'amide') else []
        if texts:
            substituents.append(('N', place, texts))
        own = _CLASS.get(row.kind, -1) == rank or rank == ESTER and row.kind == 'ester'
        if own and rank == HALIDE and halogens and row not in halogens:
            own = False
        if rank == ACID and row.kind == 'ester':
            own = True
        if own:
            named.append((place, row))
            if rank <= ESTER and row.word:
                prefixes.append((place, row.word))
                # An S-ester shows where its own sulfur is (P-67.2.5.2: S-ethyl O-methyl
                # thiodisulfate); an acid sulfur is told from the bridge by its locant.
                locanted |= not direct and row.kind != 'ester' and row.word in _REPLACE.values()
        elif row.word:
            word = _PREFIX.get(row.word)
            if word is None and row.word.endswith('cyanatid'):
                word = row.word[:-2] + 'o'
            if word is None:
                if row.kind != 'oxo':
                    raise Declined
                word = row.word
            prefixes.append((place, word))
            locanted |= row.kind == 'imido' or not direct and word in _REPLACE.values()
    # The oxygen locants of a full ester leave only the bridge for the sulfur:
    # O^1,O^3-dimethyl thiodisulfate, P-67.2.5.2.
    bridge_only = (rank == ESTER and len(prefixes) == 1 and len(bridges) == 1
                   and bridges[0][1] in _REPLACE.values()
                   and all(row.kind in ('ester', 'oxo') for _, row in ligands))
    locanted &= not bridge_only
    if any('peroxo' in word for _, word in prefixes):
        raise Declined
    # P-67.2.5.2: the locants of the replaced atoms and O^3, S^1 tell the esters of different centres apart.
    placed = [row for _, row in named if row.kind == 'ester']
    organyls = [branch(mol, Chem, *row.cuts[0], used) for row in placed]
    vague = (placed and not direct and len({c for _, row in ligands for c in row.chalcogens}) > 1
             and not one_placement(where, ligands, bridges, placed, organyls))
    locanted |= bool(vague) or count > 2 and any(row.word for row in placed)
    grouped = {}
    for place, word in prefixes:
        grouped.setdefault(word, []).append(place)
    head = ''
    for word in sorted(grouped):
        places = sorted(grouped[word])
        text = (MULT[len(places)] if len(places) > 1 else '') + word
        if locanted:
            text = ','.join(map(str, places)) + '-' + text
            head += ('-' if head else '') + text
        else:
            head += text
    key = [sorted(p for p, _ in prefixes)] if locanted else [[]]
    # Substituents on nitrogen and on the centres.
    rows, single = [], sum(kind != 'N' for kind, _, _ in substituents)
    at_place = Counter()
    for kind, place, texts in sorted(substituents, key=lambda r: (r[0], r[1], -len(r[2]))):
        if kind == 'N':
            mark = 'N' + "'" * at_place[place] + f'^{place}'
            at_place[place] += 1
            rows += [(mark, text) for text in texts]
        else:
            rows.append((f'{kind}^{place}', texts))
    if single == 1 and len(rows) == 1:
        prefix = format_prefixes([('', rows[0][1])], omit_locants=True, hierarchical_enclosures=True)
    else:
        prefix = format_prefixes(rows, hierarchical_enclosures=True) if rows else ''
        if prefix and head[:1].isdigit():
            prefix += '-'
    key.append(sorted(p for _, p, _ in substituents))
    body = prefix + head

    def word(ion=False):
        return body + _stem(number, direct, count, stem, higher, ion)

    if rank in (ACID, ESTER):
        elements = {c for _, row in ligands for c in row.chalcogens}
        elements |= {CHALCOGENS[mol.GetAtomWithIdx(atoms[0]).GetAtomicNum()] for atoms, w in bridges
                     if atoms and w in _REPLACE.values()} if len(elements) > 1 else set()
        esters = [(place, row) for place, row in named if row.kind == 'ester']
        acids = [row for _, row in named if row.kind == 'acid']
        anions = [row for _, row in named if row.kind == 'anion']
        key.append(sorted(p for p, _ in esters))
        if not esters and not anions:
            name = word() + ' acid'
        else:
            uniform = len(elements) < 2 or unambiguous_esters(
                [row for _, row in ligands], bridges and any(w for _, w in bridges))
            uniform &= not vague
            repeated = Counter(row.chalcogens[0] for _, row in esters)
            pieces = [(row.chalcogens[0] + (f'^{place}' if vague or repeated[row.chalcogens[0]] > 1 else ''),
                      text) for (place, row), text in zip(esters, organyls)]
            if len(acids) > 9:
                raise Declined
            hydrogen = _HYDROGEN.get(len(acids)) or ((MULT[len(acids)] + 'hydrogen',) if acids else ())
            plain = len(elements) < 2 and not bridge_only
            uniform &= not bridge_only
            if len(elements) < 2 and not bridge_only and not one_arrangement(where, ligands, [row for _, row in esters], [t for _, t in pieces]):
                # P-65.6.3.3.2.2 and P-67.1.3.2: the chain locants tell which centre each organyl group is on.
                plain, uniform = False, False
                pieces = [(str(place), text) for (place, _), (_, text) in zip(esters, pieces)]
            name = ' '.join([*ester_words(pieces, uniform and len({t for _, t in pieces}) == 1 or plain),
                             *hydrogen, word(True)])
    elif rank == ANHYDRIDE:
        words = []
        for _, row in named:
            if row.word or not row.atoms:
                raise Declined
            bridge = row.cuts[0][0]
            centre = next(c for c in path if mol.GetBondBetweenAtoms(c, bridge))
            outer = _others(mol.GetAtomWithIdx(bridge), centre)[0]
            text, atoms = acyl_acid(mol, Chem, outer.GetIdx(), bridge)
            if atoms & used:
                raise Declined
            used.update(atoms)
            words.append(text)
        total = Counter(words)
        parts = [(own, own) for own in (word(),)] + [
            (t, (MULT[n] if n > 1 else '') + t) for t, n in total.items()]
        parts.sort(key=lambda r: prefix_alphabetization_key(r[0]))
        name = ' '.join(t for _, t in parts) + ' ' + (MULT[len(words)] if len(words) > 1 else '') + 'anhydride'
    elif rank == HALIDE:
        totals = Counter(row.word for _, row in named)
        name = word() + ''.join(
            ' ' + (MULT[n] if n > 1 else '') + (t[:-2] + 'e' if t.endswith('atid') else t + 'e')
            for t, n in sorted(totals.items()))
    else:
        name = word() + ' ' + (MULT[len(named)] if len(named) > 1 else '') + 'amide'
    if used != {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}:
        raise Declined
    owned = set(path).union(*(a for a, _ in bridges), *(row.atoms for _, row in ligands))
    return tuple(map(tuple, key)), name, rank, owned


def condensed_acid_decision(mol, Chem):
    from .polyol_ester_words import partial_ester_atoms

    if not _plain(mol):
        return None
    chains = _chains(mol)
    if len(chains) != 1:
        return None
    path, bridges = chains[0]
    try:
        rows = [_variant(mol, Chem, path, bridges), _variant(mol, Chem, path[::-1], bridges[::-1])]
    except (Declined, KeyError, IndexError):
        return None
    _, name, rank, owned = min(rows, key=lambda row: row[:2])
    if rank == ACID and path[0] in partial_ester_atoms(mol):
        rank = ESTER                # P-67.2.5.2: class 9
    if organic_rank(mol, owned) <= rank:
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned:
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(path), heavy, RULE,
                          component_roles=(('source-condensed-acid', heavy, ()),))
