"""P-51.4.1.2 and P-15.4.3.2: a principal chain with replacement prefixes, its suffixes and its substituents."""
from __future__ import annotations

from dataclasses import dataclass

from .constants import MULT, ROOTS

_CHAIN = {6: 4, 7: 3, 8: 2, 16: 2}
_SENIOR = (8, 16, 7, 15)


@dataclass(frozen=True, slots=True)
class ChainGroup:
    """A characteristic group cited as suffix: its chain atom, its other atoms, its (nitrogen atom, primes)."""

    anchor: int
    atoms: frozenset
    nitrogens: tuple = ()


_HALIDES = ('fluoride', 'chloride', 'bromide', 'iodide')


def written_chains(mol, Chem, path, groups, word):
    """[(P-44.4 key, name)] of the chain in both directions with ``word`` as the suffix of every group."""
    from .component_mapping import MappedComponent, decorate_component, mapped_general_branch
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import stereo_numbering
    from .ring_units import join_replacements

    size, inside = len(path), set(path).union(*(group.atoms for group in groups))
    nitrogens = {i for group in groups for i, _marks in group.nitrogens}
    if size not in ROOTS or len(inside) != size + sum(len(group.atoms) for group in groups):
        return
    owned, prefixes, branches = set(inside), [], []
    for host in (*path, *sorted(nitrogens)):
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            root = neighbor.GetIdx()
            if root in inside:
                continue
            order = mol.GetBondBetweenAtoms(host, root).GetBondTypeAsDouble()
            if neighbor.GetAtomicNum() == 8 and neighbor.GetDegree() == 1 and order == 2:
                text, members = 'oxo', frozenset((root,))
            else:
                text, members = mapped_general_branch(mol, Chem, root, host)
            if not text or root not in members or members & owned or any(c.isspace() for c in text):
                return
            owned |= members
            prefixes.append((host, text))
            branches.append((root, host, frozenset(members), text))
    if owned != set(range(mol.GetNumAtoms())):
        return
    for order in (path, path[::-1]):
        place = {i: k for k, i in enumerate(order, 1)}
        hetero = {}
        for i in order:
            number = mol.GetAtomWithIdx(i).GetAtomicNum()
            if number != 6:
                valence = mol.GetAtomWithIdx(i).GetTotalValence()
                hetero.setdefault(number, []).append(
                    (place[i], str(place[i]), str(valence) if number == 15 and valence != 3 else ''))
        double, triple = multiple_bonds(mol, order)
        sites = [place[group.anchor] for group in groups]
        suffix = word if len(groups) == 1 else MULT[len(groups)] + word
        if ' ' in word and word.split()[-1] in _HALIDES and len(groups) > 1:
            suffix = suffix.replace(' ', ' ' + MULT[len(groups)])
        names = {i: 'N' + marks if len(groups) == 1 else f'N{marks}^{site}'
                 for group, site in zip(groups, sites) for i, marks in group.nitrogens}
        mapping = tuple((i, str(place[i])) for i in order)
        vowel = suffix[0] in 'aeiou'
        text = decorate_component(mol, Chem, MappedComponent(
            f"{join_replacements(hetero)}{stem(size, double, triple)}{'' if vowel else 'e'}-"
            f"{','.join(map(str, sorted(sites)))}-{suffix}",
            (*mapping, *names.items()), frozenset((*path, *nitrogens)),
            tuple((str(place[host]) if host in place else names[host], text) for host, text in prefixes),
            frozenset(range(mol.GetNumAtoms())) - {*path, *nitrogens}, systematic_parent=True,
            prefix_branch_ownership=tuple(branches)))
        if not text:
            return
        cited = sorted((prefix_alphabetization_key(text), text, place.get(host, 0)) for host, text in prefixes)
        yield ((sorted(row[0] for rows in hetero.values() for row in rows),
                [sorted(row[0] for row in hetero.get(z, ())) for z in _SENIOR], sorted(sites),
                sorted(double + triple), double,
                -len(prefixes), sorted(place.get(host, 0) for host, _ in prefixes), [row[2] for row in cited],
                stereo_numbering(mol, dict(mapping))), text)


def multiple_bonds(mol, path):
    """The locants of the double and of the triple bonds of a chain."""
    orders = [mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() for a, b in zip(path, path[1:])]
    return tuple([k for k, order in enumerate(orders, 1) if order == wanted] for wanted in (2, 3))


def stem(size, double, triple):
    """tetradecan, tetradec-2-en, tetradeca-2,4-dien, tetradec-2-en-13-yn."""
    if not double and not triple:
        return ROOTS[size] + 'an'
    ends = ''.join(f"-{','.join(map(str, places))}-{MULT[len(places)] if len(places) > 1 else ''}{ending}"
                   for places, ending in ((double, 'en'), (triple, 'yn')) if places)
    return ROOTS[size] + ('a' if len(double or triple) > 1 else '') + ends
