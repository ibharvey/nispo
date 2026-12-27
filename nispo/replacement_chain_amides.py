"""P-51.4.1.1 and P-51.4.1.3: an 'a' chain with one amide group at its end as the parent.

An unbranched chain with four or more heterounits beside the amide group is a
replacement parent, N-cyclohexyl-...-tetraoxo-...-tetraazahexadecan-1-amide,
whatever amide, ester or ether links are in it. This holds only where the amide
is the senior class (P-41), where no ring bears an amide group of its own
(P-44.1.2.2) and where substitutive nomenclature would not have more amide
suffixes on one parent (P-51.4.1.3).
"""
from __future__ import annotations

from .constants import MULT, ROOTS
from .heterochain_parents import _units
from .replacement_chain_diesters import _CHAIN, _SENIOR, _chain_rank

_AMIDE = '[CX3;!R](=[OX1])[NX3;+0;!R]'       # an acyl group on a ring nitrogen atom is no amide (P-64.3)
# Classes 4 to 10 of P-41 off the rings, and every other suffix of the amide class.
_SENIOR_GROUPS = ('[CX3](=[O,S,N])[O,S;H1,-]', '[CX3;!R](=[O,S,N])[O,S;!R]', '[P,S,As,B,Si,Se](=O)[O,N,S,F,Cl]',
                  '[CX3](=[O,S])[F,Cl,Br,I]', '[P,B,Si,As][O,S]', '[CX3;!R](=[N,S])[NX3]', '[NX3,OX2][CX3;!R](=[OX1])[NX3]',
                  '[CX3](=[OX1])[NX3][NX3]', '[CX3;!R](=[OX1])[NX3;!R][CX3;!R]=[OX1]')
_LONGEST = 60


def replacement_amide_name(mol, Chem, name):
    """The amide on the 'a' chain where ``name`` has a shorter parent, or ''."""
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    if ' ' in name or not name.endswith('amide') or not 14 <= mol.GetNumHeavyAtoms() <= 150:
        return ''
    if mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomicNum() == 1
            for a in mol.GetAtoms()):
        return ''
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        from .prefix_only_groups import prefix_only_atoms

        if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - set(prefix_only_atoms(mol)):
            return ''
    rows = _matches(mol, _AMIDE)
    if not rows or any(_matches(mol, query) for query in _SENIOR_GROUPS) or _matches(mol, '[R][CX3;!R](=[OX1])[NX3]'):
        return ''
    if _joined_amides(mol, Chem, [row[0] for row in rows]):
        return ''
    best = None
    for carbon, oxo, nitrogen in rows:
        for path in _chains(mol, carbon, nitrogen):
            if _units(mol, path) < 4:
                continue
            key = _chain_rank(mol, path)
            if best is None or key < best[0]:
                best = key, []
            if key == best[0]:
                best[1].append((path, oxo, nitrogen))
    if best is None or len(best[1]) > 12:
        return ''
    found = [row for path, oxo, nitrogen in best[1] for row in _written(mol, Chem, path, oxo, nitrogen)]
    return normalize_enclosing_marks(min(found)[1]) if found else ''


def _joined_amides(mol, Chem, carbons):
    """Whether one carbon chain or its ends could carry two amide suffixes."""
    for k, a in enumerate(carbons):
        for b in carbons[k + 1:]:
            path = Chem.GetShortestPath(mol, a, b)
            if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing() for i in path):
                return True
    return False


def _chains(mol, carbon, nitrogen):
    """The chains from the amide carbon atom to every other carbon atom that ends one."""
    start = next((n for n in mol.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() == 6), None)
    if start is None or start.IsInRing():
        return
    stack = [(carbon, start.GetIdx())]
    while stack:
        path = stack.pop()
        onward = [n.GetIdx() for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                  if n.GetIdx() not in path and not n.IsInRing() and n.GetDegree() + n.GetTotalNumHs() > 1
                  and n.GetTotalValence() == _CHAIN.get(n.GetAtomicNum())
                  and mol.GetBondBetweenAtoms(path[-1], n.GetIdx()).GetBondTypeAsDouble() in (1, 2)
                  and not (n.GetAtomicNum() != 6 and n.GetDegree() == 1)]
        if mol.GetAtomWithIdx(path[-1]).GetAtomicNum() == 6 and not onward:
            yield path
        elif mol.GetAtomWithIdx(path[-1]).GetAtomicNum() == 6 and any(
                mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in onward):
            yield path                      # the hetero branch may end without a carbon atom
        if len(path) < _LONGEST:
            stack.extend((*path, i) for i in onward)


def _written(mol, Chem, path, oxo, nitrogen):
    """[(key, name)] of the chain in both directions."""
    from .component_mapping import MappedComponent, decorate_component, mapped_general_branch
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import stereo_numbering
    from .ring_units import join_replacements

    size, inside = len(path), {*path, oxo, nitrogen}
    if size not in ROOTS:
        return
    owned, prefixes = set(inside), []
    for host in (*path, nitrogen):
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
    if owned != set(range(mol.GetNumAtoms())):
        return
    for order in (path, path[::-1]):
        place = {i: k for k, i in enumerate(order, 1)}
        groups = {}
        for i in order:
            number = mol.GetAtomWithIdx(i).GetAtomicNum()
            if number != 6:
                groups.setdefault(number, []).append((place[i], str(place[i]), ''))
        double = [k for k, (a, b) in enumerate(zip(order, order[1:]), 1)
                  if mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() == 2]
        stem = ROOTS[size] + ('an' if not double else ('a' if len(double) > 1 else '') + f"-{','.join(map(str, double))}-"
                              + (MULT[len(double)] if len(double) > 1 else '') + 'en')
        mapping = tuple((i, str(place[i])) for i in order)
        text = decorate_component(mol, Chem, MappedComponent(
            f'{join_replacements(groups)}{stem}-{place[path[0]]}-amide', (*mapping, (nitrogen, 'N')),
            frozenset((*path, nitrogen)),
            tuple((str(place[host]) if host in place else 'N', text) for host, text in prefixes),
            frozenset(range(mol.GetNumAtoms())) - {*path, nitrogen}, systematic_parent=True))
        if not text:
            return
        cited = sorted((prefix_alphabetization_key(text), text, place.get(host, 0)) for host, text in prefixes)
        yield ((sorted(row[0] for rows in groups.values() for row in rows),
                [sorted(row[0] for row in groups.get(z, ())) for z in _SENIOR], place[path[0]], double,
                -len(prefixes), sorted(place.get(host, 0) for host, _ in prefixes), [row[2] for row in cited],
                stereo_numbering(mol, dict(mapping))), text)
