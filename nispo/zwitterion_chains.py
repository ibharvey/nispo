"""P-74.1.2: a carbocation and an anionic group on one carbon chain, as in ...-6-ylium-3-olate.

The senior chain is the longest one that bears the anionic groups (P-44.1.1,
P-44.3.2). Where it holds the cationic carbon atom, too, both are suffixes of
one parent; ionic centres on the skeleton have the low locants.
"""
from __future__ import annotations

from .constants import MULT, ROOTS
from .replacement_chain_writer import multiple_bonds, stem

_SUFFIX = {8: 'olate', 16: 'thiolate'}


def zwitterion_chain_name(mol, Chem):
    """The name of the zwitterion on one chain, or ''."""
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    cation = [a for a in charged if a.GetFormalCharge() == 1 and a.GetAtomicNum() == 6]
    if len(cation) != 1 or cation[0].IsInRing() or cation[0].GetTotalValence() != 3:
        return ''
    if mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        return ''
    from .prefix_only_groups import prefix_only_atoms

    anions = [a for a in charged if a.GetFormalCharge() < 0 and a.GetIdx() not in prefix_only_atoms(mol)]
    if len(anions) not in (1, 2) or len({a.GetAtomicNum() for a in anions}) != 1 or anions[0].GetAtomicNum() not in (
            _SUFFIX) or {a.GetIdx() for a in charged} - {a.GetIdx() for a in anions} - set(prefix_only_atoms(mol)) != {
                cation[0].GetIdx()}:
        return ''
    hosts, oxos = [], []
    for atom in anions:
        host = atom.GetNeighbors()[0]
        oxo = [b.GetOtherAtom(host).GetIdx() for b in host.GetBonds() if b.GetBondTypeAsDouble() == 2
               and b.GetOtherAtom(host).GetAtomicNum() != 6]
        if atom.GetDegree() != 1 or host.GetAtomicNum() != 6 or host.IsInRing() or oxo and (
                atom.GetAtomicNum() != 8 or mol.GetAtomWithIdx(oxo[0]).GetAtomicNum() != 8
                or [n.GetAtomicNum() for n in host.GetNeighbors()].count(6) != 1):
            return ''
        hosts.append(host.GetIdx())
        oxos += oxo
    if oxos and len(oxos) != len(hosts):
        return ''                   # a carboxylate group is senior to the olate group
    chains = [path for path in _carbon_chains(mol, hosts[0]) if set(hosts) <= set(path)]
    ranks = [_rank(mol, path) for path in chains]
    longest = max(map(len, chains), default=0)
    wanted = min((rank for rank, path in zip(ranks, chains) if cation[0].GetIdx() in path), default=None)
    if wanted is None or -wanted[0] != longest or len(set(hosts)) != len(hosts):
        return ''
    best = {min(path, path[::-1]) for rank, path in zip(ranks, chains) if rank == wanted and cation[0].GetIdx() in path}
    if len(best) > 12:
        return ''
    rows = [row for path in sorted(best) for row in _written(
        mol, Chem, path, cation[0].GetIdx(), hosts, [a.GetIdx() for a in anions], oxos)]
    from .prefix_presentation import normalize_enclosing_marks

    return normalize_enclosing_marks(min(rows)[1]) if rows else ''


def _rank(mol, path):
    double, triple = multiple_bonds(mol, path)
    return -len(path), -len(double) - len(triple), -len(double)


def _carbon_chains(mol, root):
    """The carbon chains with ``root`` in them that end where the carbon skeleton does."""
    def onward(path):
        return [n.GetIdx() for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                if n.GetAtomicNum() == 6 and n.GetIdx() not in path and not n.IsInRing()
                and not any(b.GetBondTypeAsDouble() == 3 and b.GetOtherAtom(n).GetAtomicNum() == 7 for b in n.GetBonds())]

    arms, stack = [], [(root, i) for i in onward((root,))]
    while stack:
        path = stack.pop()
        beyond = onward(path)
        stack.extend((*path, i) for i in beyond)
        if not beyond:
            arms.append(path)
    arms.append((root,))
    for k, one in enumerate(arms):
        for two in arms[k + 1:]:
            if two == (root,) or one[1] != two[1]:
                yield (*one[:0:-1], *two)


def _written(mol, Chem, path, cation, hosts, anions, oxos):
    from .component_mapping import MappedComponent, decorate_component, mapped_general_branch
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import stereo_numbering

    if len(path) not in ROOTS:
        return
    inside = {*path, *anions, *oxos}
    owned, prefixes, branches = set(inside), [], []
    for host in path:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            root = neighbor.GetIdx()
            if root in inside:
                continue
            if neighbor.GetAtomicNum() == 8 and neighbor.GetDegree() == 1 and mol.GetBondBetweenAtoms(
                    host, root).GetBondTypeAsDouble() == 2:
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
    word = (MULT[len(anions)] if len(anions) > 1 else '') + (
        'oate' if oxos else _SUFFIX[mol.GetAtomWithIdx(anions[0]).GetAtomicNum()])
    for order in (path, path[::-1]):
        place = {i: k for k, i in enumerate(order, 1)}
        double, triple = multiple_bonds(mol, order)
        sites = sorted(place[i] for i in hosts)
        text = decorate_component(mol, Chem, MappedComponent(
            f"{stem(len(path), double, triple)}-{place[cation]}-ylium-{','.join(map(str, sites))}-{word}",
            tuple((i, str(place[i])) for i in order), frozenset(path),
            tuple((str(place[host]), text) for host, text in prefixes),
            frozenset(range(mol.GetNumAtoms())) - set(path), systematic_parent=True,
            prefix_branch_ownership=tuple(branches)))
        if not text:
            return
        cited = sorted((prefix_alphabetization_key(text), text, place[host]) for host, text in prefixes)
        yield (place[cation], sites, sorted(double + triple), double, -len(prefixes),
               sorted(place[host] for host, _ in prefixes), [row[2] for row in cited],
               stereo_numbering(mol, {i: str(k) for i, k in place.items()})), text
