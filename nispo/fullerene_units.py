"""The C60 fullerene cage, alone or fused to one monocycle, as a ring unit (P-27, Fu-8).

The cage keeps its systematic numbering. A monocycle on a cage bond is cited
as a fusion prefix with its own primed locants; its bond gets the lowest
locants that the 120 numberings of the cage allow.
"""

from __future__ import annotations

_CAGE = '(C60-Ih)[5,6]fullerene'


def _cage_atoms(core):
    """The cage and the atoms of the single chain outside it, or None."""
    near = {i: set() for i in core.atoms}
    for a, b in core.edges:
        near[a].add(b)
        near[b].add(a)
    outer = {i for i in core.atoms if len(near[i]) == 2}
    cage = set(core.atoms) - outer
    if len(cage) != 60 or any(core.numbers[i] != 6 for i in cage):
        return None
    if not outer:
        return cage, (), near
    ends = [i for i in sorted(outer) if near[i] & cage]
    chain = [ends[0]]
    while following := (near[chain[-1]] & outer) - set(chain):
        chain.append(min(following))
    if len(chain) != len(outer):
        return None
    heads = (near[chain[0]] & cage, near[chain[-1]] & cage)
    if len(chain) == 1:
        path = [min(heads[0]), chain[0], max(heads[0])]
    else:
        path = [*heads[0], *chain, *heads[1]]
    if len(path) != len(chain) + 2 or path[-1] not in near[path[0]] or len(path) > 10:
        return None
    return cage, tuple(path), near


def _cage_numberings(cage, core):
    from rdkit import Chem

    from .fullerenes import _reference

    order = sorted(cage)
    place = {i: k for k, i in enumerate(order)}
    graph = Chem.RWMol()
    for _ in order:
        graph.AddAtom(Chem.Atom(6))
    for a, b in core.edges:
        if a in place and b in place:
            graph.AddBond(place[a], place[b], Chem.BondType.SINGLE)
    if graph.GetNumBonds() != 90:
        return ()
    rows = graph.GetMol().GetSubstructMatches(Chem.Mol(_reference(Chem)), uniquify=False, maxMatches=121)
    return tuple({order[k]: n + 1 for n, k in enumerate(row)} for row in rows)


def fullerene_unit(core):
    """A mancude `Unit` of a C60 cage with at most one fused monocycle, or None."""
    from .fusion_names import Component, heteromonocycle
    from .constants import ROOTS
    from .ring_units import Unit, nonstandard

    if not 60 <= len(core.atoms) <= 68 or nonstandard(core):
        return None
    found = _cage_atoms(core)
    if found is None:
        return None
    cage, path, _ = found
    cages = _cage_numberings(cage, core)
    if not cages:
        return None
    rings = len(core.edges) - len(core.atoms) + 1
    if not path:
        return Unit(_CAGE, True, tuple(tuple((i, str(n)) for i, n in row.items()) for row in cages),
                    False, 'fused', rings)
    low = min(tuple(sorted((row[path[0]], row[path[-1]]))) for row in cages)
    cages = [row for row in cages if tuple(sorted((row[path[0]], row[path[-1]]))) == low]
    if all(core.numbers[i] == 6 for i in path):
        size = len(path)
        prefix = 'benzo' if size == 6 else 'cyclo' + ROOTS[size] + 'a'
        # The fusion atoms of a carbocycle are 1 and 2 and are not cited.
        turned = path[-1:] + path[:-1]
        back = path[:1] + path[:0:-1]
        own = [{i: k + 1 for k, i in enumerate(row)} for row in (turned, back)]
        cited = False
    else:
        named = heteromonocycle(tuple((i, core.numbers[i]) for i in path))
        if named is None:
            return None
        prefix = Component(named[0], (), ()).prefix
        own = [{i: int(loc) for i, loc in row} for row in named[1]]
        cited = True
    if cited:
        first = min(sorted((row[path[0]], row[path[-1]])) for row in own)
        own = [row for row in own if sorted((row[path[0]], row[path[-1]])) == first]
    rows = []
    for row in cages:
        for ring in own:
            pairs = sorted((ring[i], row[i]) for i in (path[0], path[-1]))
            text = ','.join(str(n) for _, n in pairs)
            located = {i: str(n) for i, n in row.items()}
            located.update((i, f"{n}'") for i, n in ring.items() if i not in cage)
            if cited:
                key = ([n for _, n in pairs], [n for n, _ in pairs])
                text = ','.join(f"{n}'" for n, _ in pairs) + ':' + text
            else:
                key = ([n for _, n in pairs],)
            rows.append((key, f'{prefix}[{text}]{_CAGE}', tuple(sorted(located.items()))))
    best = min(key for key, _, _ in rows)
    names = {name for key, name, _ in rows if key == best}
    return Unit(names.pop(), True, tuple(dict.fromkeys(row for key, _, row in rows if key == best)), False, 'fused', rings)
