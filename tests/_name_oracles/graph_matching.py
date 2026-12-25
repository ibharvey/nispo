"""A small exact matching search shared by the name oracles."""


def perfect_matching(vertices, pairs):
    """Pairs that cover every vertex once, or None."""
    near = {i: set() for i in vertices}
    for pair in pairs:
        one, two = pair
        near[one].add(two)
        near[two].add(one)

    def search(rest):
        if not rest:
            return []
        atom = min(rest, key=lambda i: (len(near[i] & rest), i))
        for other in sorted(near[atom] & rest):
            found = search(rest - {atom, other})
            if found is not None:
                return [(atom, other), *found]
        return None

    return search(frozenset(vertices))
