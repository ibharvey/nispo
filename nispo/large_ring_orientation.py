"""P-25.3.2.3 for four or more rings of which some have more than six members.

P-25.3.2.3.1 permits several shapes for such rings, and shows none beyond nine members, so their
outline is open. The rules still fix much of the drawing: a horizontal row passes through opposite
bonds, its axis divides every ring in it into two approximate halves, and the other rings follow round
each ring in the order of its bonds. This module places the rings with the large ones as regular
polygons and treats everything that another outline could change as a choice. Each combination of
choices is one reading; the caller accepts a numbering only when all readings lead to it.
"""
from __future__ import annotations

from collections import Counter
from itertools import product
from math import cos, hypot, pi, sin

_LARGEST_GRID = 6    # rings that a drawing on a grid leaves in one shape
_MAX_READINGS = 4096
_NEAR, _FAR = 0.4, 1.2  # a grid of small rings is exact to _NEAR, places beyond a large ring to _FAR
_EITHER = None


def reading_groups(rim, edges, faces):
    """Groups of clockwise starting orders, one for each reading, or () outside the scope.

    Every two rings share one bond at most, no atom is in three rings, and at least one ring is large.
    """
    large = frozenset(k for k, face in enumerate(faces) if len(face) > _LARGEST_GRID)
    owners = Counter(i for face in faces for i in face)
    if not large or len(faces) < 4 or max(owners.values()) > 2 or len(rim) != len(owners):
        return ()
    system = _Rings(rim, edges, faces, large)
    if any(len(row) != len(set(row)) for row in system.near.values()):
        return ()
    groups = set()
    rows = system.rows()
    longest = max(map(len, rows))
    if longest < 2:
        return ()
    found = [system.outcomes(row) for row in rows if len(row) == longest]
    count = 1
    for options in found:
        count *= len(options)
    if not 0 < count <= _MAX_READINGS:
        return ()
    for choice in product(*found):
        best = max(score for score, _ in choice)
        groups.add(frozenset().union(*(orders for score, orders in choice if score == best)))
    return tuple(tuple(sorted(group)) for group in sorted(groups, key=sorted))


class _Rings:
    def __init__(self, rim, edges, faces, large):
        self.rim, self.faces, self.large = rim, faces, large
        bonds = set(map(frozenset, edges))
        near = {}
        for a, b in edges:
            near.setdefault(a, set()).add(b)
            near.setdefault(b, set()).add(a)
        self.cycles = []
        for face in faces:
            path = [min(face)]
            while len(path) < len(face):
                path.append(min(i for i in near[path[-1]] & face if i not in path))
            self.cycles.append(tuple(path))
        self.near = {k: [j for j, other in enumerate(faces) if j != k and face & other in bonds]
                     for k, face in enumerate(faces)}
        self.fused = {i for i in rim if sum(i in face for face in faces) > 1}

    def _sides(self, k, one, two):
        """The atoms of ring k in order from its bond to ``one``, split at the bond to ``two``."""
        cycle, first, last = self.cycles[k], self.faces[k] & self.faces[one], self.faces[k] & self.faces[two]
        start = next(p for p in range(len(cycle)) if cycle[p - 1] in first and cycle[p] in first)
        order = cycle[start:] + cycle[:start]
        cut = next(p for p in range(len(order)) if order[p] in last)
        return order, cut - 1, len(order) - cut - 3

    def _opposite(self, k, one, two):
        """Whether both bonds of ring k can be vertical: an odd ring has one atom more on one side."""
        _, a, b = self._sides(k, one, two)
        return abs(a - b) <= 1

    def rows(self):
        """Every path of rings through opposite bonds, each in one direction."""
        found = []

        def grow(path):
            longer = [j for j in self.near[path[-1]] if j not in path and (
                len(path) < 2 or self._opposite(path[-1], path[-2], j))]
            for j in longer:
                grow((*path, j))
            if path[0] <= path[-1]:
                found.append(path)
        for k in range(len(self.faces)):
            grow((k,))
        return found

    def _place(self, row):
        """Coordinates of the atoms with the row on the x axis and its middle at the origin."""
        place, x = {}, 0.0
        centers, borders = {}, []
        for p, k in enumerate(row):
            size = len(self.faces[k])
            radius = 0.5 / sin(pi / size)
            width = radius * cos(pi / size)
            if len(row) == p + 1 or p == 0:
                other = row[p - 1] if p else row[1]
                order, _, _ = self._sides(k, other, other)
                # The first atom of the order follows the last over the common bond.
                angles = [pi + pi / size - 2 * pi * (m + 1) / size for m in range(size)]
                if not p:
                    angles = [pi - angle for angle in angles]
            else:
                order, a, b = self._sides(k, row[p - 1], row[p + 1])
                turn, size_a = 2 * pi / size, pi - 2 * pi / size
                angles = [pi - turn / 2 - size_a * m / (a + 1) for m in range(a + 2)]
                angles += [-turn / 2 - size_a * m / (b + 1) for m in range(b + 2)]
            points = [(radius * cos(t), radius * sin(t)) for t in angles]
            if p and place[order[0]][1] * points[0][1] < 0:
                points = [(u, -v) for u, v in points]
            x += width if p else 0.0
            centers[k] = (x, 0.0)
            for atom, (u, v) in zip(order, points):
                place.setdefault(atom, (x + u, v))
            x += width
            borders.append(x)
        middle = (centers[row[len(row) // 2]][0] if len(row) % 2 else borders[len(row) // 2 - 1])
        queue, beyond = list(row), {k: False for k in row}
        for k in queue:
            for j in self.near[k]:
                if j in centers:
                    continue
                a, b = self.faces[k] & self.faces[j]
                (ax, ay), (bx, by) = place[a], place[b]
                mx, my = (ax + bx) / 2, (ay + by) / 2
                size, length = len(self.faces[j]), hypot(ax - bx, ay - by) or 1.0
                radius = 0.5 / sin(pi / size)
                ux, uy = (by - ay) / length, (ax - bx) / length
                if (mx - centers[k][0]) * ux + (my - centers[k][1]) * uy < 0:
                    ux, uy = -ux, -uy
                height = radius * cos(pi / size)
                cx, cy = mx + ux * height, my + uy * height
                centers[j], beyond[j] = (cx, cy), beyond[k] or k in self.large
                order = self.cycles[j]
                start = next(p for p in range(size) if {order[p - 1], order[p]} == {a, b})
                order = order[start:] + order[:start]
                # Atoms stand clockwise or not, so that the common bond stays in its place.
                px, py = place[order[0]]
                qx, qy = place[order[-1]]
                sign = 1 if (qx - cx) * (py - cy) - (qy - cy) * (px - cx) > 0 else -1
                for m, atom in enumerate(order):
                    t = sign * 2 * pi * m / size
                    dx, dy = px - cx, py - cy
                    place.setdefault(atom, (cx + dx * cos(t) - dy * sin(t), cy + dx * sin(t) + dy * cos(t)))
                queue.append(j)
        return ({i: (u - middle, v) for i, (u, v) in place.items()},
                {k: (u - middle, v) for k, (u, v) in centers.items()}, beyond)

    def outcomes(self, row):
        """The scores and starting orders that the drawings of one row can give (P-25.3.2.3.3 (b-d))."""
        place, centers, beyond = self._place(row)
        others = [k for k in range(len(self.faces)) if k not in row]
        choices = []
        for k in others:
            x, y = centers[k]
            slack = _FAR if beyond[k] else _NEAR
            across, up = _signs(x, slack), _signs(y, slack)
            beside = [j for j in row if j in self.large and k in self.near[j]]
            if k in self.large:
                radius = 0.5 / sin(pi / len(self.faces[k]))
                across, up = _signs(x, radius), _signs(y, radius, away=False)
            elif beside:
                large, = beside
                radius = 0.5 / sin(pi / len(self.faces[large]))
                up = _signs(y, max(slack, 0.3 * radius))
                if abs(centers[large][0]) > _NEAR:
                    # The large ring lies on one side of the middle, and so does a ring on it. Only
                    # next to the common bond could a ring stand over the middle.
                    side = 1 if centers[large][0] > 0 else -1
                    clear = x * side > _NEAR or len(row) > 2 or self._next_to_row(k, row, large) > 0
                    across = (side,) if clear else (side, 0)
                else:
                    across = _signs(x, max(slack, 0.3 * radius))
            choices.append(tuple(product(across, up)))
        total = 1
        for options in choices:
            total *= len(options)
        if total > _MAX_READINGS:
            return ()
        clockwise = self._clockwise(place)
        starts = {}
        found = set()
        for flips in product((1, -1), repeat=2):
            starts[flips] = self._start_orders(centers, beyond, place, clockwise, flips)
        for signs in product(*choices):
            ranked = {}
            for flips in starts:
                fx, fy = flips
                right = left = above = 0.0
                for sx, sy in signs:
                    east, north = _part(fx, sx), _part(fy, sy)
                    right += east * north
                    left += (1 - east) * (1 - north)
                    above += north
                ranked.setdefault((right, -left, above), []).append(flips)
            best = max(ranked)
            for chosen in product(*(starts[flips] for flips in ranked[best])):
                found.add((best, frozenset().union(*chosen)))
        return tuple(sorted(found, key=lambda row: (row[0], sorted(row[1])))) if len(found) <= _MAX_READINGS else ()

    def _next_to_row(self, k, row, large):
        beside = next(j for j in row if j in self.near[large])
        return min(self._sides(large, beside, k)[1:])

    def _clockwise(self, place):
        area = sum(place[self.rim[p - 1]][0] * place[i][1] - place[i][0] * place[self.rim[p - 1]][1]
                   for p, i in enumerate(self.rim))
        return self.rim if area < 0 else self.rim[::-1]

    def _start_orders(self, centers, beyond, place, clockwise, flips):
        """Sets of orders from the ring that is uppermost and farthest to the right (P-25.3.3.1.1)."""
        fx, fy = flips
        order = clockwise if fx * fy > 0 else clockwise[::-1]
        height = {k: fy * y for k, (_, y) in centers.items()}
        first = max(centers, key=lambda k: (round(height[k], 3), fx * centers[k][0]))
        rings = {first}
        for k in centers:
            slack = _FAR if beyond[k] or beyond[first] or self.large & {k, first} else _NEAR
            if abs(height[k] - height[first]) > slack:
                continue
            if abs(height[k] - height[first]) < 1e-3 and not (beyond[k] or beyond[first]):
                continue  # At one height the ring farthest to the right is chosen.
            rings.add(k)
        found = set()
        for ring in rings:
            for p, atom in enumerate(order):
                if atom in self.faces[ring] and atom not in self.fused and order[p - 1] in self.fused:
                    found.add(frozenset({order[p:] + order[:p]}))
        return tuple(sorted(found, key=sorted))


def _signs(value, slack, away=True):
    """The sides of an axis on which a ring may lie: 1, -1, 0 for a ring that the axis divides, or _EITHER.

    Where another outline can bring a ring to the other side, the plain outline and its mirror image
    are still there: such a ring lies on the better side in every direction of the row.
    """
    side = 1 if value > 0 else -1
    if abs(value) >= slack:
        return (side,)
    free = (_EITHER,) if away and slack > _NEAR else ()
    return (0, *free) if abs(value) < 1e-6 else (side, 0, *free)


def _part(flip, sign):
    """The part of a ring right of, or above, the middle."""
    return 1 if sign is _EITHER else (1 + flip * sign) / 2
