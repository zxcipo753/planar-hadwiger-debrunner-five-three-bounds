"""Exact half-plane checks on a parabolic heptagon and its enlarged ears."""

from fractions import Fraction as F
from itertools import combinations
from arrangement import hull, line
from clipping import clip, nerve


def construct(quads):
    scale = 200 if quads else 1
    vertices = [(scale * i, scale * i * i) for i in range(7)]
    family = {}
    for i in range(7):
        p, q, r = [vertices[(i + j) % 7] for j in range(3)]
        points = [p, q, r]
        if quads:
            points.append(
                (
                    (p[0] + q[0]) // 2 + (q[1] - p[1]) // scale,
                    (p[1] + q[1]) // 2 - (q[0] - p[0]) // scale,
                )
            )
        family[f"T{i}"] = hull(points)
        assert len(family[f"T{i}"]) == 3 + quads
    return vertices, family


def certificate(vertices, family):
    polys = list(family.values())
    hs = [[line(p, q) for p, q in zip(poly, poly[1:] + poly[:1])] for poly in polys]
    faces = nerve(family)[0]
    bad = [
        q
        for q in combinations(range(7), 4)
        if all(sum((f >> j) & 1 for j in q) <= 2 for f in faces)
    ]
    cells = {
        e: {
            (F(x, w), F(y, w))
            for x, y, w in clip([(*p, 1) for p in polys[e[0]]], hs[e[1]])
        }
        for e in combinations(range(7), 2)
    }
    # These four rows place every possible surviving pair cell in a distinct
    # closed sector of the crossing of v0v4 and v2v6.
    fixed = {vertices[i] for i in (0, 1, 3, 5)}
    lines = [line(vertices[i], vertices[j]) for i, j in ((0, 4), (2, 6))]
    rows = [
        ((0, 1, 3, 5), 1),
        ((0, 2, 3, 5), 3),
        ((1, 3, 4, 6), 5),
        ((1, 3, 5, 6), None),
    ]
    signs = []
    for q, probe in rows:
        assert q in bad
        region = set().union(
            *(cells[e] for e in combinations(q, 2) if cells[e] - fixed)
        )
        # The last wedge has no heptagon vertex strictly inside it.
        test = (
            vertices[probe]
            if probe is not None
            else tuple(F(x + y, 2) for x, y in zip(vertices[6], vertices[0]))
        )
        side = [1 if a * test[0] + b * test[1] + c > 0 else -1 for a, b, c in lines]
        assert all(
            s * (a * x + b * y + c) >= 0
            for (a, b, c), s in zip(lines, side)
            for x, y in region
        )
        signs.append(tuple(side))
    assert len(set(signs)) == 4
    return signs
