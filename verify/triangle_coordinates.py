"""Triangle-side bundles, translations and generic vertex perturbations."""

from fractions import Fraction as F
from itertools import combinations
import random
from arrangement import cross, hull, line, meet

LEFT = ((0, 1), (0, 6), (5, 10), (9, 10))
RIGHT = ((0, 6), (9, 10), (0, 1), (5, 10))


def construct():
    size = 1000
    a, b, c = (-size, -size), (-size, size), (size, 0)
    family = {}
    for name, u, v, normal in [
        ("A", a, b, (1, 0)),
        ("B", a, c, (0, 1)),
        ("C", b, c, (0, 1)),
    ]:
        for i, (left, right) in enumerate(zip(LEFT, RIGHT)):
            points = []
            for t, widths in ((F(-1, 50), left), (F(51, 50), right)):
                for w in widths:
                    xy = [(1 - t) * x + t * y + w * d for x, y, d in zip(u, v, normal)]
                    assert all(z.denominator == 1 for z in xy)
                    points.append(tuple(map(int, xy)))
            family[f"{name}{i}"] = hull(points)
    return family


def general_position(splits):
    family = {s: [(x, y - 50) for x, y in q] for s, q in construct().items()}
    for i, s in enumerate(("A0", "A2", "B0", "B2")[:splits]):
        family[f"D{i}"] = family[s]
    rng = random.Random(3941)
    for _ in range(200):
        polys = {
            s: hull(
                [
                    (
                        100000 * x + rng.randint(-100, 100),
                        100000 * y + rng.randint(-100, 100),
                    )
                    for x, y in q
                ]
            )
            for s, q in family.items()
        }
        vertices = [v for q in polys.values() for v in q]
        if len(vertices) != 4 * len(polys) or any(
            not cross(*t) for t in combinations(vertices, 3)
        ):
            continue
        edges = [line(u, v) for q in polys.values() for u, v in zip(q, q[1:] + q[:1])]
        pts = [meet(*e) for e in combinations(edges, 2)]
        if None not in pts and len(set(pts)) == len(pts):
            return polys
    raise RuntimeError("genericity checks failed")
