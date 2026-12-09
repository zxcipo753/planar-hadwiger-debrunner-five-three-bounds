"""Construct tangent-intersection vertices and recover the two rational roots."""

from fractions import Fraction as Q
from math import isqrt
from arrangement import hull


def rounded_vertices(raw):
    den = 10**10
    used = set()
    family = {}

    def fresh(i):
        while i in used:
            i += 1
        used.add(i)
        return i

    for name, poly in raw.items():
        cx, cy = [Q(sum(p[j] for p in poly), len(poly)) for j in (0, 1)]
        points = []
        for x, y in poly:
            x = x + (x - cx) / 10**5
            y = y + (y - cy) / 10**5 - 100
            delta = den**2 * (x * x - y)
            root = isqrt(delta.numerator // delta.denominator)
            mid = (den * x).__floor__()
            a, b = fresh(mid - root), fresh(mid + root)
            points.append((den * (a + b), 2 * a * b))
        family[name] = hull(points)
    assert len(used) == 2 * sum(map(len, family.values()))
    # At each integer vertex recover the two exact integer root parameters.
    recovered = set()
    for poly in family.values():
        for x, y in poly:
            assert x % den == 0 and y % 2 == 0
            s = x // den
            d = s * s - 2 * y
            v = isqrt(d)
            assert v * v == d and (s - v) % 2 == 0
            recovered.update(((s - v) // 2, (s + v) // 2))
    assert used == recovered
    assert len(used) == 184
    return family


def construct(raw):
    """Separate the edge directions while keeping every vertex a tangent crossing."""
    old_den = 10**10
    multiplier = 10**10
    den = old_den * multiplier
    used = set()
    family = {}
    for label, quad in rounded_vertices(raw).items():
        vertices = []
        for x, y in quad:
            total = x // old_den
            diff = isqrt(total * total - 2 * y)
            roots = ((total - diff) // 2, (total + diff) // 2)
            a, b = [
                multiplier * t + (len(used) + j + 1) ** 3 for j, t in enumerate(roots)
            ]
            used.update((a, b))
            vertices.append((den * (a + b), 2 * a * b))
        family[label] = hull(vertices)
    assert len(used) == 184
    recovered = set()
    for poly in family.values():
        for x, y in poly:
            assert x % den == 0
            total = x // den
            diff = isqrt(total * total - 2 * y)
            assert diff * diff == total * total - 2 * y and (total - diff) % 2 == 0
            recovered.update(((total - diff) // 2, (total + diff) // 2))
    assert recovered == used
    return family
