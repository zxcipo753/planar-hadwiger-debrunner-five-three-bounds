#!/usr/bin/env python3
"""Independent exhaustive integer checks for the 26-vertex affine obstruction."""

from collections import Counter
from itertools import combinations
from math import gcd

n = 26
representatives = [(0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 2, 8)]
triangles = {
    tuple(sorted((u * x + t) % n for x in rep))
    for u in range(n)
    if gcd(u, n) == 1
    for t in range(n)
    for rep in representatives
}


def face(vertices):
    return all(t in triangles for t in combinations(sorted(vertices), 3))


def check():
    unique = Counter()
    histogram = Counter()
    for subset in combinations(range(n), 5):
        good = [t for t in combinations(subset, 3) if t in triangles]
        histogram[len(good)] += 1
        if len(good) == 1:
            unique[good[0]] += 1
    assert (
        len(triangles) == len(unique) == 728
        and histogram[0] == 0
        and histogram[10] == 0
    )
    assert sum(histogram.values()) == 65780
    fours = {s for s in combinations(range(n), 4) if face(s)}
    max3 = triangles - {t for f in fours for t in combinations(f, 3)}
    max2 = {e for e in combinations(range(n), 2)} - {
        e for t in triangles for e in combinations(t, 2)
    }
    assert (len(fours), len(max3), len(max2)) == (260, 156, 13)
    seven = [[(s + j) % n for j in range(4)] for s in range(0, n, 4)]
    assert all(face(f) for f in seven) and set.union(*map(set, seven)) == set(range(n))
    v = [17, 19, 21, 22, 23, 25]
    local = [t for t in combinations(v, 3) if t in triangles]
    assert not any(face(f) for f in combinations(v, 4))
    edges = list(combinations(v, 2))
    basis = {}
    for t in local:
        boundary = sum(1 << edges.index(e) for e in combinations(t, 2))
        while boundary and boundary.bit_length() in basis:
            boundary ^= basis[boundary.bit_length()]
        if boundary:
            basis[boundary.bit_length()] = boundary
    assert (len(local), len(basis)) == (10, 9)

    covers = {
        1: [
            [13, 19, 21, 22],
            [8, 14, 16, 17],
            [4, 6, 12],
            [5, 10, 15, 20],
            [7, 11, 23],
        ],
        2: [[6, 9, 12, 15], [13, 16, 19, 22], [5, 10, 17, 21], [7, 11, 18, 23]],
    }
    for d in (1, 2, 13):
        link = {
            x
            for x in range(n)
            if x not in (0, d) and tuple(sorted((0, d, x))) in triangles
        }
        if d == 13:
            assert not link
        else:
            star = link | {0, d}
            assert all(face(f) for f in covers[d])
            assert set.union(star, *map(set, covers[d])) == set(range(n))
    return dict(
        labels=n,
        triangles=len(triangles),
        quintets=sum(histogram.values()),
        maximal_face_counts=[len(max2), len(max3), len(fours)],
        face_cover=7,
        induced_triangles=len(local),
        induced_boundary_rank=len(basis),
        completion_covers={str(d): 1 + len(rest) for d, rest in covers.items()},
    )
