#!/usr/bin/env python3
"""Exact nerve and piercing verification for finite families of integer polygons."""

import itertools
from collections import Counter
from functools import lru_cache
from math import gcd

C = itertools.combinations


def cross(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def hull(points):
    points = sorted(set(map(tuple, points)))

    def chain(seq):
        result = []
        for p in seq:
            while len(result) >= 2 and cross(result[-2], result[-1], p) <= 0:
                result.pop()
            result.append(p)
        return result

    poly = chain(points)[:-1] + chain(reversed(points))[:-1]
    if len(poly) < 3:
        raise ValueError("Every input hull must have positive area")
    return poly


def line(p, q):
    return (p[1] - q[1], q[0] - p[0], p[0] * q[1] - p[1] * q[0])


def meet(l, m):
    a, b, c = l
    d, e, f = m
    w = a * e - b * d
    if not w:
        return None
    x, y = b * f - c * e, c * d - a * f
    g = gcd(gcd(x, y), w) * (1 if w > 0 else -1)
    return x // g, y // g, w // g


def fits_segment(p, ends):
    x, y, w = p
    (a, b), (c, d) = ends
    return min(a, c) * w <= x <= max(a, c) * w and min(b, d) * w <= y <= max(b, d) * w


def arrangement(polys):
    edges = set()
    vertices = set()
    boundaries = []
    for poly in polys:
        halfplanes = []
        for p, q in zip(poly, poly[1:] + poly[:1]):
            edges.add(tuple(sorted((p, q))))
            halfplanes.append(line(p, q))
            vertices.add((*p, 1))
        boundaries.append(halfplanes)
    segs = [(e, line(*e)) for e in sorted(edges)]
    for (a, l), (b, m) in C(segs, 2):
        p = meet(l, m)
        if p and fits_segment(p, a) and fits_segment(p, b):
            vertices.add(p)
    masks = {}
    for x, y, w in sorted(vertices):
        bits = sum(
            1 << i
            for i, hs in enumerate(boundaries)
            if all(a * x + b * y + c * w >= 0 for a, b, c in hs)
        )
        if bits:
            masks.setdefault(bits, (x, y, w))
    maximal = []
    for mask in sorted(masks, key=lambda m: (-pop(m), m)):
        if all(mask & sup != mask for sup in maximal):
            maximal.append(mask)
    return {m: masks[m] for m in maximal}


if hasattr(int, "bit_count"):
    pop = int.bit_count
else:

    def pop(mask):
        return bin(mask).count("1")


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def face_counts(n, faces, p):
    tri = set()
    pairs = set()
    for face in faces:
        ids = list(indices(face))
        tri.update(C(ids, 3))
        pairs.update(C(ids, 2))
    histogram = Counter()
    first_bad = None
    for test in C(range(n), p):
        t = sum(triple in tri for triple in C(test, 3))
        histogram[t] += 1
        if not t and first_bad is None:
            first_bad = test
    return len(pairs), len(tri), sorted(histogram.items()), first_bad


def minimum_cover(n, faces):
    by_vertex = [[f for f in faces if (f >> i) & 1] for i in range(n)]

    @lru_cache(maxsize=100000)
    def search(left, k):
        if not left:
            return ()
        if not k:
            return None
        if max(pop(f & left) for f in faces) * k < pop(left):
            return None
        v = min(indices(left), key=lambda i: len(by_vertex[i]))
        for f in sorted(by_vertex[v], key=lambda f: -pop(left & f)):
            tail = search(left & ~f, k - 1)
            if tail is not None:
                return (f,) + tail
        return None

    for k in range(1, n + 1):
        cover = search((1 << n) - 1, k)
        if cover is not None:
            return cover
