#!/usr/bin/env python3
"""Independent verifier: exact half-plane clipping, Helly, and facet-cover counts."""

import itertools
from arrangement import pop
from math import comb, gcd


def det(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def clip(vertices, edges):
    for a, b, c in edges:
        if not vertices:
            break
        out = []
        prev = vertices[-1]
        old = a * prev[0] + b * prev[1] + c * prev[2]
        for curr in vertices:
            new = a * curr[0] + b * curr[1] + c * curr[2]
            if (old < 0 < new) or (new < 0 < old):
                x, y, w = (old * curr[i] - new * prev[i] for i in range(3))
                scale = gcd(gcd(x, y), w) * (1 if w > 0 else -1)
                out.append((x // scale, y // scale, w // scale))
            if new >= 0:
                out.append(curr)
            old, prev = new, curr
        vertices = list(dict.fromkeys(out))
    return vertices


def nerve(family):
    raw = list(family.values())
    edges = []
    vertices = []
    for poly in raw:
        if len(poly) < 3:
            raise ValueError("degenerate polygon")
        hs = []
        for p, q in zip(poly, poly[1:] + poly[:1]):
            if (
                p == q
                or any(det(p, q, r) < 0 for r in poly)
                or not any(det(p, q, r) > 0 for r in poly)
            ):
                raise ValueError("expected a convex counterclockwise boundary")
            hs.append((p[1] - q[1], q[0] - p[0], p[0] * q[1] - p[1] * q[0]))
        edges.append(hs)
        vertices.append([(*p, 1) for p in poly])
    n = len(raw)
    adj = [0] * n
    thirds = [[0] * n for i in range(n)]
    edges_count = tri_count = 0
    for i, j in itertools.combinations(range(n), 2):
        pair = clip(vertices[i], edges[j])
        if not pair:
            continue
        edges_count += 1
        adj[i] |= 1 << j
        for k in range(j + 1, n):
            if clip(pair, edges[k]):
                thirds[i][j] |= 1 << k
                tri_count += 1
    allfaces = set()

    def extend(face, chosen, options):
        allfaces.add(face)
        while options:
            bit = options & -options
            options -= bit
            j = bit.bit_length() - 1
            candidates = options & adj[j]
            for i in chosen:
                candidates &= thirds[i][j]
            extend(face | bit, chosen + (j,), candidates)

    extend(0, (), (1 << n) - 1)
    full = (1 << n) - 1
    maximal = []
    for f in allfaces:
        left = full ^ f
        while left:
            b = left & -left
            if f | b in allfaces:
                break
            left -= b
        else:
            maximal.append(f)
    return sorted(maximal), adj, thirds, edges_count, tri_count


def cover_count(faces, n, k):
    # Count every unordered k-subset of facets exactly once. Intersect incidence
    # bitsets to count all possible final facets at once, including empty deficits.
    m = len(faces)
    incident = [
        sum(1 << j for j, f in enumerate(faces) if f >> i & 1) for i in range(n)
    ]
    all_indices = (1 << m) - 1
    full = (1 << n) - 1

    def walk(start, depth, left):
        if depth == 1:
            choices = all_indices & ~((1 << start) - 1)
            while choices and left:
                b = left & -left
                choices &= incident[b.bit_length() - 1]
                left -= b
            return pop(choices)
        if not left:
            return comb(m - start, depth)
        return sum(
            walk(j + 1, depth - 1, left & ~faces[j])
            for j in range(start, m - depth + 1)
        )

    return walk(0, k, full)
