"""Certify dihedrally invariant nerves by reconstructing geometric premise clauses."""

from arrangement import pop
from functools import lru_cache
from itertools import combinations


def mask(vertices):
    return sum(1 << v for v in vertices)


class DihedralPremises:
    def __init__(self, n):
        self.n = n
        self.full = (1 << n) - 1
        self.triangle = {}
        index = 0
        for t in combinations(range(n), 3):
            if t not in self.triangle:
                index += 1
                for a in (-1, 1):
                    for s in range(n):
                        image = tuple(sorted((a * v + s) % n for v in t))
                        self.triangle[image] = index
        self.distances = range(1, n // 2 + 1)
        self.link = {}
        self.owner = {}
        last = max(self.triangle.values())
        for d in self.distances:
            by_orbit = {}
            for x in range(n):
                if x in (0, d):
                    continue
                t = self.triangle[tuple(sorted((0, d, x)))]
                by_orbit[t] = by_orbit.get(t, 0) | (1 << x)
            self.link[d] = by_orbit
            for t in sorted(by_orbit):
                last += 1
                self.owner[t, d] = last
        self.first = {}
        for d in self.distances:
            if n % d == 0:
                last += 1
                self.first[d] = last
        self.order = {}
        for d, e in combinations(self.distances, 2):
            last += 1
            self.order[d, e] = last
            self.order[e, d] = -last
        self.nvars = last

    @lru_cache(None)
    def triangles_of(self, f):
        vertices = [v for v in range(self.n) if f >> v & 1]
        return frozenset(self.triangle[t] for t in combinations(vertices, 3))

    @lru_cache(None)
    def images(self, f):
        vs = [v for v in range(self.n) if f >> v & 1]
        return {
            mask((a * v + s) % self.n for v in vs)
            for a in (-1, 1)
            for s in range(self.n)
        }

    def check_cover(self, blocks):
        assert 1 <= len(blocks) <= 6
        covered = 0
        for f in blocks:
            assert 0 < f <= self.full and pop(f) != 2
            covered |= f
        r = pop(self.full ^ covered)
        # Regular disjointness on n>6 has no disjoint triple. A (5,3) triple
        # removes three labels. The sixteen-label theorem supplies the last entry.
        costs = (0, 1, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5, 6, 6, 6, 6)
        assert r < len(costs) and len(blocks) + costs[r] <= 6

    def clause(self, rule):
        kind, *args = rule
        if kind == "five":
            (q,) = args
            assert len(q) == len(set(q)) == 5 and all(0 <= v < self.n for v in q)
            return self.triangles_of(mask(q))
        if kind == "choose":
            (t,) = args
            return [-t] + [
                self.owner[t, d] for d in self.distances if t in self.link[d]
            ]
        if kind == "cover":
            (blocks,) = args
            self.check_cover(blocks)
            return [-t for t in set().union(*(self.triangles_of(f) for f in blocks))]
        if kind in ("owner_cover", "owner_face"):
            d, chosen, witness = args
            star = 1 | (1 << d)
            for t in chosen:
                star |= self.link[d][t]
            literals = [-self.owner[t, d] for t in chosen]
            if kind == "owner_face":
                assert witness in self.triangles_of(star)
                literals.append(witness)
            else:
                self.check_cover(witness)
                assert set(witness) <= self.images(star)
            return literals
        if kind == "first_choice":
            return self.first.values()
        if kind == "priority":
            d, t = args
            return [-self.first[d], -t, self.owner[t, d]]
        if kind == "order":
            d, e, f = args
            assert len({d, e, f}) == 3
            return [-self.order[d, e], -self.order[e, f], self.order[d, f]]
        if kind == "before":
            t, d, e = args
            assert t in self.link[e]
            return [-self.owner[t, d], self.order[d, e]]
        raise ValueError("Unknown incidence rule")

    def formula(self, rows):
        return [tuple(sorted(set(self.clause(rule)))) for rule in rows]
