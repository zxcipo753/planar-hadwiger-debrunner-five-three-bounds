"""Exact comparisons of coordinates, intersections, covers, and fractional witnesses."""

import json
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path

from arrangement import (
    pop,
    arrangement,
    face_counts,
    cross,
    hull,
    indices,
    line,
    meet,
    minimum_cover,
)
from clipping import clip, cover_count, nerve
from incidence import collapse_to_empty
from pencil_coordinates import INTERVALS, OWNERS, compact, polygons
from tangent_coordinates import construct as tangent_vertices
from triangle_coordinates import construct as triangle_bundles, general_position

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def generic(polys):
    vertices = [p for poly in polys for p in poly]
    assert all(cross(*t) for t in combinations(vertices, 3))
    lines = [line(p, q) for poly in polys for p, q in zip(poly, poly[1:] + poly[:1])]
    intersections = [meet(a, b) for a, b in combinations(lines, 2)]
    assert None not in intersections and len(set(intersections)) == len(intersections)


def count_bad(n, thirds):
    """Partition all quintets by their first four labels and test the possible fifths together."""
    bad = visited = 0
    full = (1 << n) - 1
    for q in combinations(range(n - 1), 4):
        last = q[-1]
        tails = full ^ ((1 << (last + 1)) - 1)
        visited += pop(tails)
        if any(thirds[i][j] & (1 << k) for i, j, k in combinations(q, 3)):
            continue
        for i, j in combinations(q, 2):
            tails &= ~thirds[i][j]
        bad += pop(tails)
    assert visited == comb(n, 5)
    return bad


def fractional(name, fs):
    data = read("fractional")[name]
    d, packing, cover = data["denominator"], data["packing"], data["cover"]
    assert len(packing) == 23 and min(packing) >= 0 and d > 0
    assert all(sum(packing[i] for i in indices(f)) <= d for f in fs)
    assert all(f in fs and w > 0 for f, w in cover)
    assert all(sum(w for f, w in cover if f >> i & 1) >= d for i in range(23))
    value = Q(sum(packing), d)
    assert value == Q(sum(w for _, w in cover), d) == Q(data["optimum"])
    return str(value)


def patterns():
    arrows = {(owner, j) for bundle, owner in OWNERS for j in bundle if owner != j}
    triples = {(0, 1, 2), (3, 4, 5)}
    for row in combinations_with_replacement(range(6), 5):
        assert (
            any(row.count(i) >= 3 for i in row)
            or any(row.count(i) >= 2 and j in row for i, j in arrows)
            or any(set(t) <= set(row) for t in triples)
        )
    distance = lambda y, bounds: max(bounds[0] - y, y - bounds[1], 0)
    gaps = []
    for i, j in combinations(range(6), 2):
        y = Q(0) if (i < 3) == (j < 3) else Q(60, i - j)
        gaps.append(max(distance(y, INTERVALS[i]), distance(y, INTERVALS[j])))
    assert min(gaps) == 2 and Q(1, 2) + Q(1, 25) < 2
    for rich in (True, False):
        width = Q(1, 10**21) if rich else 0
        shifts = [Q(1, 10 ** ((2 if rich else 24) + 3 * t)) for t in range(6)]
        assert all(h / 200 - width > s + width for h, s in zip(shifts, shifts[1:]))
    return comb(10, 5)


def six_examples():
    summary, facet_lists = {}, {}
    for name, expected in (
        ("pairwise", (253, 401, 70)),
        ("bipartite", (241, 421, 51)),
        ("separated", (630, 1632, 156)),
        ("tangents", (253, 401, 70)),
    ):
        family = read(name)
        n = len(family)
        ps = [hull(poly) for poly in family.values()]
        assert all(len(q) == 4 for q in ps)
        faces = arrangement(ps)
        fs, _, thirds, pairs, triples = nerve(family)
        assert sorted(faces) == fs and (pairs, triples, len(fs)) == expected
        assert count_bad(n, thirds) == 0
        groups = [
            sum(1 << i for i, k in enumerate(family) if k.startswith(f"G{g}_"))
            for g in range(6)
        ]
        assert all(g and any(g & f == g for f in fs) for g in groups)
        row = dict(
            labels=n,
            pairs=pairs,
            triples=triples,
            facets=len(fs),
            quintets=comb(n, 5),
            failed_quintets=0,
            piercing_number=6,
        )
        if name in ("pairwise", "bipartite"):
            assert list(family) == [
                f"G{g}_{i}" for g in range(6) for i in range(4) if (g, i) != (4, 3)
            ]
            assert dict(zip(family, ps)) == compact(name == "bipartite")
            missing = {
                tuple(sorted((a, b)))
                for a, b in combinations(range(n), 2)
                if not any((f >> a) & (f >> b) & 1 for f in fs)
            }
            wanted = {
                tuple(sorted((a, b)))
                for a in indices(groups[1])
                for b in indices(groups[4])
            }
            assert missing == (wanted if name == "bipartite" else set())
            assert len(minimum_cover(n, fs)) == 6
            assert count_five_covers(fs, n) == 0
            row["five_facet_covers"] = 0
            row["fractional_piercing"] = fractional(name, fs)
            row["elementary_collapses"] = collapse_to_empty(fs, n)
            assert row["elementary_collapses"] == (200 if name == "pairwise" else 190)
        elif name == "separated":
            assert dict(zip(family, ps)) == polygons(6)[0]
            assert all(pop(g) == 6 for g in groups)
            assert max(sum(pop(g & f) >= 2 for g in groups) for f in fs) == 1
            row["max_groups_hit_twice"] = 1
        else:
            assert dict(zip(family, ps)) == tangent_vertices(read("pairwise"))
            generic(ps)
            assert fs == facet_lists["pairwise"]
            row["distinct_tangents"] = 184
        summary[name] = row
        facet_lists[name] = fs
    return summary, facet_lists


def count_five_covers(faces, n):
    """Choose the first three facets, then count all admissible ordered-index tails of length two."""
    full = (1 << n) - 1
    pair_masks = []
    suffix = [0] * len(faces)
    for i, f in enumerate(faces):
        suffix[i] = len(pair_masks)
        pair_masks.extend(f | g for g in faces[i + 1 :])
    incident = [
        sum(1 << j for j, f in enumerate(pair_masks) if f >> i & 1) for i in range(n)
    ]
    total = 0
    for i, j, k in combinations(range(len(faces) - 2), 3):
        left = full & ~(faces[i] | faces[j] | faces[k])
        choices = ((1 << len(pair_masks)) - 1) ^ ((1 << suffix[k + 1]) - 1)
        while choices and left:
            bit = left & -left
            choices &= incident[bit.bit_length() - 1]
            left ^= bit
        total += pop(choices)
    return total


def quartets():
    out = {}
    inputs = [
        (12, read("quartets12"), 0, True, 3),
        (16, read("quartets16"), 4, True, 3),
        (
            16,
            {
                label: [(x, y - 600) for x, y in poly]
                for label, poly in read("bridges16").items()
            },
            0,
            True,
            4,
        ),
    ]
    for k in (1, 2, 3):
        inputs.append((12 + k, general_position(k), k, True, 3))
    base = triangle_bundles()
    shifted = {key: [(x, y - 50) for x, y in poly] for key, poly in base.items()}
    assert shifted == {k: hull(p) for k, p in read("quartets12").items()}
    for n, fam, splits, distinct, tau in inputs:
        names = list(fam)
        ps = [hull(poly) for poly in fam.values()]
        fs, _, thirds, ne, nt = nerve(fam)
        assert (
            len(names) == n
            and sorted(arrangement(ps)) == fs
            and count_bad(n, thirds) == 0
        )
        assert len(minimum_cover(n, fs)) == tau
        pairs, triples, hist, bad = face_counts(n, fs, 5)
        assert (pairs, triples, bad) == (ne, nt, None) and sum(
            v for _, v in hist
        ) == comb(n, 5)
        c = cover_count(fs, n, tau)
        assert c and not cover_count(fs, n, tau - 1)
        if splits:
            generic(ps)
        if splits == 4:
            assert dict(zip(names, ps)) == general_position(4)
        marked = [[f"{g}{i}" for i in range(4)] for g in "ABCA"]
        if distinct:
            mixed = ("A0", "A2", "B0", "B2")
            marked[0] = [
                f"D{i}" if i < splits else label for i, label in enumerate(mixed)
            ]
            assert len({tuple(sorted(row)) for row in marked}) == 4
        sizes, costs = [], []
        for (a, b), row in zip(((1, 1), (-1, 1), (-1, -1), (1, -1)), marked):
            ids = [
                i
                for i, poly in enumerate(ps)
                if not clip([(*v, 1) for v in poly], [(a, 0, 0), (0, b, 0)])
            ]
            use = sorted(names.index(label) for label in row)
            assert set(use) <= set(ids) and all(
                not (thirds[i][j] >> k & 1) for i, j, k in combinations(use, 3)
            )
            restricted = {
                sum(((f >> v) & 1) << i for i, v in enumerate(ids)) for f in fs
            }
            sizes.append(len(ids))
            costs.append(len(minimum_cover(len(ids), restricted)))
        assert costs == [2] * 4
        if distinct:
            assert len(set().union(*map(set, marked))) == (12 if tau == 4 else n)
        if n == 12:
            left = [(0, 1), (1, 2), (2, 3)]
            right = [(0, 2), (0, 3), (1, 3)]
            expected = set()
            for g, h, first, second in (
                ("A", "B", left, left),
                ("A", "C", right, left),
                ("B", "C", right, right),
            ):
                for u in first:
                    for v in second:
                        expected.add(
                            sum(
                                1 << names.index(f"{z}{i}")
                                for z, p in ((g, u), (h, v))
                                for i in p
                            )
                        )
            assert (
                expected == set(fs)
                and sizes == [8, 4, 4, 4]
                and (ne, nt, c) == (66, 72, 1)
            )
        if splits == 4:
            assert (ne, nt) == (120, 220)
        if tau == 4:
            assert (ne, nt, len(fs), c) == (118, 237, 32, 289)
        out["bridges16" if tau == 4 else f"quartets{n}"] = dict(
            pairs=ne,
            triples=nt,
            facets=len(fs),
            quintets=comb(n, 5),
            failed_quintets=0,
            minimum_covers=c,
            piercing_number=tau,
            avoiding_sizes=sizes,
            avoiding_costs=costs,
            marked_union=len(set().union(*map(set, marked))),
        )
    return out
