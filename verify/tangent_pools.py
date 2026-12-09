"""Check cuts excluding every selection in four explicit pools of tangent-crossing hulls."""

from functools import lru_cache
from itertools import combinations
from math import comb

from arrangement import hull, line
from clipping import clip


def images(poly, action):
    shape = tuple(hull(poly))
    if action == "free":
        return {shape}
    if action == "v4":
        return {
            tuple(hull([(a * x, b * y) for x, y in shape]))
            for a in (-1, 1)
            for b in (-1, 1)
        }
    out = set()
    for _ in range(3 if action == "d3" else 4):
        out.add(shape)
        if action == "d3":
            out.add(tuple(hull([(y, x) for x, y in shape])))
        shape = tuple(hull([(-y, x - y if action == "d3" else x) for x, y in shape]))
    return out


def test_pool(action, data):
    size, polys = data["orbit_size"], data["polygons"]
    n = len(polys) // size
    sites = {
        (dx + 12 * (s + t), dy + 2 * s * t)
        for dx, dy in ((-25, 0), (20, 10), (5, -20))
        for s, t in combinations(range(-9, 10), 2)
    }
    edges = [[line(p, q) for p, q in zip(poly, poly[1:] + poly[:1])] for poly in polys]
    assert all(
        len(poly) == 4 and list(map(tuple, poly)) == hull(poly) for poly in polys
    )
    assert len({tuple(hull(poly)) for poly in polys}) == len(polys)
    for j in range(n):
        unit = polys[j * size : (j + 1) * size]
        assert {tuple(hull(poly)) for poly in unit} == images(unit[0], action)
        assert any(set(map(tuple, poly)) <= sites for poly in unit)

    @lru_cache(None)
    def good(i, j, k):
        pair = clip([(*p, 1) for p in polys[i]], edges[j])
        return bool(clip(pair, edges[k]))

    results = {}
    for key, cuts in data["selections"].items():
        count = int(key)
        forbidden, covered = [], []
        for cut in cuts:
            if "bad" in cut:
                q = cut["bad"]
                assert len(set(q)) == len(q) == 5 and all(
                    0 <= i < len(polys) for i in q
                )
                assert not any(good(*t) for t in combinations(q, 3))
                forbidden.append(sum(1 << j for j in {i // size for i in q}))
            else:
                points = cut["points"]
                assert len(points) <= 6 and all(w > 0 for x, y, w in points)
                hit = [
                    any(
                        all(a * x + b * y + c * w >= 0 for a, b, c in hs)
                        for x, y, w in points
                    )
                    for hs in edges
                ]
                covered.append(
                    sum(1 << j for j in range(n) if all(hit[j * size : (j + 1) * size]))
                )
        for choice in combinations(range(n), count):
            selected = sum(1 << j for j in choice)
            assert any(m & selected == m for m in forbidden) or any(
                m & selected == selected for m in covered
            )
        results[key] = dict(
            pool=n,
            selections=comb(n, count),
            bad_quintet_cuts=len(forbidden),
            point_cover_cuts=len(covered),
        )
    return results
