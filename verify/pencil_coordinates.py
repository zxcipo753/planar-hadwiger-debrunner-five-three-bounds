"""Integer coordinates for the three two-pencil constructions."""

from arrangement import hull

INTERVALS = [(-16, -11), (-1, 1), (-61, -29), (-31, -19), (-1, 1), (-21, -14)]
OWNERS = [
    ((0, 1, 2), 1),
    ((3, 4, 5), 4),
    ((0, 3), 3),
    ((0, 4), 0),
    ((0, 5), 0),
    ((1, 3), 3),
    ((1, 5), 5),
    ((2, 3), 2),
    ((2, 4), 2),
    ((2, 5), 5),
]


def polygons(m=6):
    scale = 10 ** (24 + 3 * (m - 1))
    family = {}
    for i, (lo, hi) in enumerate(INTERVALS):
        b = 0 if i < 3 else 60
        rich = i in (1, 4)
        width = scale // 10**21 if rich else 0
        for t in range(m):
            shift = scale // 10 ** ((2 if rich else 24) + 3 * t)
            seeds = [
                ((i * y + b) * scale + e, y * scale)
                for y in (lo, hi)
                for e in (-width, width)
            ]
            seeds.extend(((i * y + b) * scale + shift, y * scale) for y in (-80, 20))
            family[f"G{i}_{t}"] = hull(seeds)
    return family, scale


def compact(nonpair=False):
    """Use symmetric transverse shifts on the six carriers."""
    if nonpair:
        slopes = (0, 1, 4, 2, 3, 5)
        base, outer, small, large, width = 26, 3, 12, 20, 4
    else:
        slopes = (0, 1, 2, 3, 4, 5)
        base, outer, small, large, width = 9, 3, 4, 14, 3
    family = {}
    for i, slope in enumerate(slopes):
        b = 0 if i < 3 else 60

        def point(y, e):
            return ((slope * y + b - 2 * y - 30) * base + e, y)

        levels = []
        for site, owner in OWNERS:
            if i not in site:
                continue
            y = 0 if len(site) == 3 else 60 // (slopes[site[0]] - slopes[site[1]])
            levels.append((y, owner))
        own = [y for y, r in levels if r == i]
        ends = (min(y for y, r in levels) - 2, max(y for y, r in levels) + 2)
        rich = i in (1, 4)
        w = width if rich else 0
        shifts = (-large, -small, small, large) if rich else (-outer, -1, 1, outer)
        for t, h in enumerate(shifts):
            if (i, t) == (4, 3):
                continue
            seeds = [point(y, e) for y in (min(own) - 1, max(own) + 1) for e in (-w, w)]
            seeds.extend(point(y, h) for y in ends)
            family[f"G{i}_{t}"] = hull(seeds)
    return family
