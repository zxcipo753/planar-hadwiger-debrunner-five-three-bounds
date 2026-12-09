"""Regenerate the three finite Boolean problems from incidence data."""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement

from arrangement import pop, indices, line
from clipping import clip


def uniform_groups():
    rules = list(combinations_with_replacement(range(7), 3))
    variable = {rule: i for i, rule in enumerate(rules, 1)}
    clauses = set()

    def add(literals):
        clauses.add(tuple(sorted(set(literals))))

    for five in combinations_with_replacement(range(7), 5):
        add(variable[t] for t in combinations(five, 3))
    for i in range(7):
        add([variable[i, i, i]])
    assigned = {}
    last = len(rules)
    for rule in rules:
        choices = []
        for pair in sorted(set(combinations(rule, 2))):
            last += 1
            choices.append(last)
            assigned.setdefault(pair, []).append(last)
            add([-last, variable[rule]])
            if rule == (0, 1, 2) and pair == (0, 1):
                add([last])
        add([-variable[rule], *choices])
    for choices in assigned.values():
        for a, b in combinations(choices, 2):
            add([-a, -b])
    return last, sorted(clauses)


def submasks(mask, size):
    return (sum(1 << i for i in ids) for ids in combinations(indices(mask), size))


def extension(polygons, facets, deficits, geometric):
    n = len(polygons)
    full = (1 << n) - 1
    new = tuple(1 << (n + i) for i in range(3))
    whole = full | sum(new)
    old = {
        m
        for k in range(4)
        for m in submasks(full, k)
        if any(m & f == m for f in facets)
    }
    variables = [
        m for k in (2, 3) for m in submasks(whole, k) if m & ~full and m & full in old
    ]
    var = {m: i for i, m in enumerate(variables, 1)}
    clauses = set()

    def add(literals):
        clauses.add(tuple(sorted(literals)))

    for mask, v in var.items():
        if pop(mask) == 3:
            for pair in submasks(mask, 2):
                if pair in var:
                    add((-v, var[pair]))
    if geometric:
        polys = list(polygons.values())
        edges = [
            [line(p, q) for p, q in zip(poly, poly[1:] + poly[:1])] for poly in polys
        ]
        forced = {}
        for size in (1, 2):
            for ids in combinations(range(n), size):
                cell = [(*p, 1) for p in polys[ids[0]]]
                if size == 2:
                    cell = clip(cell, edges[ids[1]])
                if cell:
                    extra = sum(
                        1 << i
                        for i in range(n)
                        if i not in ids
                        and all(
                            a * x + b * y + c * w >= 0
                            for x, y, w in cell
                            for a, b, c in edges[i]
                        )
                    )
                    if extra:
                        forced[sum(1 << i for i in ids)] = extra
        for mask, v in var.items():
            if mask & full in forced:
                bigger = mask | forced[mask & full]
                for s in submasks(bigger, min(3, pop(bigger))):
                    if s != mask and s in var:
                        add((-v, var[s]))
    # A five-set wholly inside the old core is already certified.
    for k in (1, 2, 3):
        for ext in combinations(new, k):
            for old_part in submasks(full, 5 - k):
                if any(t in old for t in submasks(old_part, 3)):
                    continue
                add(var[t] for t in submasks(old_part | sum(ext), 3) if t in var)

    @lru_cache(None)
    def witnesses(mask):
        if pop(mask) == 1:
            return ()
        if pop(mask) <= 3:
            return (-var[mask],) if mask in var else None
        old_part = mask & full
        if not any(old_part & f == old_part for f in facets):
            return None
        required = [s for s in submasks(mask, 3) if s & ~full]
        if all(s in var for s in required):
            return tuple(-var[s] for s in required)
        return None

    a, b, c = new
    partitions = [(a | b | c,), (a | b, c), (a | c, b), (a, b | c), (a, b, c)]
    for blocks in partitions:
        r = len(blocks)

        def distribute(j, left, needed):
            if j == r:
                if not left:
                    add(needed)
                return
            remaining_slots = 3 * (r - j - 1)
            for k in range(max(0, pop(left) - remaining_slots), min(3, pop(left)) + 1):
                for s in submasks(left, k):
                    literals = witnesses(blocks[j] | s)
                    if literals is not None:
                        distribute(j + 1, left ^ s, needed + literals)

        for missing, cover in deficits[str(r)]:
            assert len(cover) <= 6 - r and all(f in facets for f in cover)
            covered = missing
            for f in cover:
                covered |= f
            assert covered == full
            distribute(0, missing, ())
    return len(var), sorted(clauses)
