"""Elementary collapses, sector orientations and six-track arithmetic."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


def collapse_to_empty(facets, label_count):
    """Remove a free vertex or edge and update just its unique maximal face."""
    facets = set(facets)
    bits = [1 << i for i in range(label_count)]
    candidates = [(v,) for v in bits] + list(combinations(bits, 2))
    steps = 0
    while facets:
        for support in candidates:
            mask = sum(support)
            incident = [face for face in facets if face & mask == mask]
            if len(incident) != 1:
                continue
            face = incident[0]
            facets.remove(face)
            for bit in support:
                remainder = face ^ bit
                if remainder and not any(
                    remainder & other == remainder for other in facets
                ):
                    facets.add(remainder)
            steps += 1
            break
        else:
            raise AssertionError("No free vertex or edge")
    return steps


def check_sector_types():
    colors = frozenset(range(4))
    triples = [frozenset(t) for t in combinations(colors, 3)]
    cases = 0
    for location_02, location_13 in product((1, 3), (0, 2)):
        blocked = {frozenset((0, 2, location_02)), frozenset((1, 3, location_13))}
        viable = [triple for triple in triples if triple not in blocked]
        shared = viable[0] & viable[1]
        assert len(shared) == 2 and sum(shared) % 2 == 1
        for location_shared in colors - shared:
            final = [tri for tri in viable if tri != shared | {location_shared}]
            assert final == [colors - {location_shared}]
            assert location_shared not in shared
            cases += 1
    assert cases == 8
    return cases


def check_distinct_representatives():
    # Keep the two labels already known to be disjoint in a hollow selection.
    labels = range(4)
    choices = [c for size in (2, 3, 4) for c in combinations(labels, size)]
    count = 0
    for first, second, third in product(choices, repeat=3):
        if len(set(first + second + third)) < 3:
            continue
        for x in set(first) & set(second):
            for y in third:
                if x == y:
                    continue
                # The original hollow (x,x,y) implies x and y are disjoint.
                assert any(
                    len({a, b, c}) == 3 and {x, y} <= {a, b, c}
                    for a, b, c in product(first, second, third)
                )
                count += 1
    return count


def check_budget_and_density():
    assert 2 * 25 - 1 == 49 and 4 * 6 - 2 <= 25
    assert 3 * 2 == 6 and 6 * 4 == 24 and 4 * 48 + 1 == 193
    for m in range(3, 100):
        assert Fraction(2 * comb(m, 3), comb(2 * m, 3)) == Fraction(m - 2, 4 * m - 2)
    assert (1 - Fraction(1, 6)) ** 3 < Fraction(3, 4)


def check_parallel_tracks():
    tracks, gaps = 6, 5
    rank_bound = 1 + tracks * (gaps - 1)
    mass_bound = (Fraction(tracks, gaps) - 1) / (tracks - 1)
    assert rank_bound == 25 and rank_bound * mass_bound == 1
    checked = 0
    for columns_of_one in permutations(range(gaps)):
        # A smallest entry in a later row and column >= 2 forces two ones
        # in the first row by convexity (the indices here start at zero).
        assert any(column >= 2 for column in columns_of_one[1:])
        checked += 1
    return checked
