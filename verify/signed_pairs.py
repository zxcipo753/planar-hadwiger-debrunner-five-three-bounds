"""Enumerate signed triples on five antipodal pairs, modulo sign reversal."""

from itertools import combinations


def small_lemma():
    # On five disjoint labelled pairs under a global sign reversal, choose
    # exactly one opposite pair of signed triangles on every three pair-indices.
    pairs = 5
    blocks = list(combinations(range(pairs), 3))
    quints = list(combinations(range(2 * pairs), 5))
    quads = [
        q for q in combinations(range(2 * pairs), 4) if len({v // 2 for v in q}) == 4
    ]
    lits = {}
    for i, t in enumerate(blocks):
        for state in range(4):
            signs = (0, state & 1, state >> 1)
            for flip in (0, 1):
                lits[tuple(2 * v + (s ^ flip) for v, s in zip(t, signs))] = 1 << (
                    4 * i + state
                )
    yes = [sum({lits[t] for t in combinations(q, 3) if t in lits}) for q in quints]
    no = [sum(lits[t] for t in combinations(q, 3)) for q in quads]
    # First assign the four triples on indices 0..3. Switching signs makes
    # the first triple all positive. Apply tests as soon as their variables are assigned.
    order = sorted(range(len(blocks)), key=lambda i: (4 in blocks[i], i))
    tested = [0, 0]

    def visit(i, word, unset):
        if any(not (r & (word | unset)) for r in yes) or any(r & word == r for r in no):
            return
        if i == 4:
            tested[0] += 1
        if i == len(order):
            tested[1] += 1
            return
        j = order[i]
        shift = 4 * j
        rem = unset & ~(15 << shift)
        for s in range(1 if i == 0 else 4):
            visit(i + 1, word | (1 << (shift + s)), rem)

    visit(0, 0, (1 << (4 * len(blocks))) - 1)
    assert tested == [8, 0]
    return tested
