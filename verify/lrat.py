"""Check positive-hint text LRAT against a sequence of original CNF clauses."""

import gzip


def replay(nvars, inputs, path):
    database = {i: tuple(clause) for i, clause in enumerate(inputs, 1)}
    assert all(0 < abs(x) <= nvars for c in database.values() for x in c)
    assert all(len(c) == len(set(c)) for c in database.values())
    previous = len(database)
    count = 0
    with gzip.open(path, "rt", encoding="ascii") as stream:
        for line in stream:
            fields = line.split()
            if fields[1] == "d":
                continue  # Retaining valid clauses preserves implication.
            numbers = list(map(int, fields))
            index = numbers[0]
            split = numbers.index(0, 1)
            clause, hints = numbers[1:split], numbers[split + 1 : -1]
            assert index > previous and numbers[-1] == 0
            assert all(0 < abs(x) <= nvars for x in clause)
            assert all(0 < h < index and h in database for h in hints)
            assumed = {-x for x in clause}
            conflict = any(-x in assumed for x in assumed)
            for h in hints:
                if conflict:
                    break
                live = [v for v in database[h] if -v not in assumed]
                assert len(live) <= 1 and not any(v in assumed for v in live)
                if live:
                    assumed.add(live[0])
                else:
                    conflict = True
            assert conflict
            database[index] = tuple(clause)
            previous = index
            count += 1
            if not clause:
                return count
    raise ValueError("No empty clause was derived")
