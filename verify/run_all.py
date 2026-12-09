#!/usr/bin/env python3
"""Run the exact checks sequentially and write a deterministic verification summary."""

import json
import os
import sys
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

if not __debug__:
    raise SystemExit("Run Python without -O so certificate assertions are enabled.")
sys.dont_write_bytecode = True
for key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[key] = "1"

from affine_obstruction import check as obstruction
from clauses import extension, uniform_groups
from dihedral import DihedralPremises
from ear_sectors import certificate as ear_certificate, construct as ears
from examples import patterns, quartets, read, six_examples
from incidence import (
    check_budget_and_density,
    check_distinct_representatives,
    check_parallel_tracks,
    check_sector_types,
)
from lrat import replay
from signed_pairs import small_lemma
from tangent_pools import test_pool

ROOT = Path(__file__).resolve().parent
PROOFS = ROOT / "proofs"


def arithmetic():
    check_budget_and_density()
    assert comb(16, 2) - 16 + 1 == 105 < 112 and 2 * comb(8, 3) == 112
    assert 2 * comb(7, 3) == 70 and comb(14, 2) - 7 - 14 + 1 == 71
    return dict(
        sector_orientations=check_sector_types(),
        repeated_representative_tests=check_distinct_representatives(),
        latin_symbol_positions=check_parallel_tracks(),
        marginal_rank_bound=25,
        six_type_multisets=patterns(),
        six_track_points=24,
        upper_bound=193,
    )


def refined_rules(faces):
    # All individual triples with a given claimed type must meet.
    types = [6 if i // 6 == 0 and i % 6 >= 3 else i // 6 for i in range(36)]
    good = set(combinations_with_replacement(range(7), 3))
    triangles = {
        t for f in faces for t in combinations([i for i in range(36) if f >> i & 1], 3)
    }
    for t in combinations(range(36), 3):
        if t not in triangles:
            good.discard(tuple(sorted(types[i] for i in t)))
    fives = list(combinations_with_replacement(range(7), 5))
    assert all(any(t in good for t in combinations(f, 3)) for f in fives)
    return len(fives)


def structural():
    return dict(
        normalized_signed_prefixes_and_completions=small_lemma(),
        ear_sectors=ear_certificate(*ears(False)),
        enlarged_ear_sectors=ear_certificate(*ears(True)),
        affine_obstruction=obstruction(),
    )


def core_proofs(facets):
    results = {}
    for name in ("uniform_groups", "pairwise", "bipartite"):
        if name == "uniform_groups":
            nvars, clauses = uniform_groups()
            proof = name
        else:
            nvars, clauses = extension(
                read(name), facets[name], read("deficits_" + name), name == "pairwise"
            )
            proof = "extend_" + name
        count = replay(nvars, clauses, PROOFS / (proof + ".lrat.gz"))
        expected = {
            "uniform_groups": (280, 1331, 11121),
            "pairwise": (901, 69981, 2522),
            "bipartite": (865, 87924, 623),
        }
        assert (nvars, len(clauses), count) == expected[name]
        results[name] = dict(
            variables=nvars, premises=len(clauses), rup_additions=count
        )
    return results


def dihedral_proofs():
    rows = read("dihedral")
    assert set(map(int, rows)) == set(range(17, 31))
    results = {}
    for key, rules in rows.items():
        system = DihedralPremises(int(key))
        cnf = system.formula(rules)
        count = replay(system.nvars, cnf, PROOFS / ("dihedral_" + key + ".lrat.gz"))
        results[key] = dict(premises=len(cnf), rup_additions=count)
    return results


def main():
    start = perf_counter()

    def timed(label, action):
        before = perf_counter()
        result = action()
        print(f"{label:<46} {perf_counter() - before:7.3f} s", flush=True)
        return result

    summary = {"incidence": timed("Sector, Latin-square and budget checks", arithmetic)}
    examples, facets = timed(
        "Two nerves, quintets, covers, collapses and LP", six_examples
    )
    summary["six_point_families"] = examples
    summary["crossings"] = timed("Marked quartets and bridges", quartets)
    summary["structural"] = timed(
        "Signed pairs, ears and affine obstruction", structural
    )
    summary["refined_group_multisets"] = refined_rules(facets["separated"])
    summary["core_lrat"] = timed(
        "Group and core LRAT proofs", lambda: core_proofs(facets)
    )
    summary["dihedral_lrat"] = timed("Fourteen dihedral LRAT proofs", dihedral_proofs)
    summary["tangent_pools"] = timed(
        "Finite tangent pools",
        lambda: {a: test_pool(a, d) for a, d in read("tangent_pools").items()},
    )
    summary["status"] = "passed"
    summary["lrat_proofs"] = len(summary["core_lrat"]) + len(summary["dihedral_lrat"])
    assert summary["lrat_proofs"] == len(list(PROOFS.glob("*.lrat.gz"))) == 17
    destination = ROOT / "verification_summary.json"
    with NamedTemporaryFile("w", encoding="utf-8", dir=ROOT, delete=False) as output:
        json.dump(summary, output, indent=2, sort_keys=True)
        output.write("\n")
        temp = Path(output.name)
    temp.chmod(0o644)
    temp.replace(destination)
    print(f"All checks passed in {perf_counter() - start:.3f} s.")


if __name__ == "__main__":
    main()
