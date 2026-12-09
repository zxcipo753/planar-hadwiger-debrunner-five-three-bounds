# Piercing planar convex families with the (5,3) property

**Qian Peng and Peiwei Wu** · December 9, 2026  
Correspondence to Qian Peng, qianpeng@student.unimelb.edu.au

[Read the preprint](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification results](verify/verification_summary.json)

If some three of every five members of a finite family of planar convex sets meet, then 193 points pierce the family. Explicit families require six points. The resulting interval is **6 ≤ HD₂(5,3) ≤ 193**. The upper bound uses a four-sector KKM argument and a 24-point theorem for six detecting lines, three parallel. The numerical lower bound was recorded by Dohyeon Lee. The preprint gives independent integer-coordinate examples and a counting proof. [Lee’s preprint, Section 3](https://arxiv.org/abs/2612.11695v1)

The 23-member pairwise-intersecting example has fractional piercing number **561/134**. The 23-member example with disjointness graph consisting of a $K_{4,3}$ and isolated vertices has fractional piercing number **1115/274**. Twelve labels suffice for four different triple-free quartets avoiding the four sectors of one crossing, and sixteen suffice with disjoint quartet labels in general position. Every planar (5,3) family on at most sixteen labels has piercing number at most six. The same bound holds when its nerve is dihedrally invariant on one natural index orbit of size at most thirty.

## Reproduce the finite proofs

From the repository root, run the following command with Python 3.8 or later. All calculations use the standard library and run sequentially.

```sh
OMP_NUM_THREADS=1 python3 verify/run_all.py
```

The program compares maximal faces from an integer segment arrangement with those reconstructed by rational half-plane clipping and Helly’s theorem. It checks every quintet, the face-cover counts, the two fractional primal and dual witnesses, elementary collapses, the marked sectors, and the signed five-pair enumeration. It reconstructs the premises for all 17 LRAT refutations and checks the unit propagation through each empty clause. This includes a separate unrestricted-pair-graph proof at every dihedral size from 17 to 30. The seven tests on finite tangent pools use explicit bad quintets and rational point covers.

The checker writes [verification_summary.json](verify/verification_summary.json) after all checks pass. It prints elapsed times separately so the summary can be compared byte-for-byte between runs. The KKM, separation, colorful Helly and six-track arguments are proved in the manuscript.

## Coordinates and certificates

| Files | Contents |
| --- | --- |
| [Pairwise](verify/data/pairwise.json) and [bipartite](verify/data/bipartite.json) | The two 23-quadrilateral cores. Polygon vertices are counterclockwise. |
| [Separated scales](verify/data/separated.json) and [tangents](verify/data/tangents.json) | The six-by-six counting construction and the general-position 23-member tangent realization. |
| [Twelve labels](verify/data/quartets12.json), [sixteen labels](verify/data/quartets16.json) and [bridges](verify/data/bridges16.json) | The crossing is at the coordinate origin in the first two files and at (0,600) in the bridged example. |
| [Fractional weights](verify/data/fractional.json) | Integer packing coefficients and maximal-face covering coefficients with a common denominator per example. |
| [Pairwise deficits](verify/data/deficits_pairwise.json) and [bipartite deficits](verify/data/deficits_bipartite.json) | Old facets covering the complement of each retained deficit for the three-addition proofs. |
| [Dihedral premises](verify/data/dihedral.json) and [proofs](verify/proofs/) | Geometric premises for each retained dihedral clause and the compressed text LRAT derivations. |
| [Tangent pools](verify/data/tangent_pools.json) | The polygon orbits, failed quintets and piercing points for the finite selection tests. |

Each coordinate pair gives exact integers. Facet masks use bit zero for the first label in the coordinate file, with labels ordered by group and then by shift in the two compact cores. A point encoded by three integers (x,y,w) represents the Cartesian point (x/w,y/w), with w positive.

## Build and citation

The release PDF was built with Tectonic 0.17.0. The timestamp sets its metadata to the manuscript date at midnight UTC.

```sh
OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 SOURCE_DATE_EPOCH=1796774400 tectonic paper/main.tex
```

[Citation metadata](CITATION.cff) identifies the preprint and both authors. The [deposit metadata](.zenodo.json) uses the InvenioRDM record format for direct deposit. The manuscript, figures and data are licensed under CC BY 4.0. The verification code is licensed under MIT. [License terms](LICENSE)
