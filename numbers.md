# Which program gives which number of the paper

Every number below is in a saved output in this repository. `python3 numbers_check.py` (repository root, standard
library only, runs in under a second) looks each one up in the file named in the table and prints `ALL NUMBERS FOUND`.
The row names (first column) are the row names in `numbers_check.py`.

Paths are relative to the repository root. The programs in `code/` run from `code/`; the reviewer's programs in
`review/` run from `review/`. Times are wall-clock times of re-runs on 2026-12-05 (the SymPy programs on a separate
macOS machine with Python 3.11.15, SymPy 1.14.0 and mpmath 1.3.0; the others on Python 3.15.2). In the logs the
parameter μ is called `m` or `mu`, and the vertex N is written `N` in diagonal labels such as `{3,N}`.

## Section 2: the polyhedron

| row | number in the paper | program (command) | output | time |
|---|---|---|---|---|
| counts | S has 8 vertices, 18 edges, 12 faces; it is a triangulated sphere (every edge in two faces, every vertex link one cycle) | `python3 review_check.py` (in `review/`) | `review/review_check.log` | under 1 s |
| diagonals | 28 − 18 = 10 diagonals: {1,3}, {1,4}, {2,4}, {2,5}, {3,5}, {T,B}, {N,3}, {N,4}, {N,5}, {N,T} | `python3 flexpoly_check.py` | `code/run2.log` | about 3 s |
| coords | the coordinates of p1, …, p5 and pN at P0 | `python3 independent_check.py` | `code/independent_check.log` | under 1 s |
| coords-review | the same coordinates, built from the closed formulas of GGLS for p2, p4 | `python3 review_check.py` (in `review/`) | `review/review_check.log` | |
| radicands | at a = 1: A1·A2 = 6483769825², 9529·A2 = 47645², 89(C1 − 20√(A1A2))/D = 1335², 89(320√(A1A2) − C2)/D = 6853², and the formulas return P0 | `python3 independent_check.py` | `code/independent_check.log` | |

## Section 3: the proof

| row | number in the paper | program (command) | output | time |
|---|---|---|---|---|
| Lemma2 | DF(P0) (15 × 6) has rank 5; kernel spanned by v = (−91581/95290, 1, 1438349773/1296753965, 270965835/259350793, −5/2, 0) | `python3 flexpoly_check.py` | `code/run2.log` | |
| Lemma2-indep | the same, with exact dual numbers | `python3 independent_check.py` | `code/independent_check.log` | |
| Lemma2-review | the same, by the reviewer's script | `python3 review_jac.py` (in `review/`) | `review/review_jac.log` | under 1 s |
| Table1 | the ten squared lengths at P0 and their derivatives along v (Table 1); all ten derivatives nonzero; derivative 0 for all 18 edges | `python3 flexpoly_check.py` | `code/run2.log` | |
| Table1-indep | the same | `python3 independent_check.py` | `code/independent_check.log` | |
| rigidity | after Lemma 3: the 18 × 24 rigidity matrix at P0 has rank 17; with the 6-dimensional trivial motions, the infinitesimal flexes modulo trivial ones have dimension 1 | `python3 review_check.py` (in `review/`) | `review/review_check.log` | |

## Section 4: remarks

| row | number in the paper | program (command) | output | time |
|---|---|---|---|---|
| Rem6 | the edges NB, N1, N2 have no small diagonal; each of the other 15 edges has one; every diagonal except {N,4} occurs as a small diagonal | `python3 paper_checks.py` | `code/paper_checks.log` | under 1 s |
| Rem7b | 60-digit evaluation: the 18 squared edge lengths at a = 1.002 and a = 1 differ by less than 10⁻⁵⁹ (log: 9.9568e-60); difference quotients agree with Table 1 to 15 digits | `python3 flexpoly_check.py` | `code/run2.log` | |
| Rem7c | exact face-pair test at P0: B5 has exactly the 3 intersecting pairs of GGLS Lemma 4.5, S has none | `python3 flexpoly_check.py` | `code/run2.log` | |
| Rem7d | the reviewer's program: rank 17, 7-dimensional kernel, trivial motions of rank 6, derivatives equal to Table 1, edges 0, the same intersecting pairs | `python3 review_check.py` (in `review/`) | `review/review_check.log` | |
| Rem8-range | S stays free of self-intersections for a in (0.94658, 1.03197) (log: 0.94657699096 and 1.03197202083) | `python3 embedded_range.py` | `code/range.log` | about 2 s |
| Rem8-diag | between a = 0.9466 and a = 1.0319: \|p2p4\| from 3.651 to 3.867, \|p1p4\| from 6.427 to 6.196, \|pNp5\| from 2.321 to 2.356 | `python3 diag_in_range.py` | `code/diag.log` | under 1 s |
| Rem8-smallest | the change of \|pNp5\| is the smallest of the ten | computed by `numbers_check.py` from `code/diag.log` | `code/diag.log` | |

Remark 7(a) (the two programs agree on every exact number) is the rows Lemma2, Lemma2-indep, Table1 and Table1-indep
together. Remarks 7(b), 8 and the range of a are numerical, not proofs, as the paper says.
