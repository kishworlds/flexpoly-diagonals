# All diagonals change in the eight-vertex flexible polyhedron

This repository contains the programs, their outputs and the paper for the following observation.

> The flexible embedded polyhedron with 8 vertices of Gallet, Grasegger, Legerský and Schicho (2024) has 10 diagonals,
> and each of them changes length along its flex. Hence it answers Problem 3 of Alexandrov and Volokitin (2024) in the
> affirmative: there is a flexible polyhedron in R³, without boundary and without self-intersections, all of whose
> diagonals change during the flex.

Problem 3 is in V. A. Alexandrov and E. P. Volokitin, *An embedded flexible polyhedron with nonconstant dihedral angles*,
Sib. Math. J. 65 (2024), no. 6, 1259–1280, [doi:10.1134/S003744662406003X](https://doi.org/10.1134/S003744662406003X)
(English version on arXiv: [arXiv:2406.14147v2](https://arxiv.org/abs/2406.14147v2)). The polyhedron, its flex and the
proof that it is embedded are in M. Gallet, G. Grasegger, J. Legerský and J. Schicho, *Pentagonal bipyramids lead to the
smallest flexible embedded polyhedron*, [arXiv:2410.13811v1](https://arxiv.org/abs/2410.13811v1). Our contribution is
only the connection with Problem 3 and the verification.

- Author: Kish.
- Hexagon record: [hexagon:2612.00477v1](https://hexagonmath.org/2612.00477v1)
- Paper: [`paper/flexpoly-diagonals.pdf`](paper/flexpoly-diagonals.pdf) (TeX source:
  [`paper/flexpoly-diagonals.tex`](paper/flexpoly-diagonals.tex))
- Which program gives which number of the paper: [`numbers.md`](numbers.md)

## How this was made

The observation, the programs and most of the paper text were produced by the AI system Claude (Anthropic), working
under the author's direction. The paper and the computations were checked by a separate AI review pass, which read the
sources again and wrote its own programs without reading the first two (in [`review/`](review/)). No human
mathematician has checked the paper so far.

## What is proved, and how

At the initial position P0 of Gallet et al. (rational coordinates), the 15 × 6 Jacobian of the squared edge lengths of
the pentagonal bipyramid in their six parameters has rank 5 (Lemma 2), so the flex has a unique tangent direction v. The
derivative along v of the squared length of each of the 10 diagonals is a nonzero rational number (Table 1), so each
diagonal length is strictly monotone near P0. Embeddedness at P0 is due to Gallet et al. (and re-checked exactly here);
it persists for nearby positions because it is an open condition (Lemma 5). All exact numbers are computed in rational
arithmetic. The range of the flex without self-intersections (Remark 8) is numerical, not a proof.

## How to check

Requirements: Python 3. `code/flexpoly_check.py`, `code/embedded_range.py` and `code/diag_in_range.py` need
[SymPy](https://www.sympy.org) and [mpmath](https://mpmath.org) (re-run on 2026-12-05 with Python 3.11.15, SymPy 1.14.0,
mpmath 1.3.0). Every other program uses the standard library only.

```sh
python3 numbers_check.py            # every number in numbers.md is in the saved output it names (under a second)

cd code
python3 flexpoly_check.py           # Lemma 2, Table 1, Remark 7(b)(c); output code/run2.log (about 3 s)
python3 independent_check.py        # the same exact numbers with dual numbers over fractions; code/independent_check.log
python3 embedded_range.py           # Remark 8, range of a without self-intersections (numerical); code/range.log
python3 diag_in_range.py            # Remark 8, diagonal lengths at the ends of that range; code/diag.log
python3 paper_checks.py             # Remark 6, small diagonals; code/paper_checks.log

cd ../review
python3 review_check.py             # the reviewer's check: combinatorics, coordinates, rigidity matrix, Table 1,
                                    # exact intersection test, 90-digit evaluation; writes review_check.log (under 1 s)
python3 review_jac.py               # the reviewer's check of Lemma 2; review_jac.log
```

Each program prints what its saved log in the same folder contains. On 2026-12-05 all seven programs were re-run and
their outputs were identical to the saved logs. `flexpoly_check.py` also writes its output to `flexpoly_result.txt`
(not kept; it is the same as `run2.log`). `embedded_range.py` and `diag_in_range.py` load `flexpoly_check.py` from the
current folder, so run them from `code/`. Some comments in `code/` are in Japanese.

## Layout

```
paper/flexpoly-diagonals.tex, .pdf   the paper (amsart; compiles on its own with tectonic)
numbers.md                           paper number -> program -> saved output
numbers_check.py                     looks every number of numbers.md up in its saved output
code/
  flexpoly_check.py                  exact check with SymPy (Lemma 2, Table 1, intersection test) and 60-digit checks
  independent_check.py               the exact numbers again, with exact dual numbers over Python fractions
  embedded_range.py                  numerical range of a without self-intersections (bisection, 60 digits)
  diag_in_range.py                   diagonal lengths at a = 0.9466, 1, 1.0319
  paper_checks.py                    the small diagonals of Remark 6 (combinatorics only)
  *.log                              the saved outputs (run2.log is the output of flexpoly_check.py)
review/
  review_check.py, review_check.log  the reviewer's independent check (rigidity matrix route)
  review_jac.py, review_jac.log      the reviewer's check of the parameter Jacobian
```

`code/paper_checks.py` was written for this repository, after the review, to print the counts of Remark 6, which no
other program prints. In the first comment line of `flexpoly_check.py`, `embedded_range.py` and `diag_in_range.py`
the name of an internal working group was removed; nothing else in the programs or outputs was changed, and the
three programs were re-run after this change with outputs identical to the saved logs.

## License

- Programs: Apache License 2.0 ([`LICENSE`](LICENSE)).
- Paper (`paper/flexpoly-diagonals.tex`, `paper/flexpoly-diagonals.pdf`): Creative Commons Attribution 4.0
  International (CC BY 4.0, [`paper/LICENSE`](paper/LICENSE)).

## Citation

```
Kish., The eight-vertex flexible polyhedron of Gallet, Grasegger, Legerský and Schicho answers a question of
Alexandrov and Volokitin, 2026. https://github.com/kishworlds/flexpoly-diagonals
```
