# Degrees of Prolongation Varieties of Monomial and Weighted Homogeneous Planar Systems

Deep Bhattacharjee (ORCID [0000-0003-0466-750X](https://orcid.org/0000-0003-0466-750X))

Source and computations for the paper of the same title (new version of Preprints 202611.1142).

## Results

- For `x1' = x2^p, x2' = x1^q` with `p, q >= 1`, an exact formula for the degree of every
  prolongation variety `X_m`. For `(p, q) != (1, 1)` it is a quadratic quasi-polynomial in `m`
  with period `lcm(p+1, q+1)`. This proves Pogudin's two formulas, gives the quasi-polynomial
  for `(p, q) = (2, 3)`, and proves Puddu's conjecture.
- Towards Pogudin's question whether `deg X_m` is always a quasi-polynomial:
  - an exact local formula for planar weighted homogeneous systems with coprime components;
  - eventual quasi-polynomiality under a stated periodicity hypothesis;
  - the bound `deg X_m <= (1 + (m+1)(d-1))^n` in `n` variables, with an equality criterion;
  - the family `x1' = x1^2, x2' = c x1 x2`, where the quasi-polynomial starts arbitrarily late.

The general question remains open; the paper states exactly what is proved and under which hypothesis.

## Layout

```
paper/          main.tex, figures/ (six black-and-white panels), compiled PDF
computations/   programs used for the checks described in the paper
  outputs/      saved output of the longer runs
```

## Computations

Requires Python 3 with `python-flint` (0.9 or later); `matplotlib` only for `figs.py`.
Degrees are computed modulo the prime `2^61 - 1` as the number of common zeros of two random
members of the linear system spanned by `1, A_l, B_l` (`l <= m+1`), through a resultant.

| Program | What it checks |
|---|---|
| `degx.py` | degree calculator used by all other programs |
| `checkA.py [M]` | Theorem 1 for 14 pairs `(p, q)`, including `p = 1` or `q = 1`, for `m <= M` |
| `checkB.py` | the gcd exponents of Theorem 3 |
| `checkC.py` | Theorem 7.4 in Newton-polygon form |
| `checkGap.py` | Theorem 7.4 in gap-number form |
| `poch.py` | Proposition 7.8 (`x1' = x1^2, x2' = c x1 x2`) |
| `pert.py`, `per4.py` | lower-order perturbations of `F_3` (Remark 7.7) |
| `classify.py` | points at infinity for weighted homogeneous systems, `l <= 40` (Remark 7.10) |
| `sample_deg.py` | quasi-polynomial fit of sampled degree sequences, `m <= 30` |
| `search_sporadic.py` | search for sporadic common factors of the top iterates |
| `figs.py` | redraws the figures into `paper/figures/` |

Run each program from inside `computations/`, for example `python3 checkA.py 20`.
No proof in the paper depends on a computation.

## Compiling the paper

```
cd paper && pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
```
