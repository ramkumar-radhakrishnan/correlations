# `eikonal_sqrt/` — the square root of the eikonal equation

Review and completion of the notes *Problem of Identity and the "Complete Primitive" of a Second
Degree PDE*, *On the square root of eikonal equation*, and the handwritten separation-of-variables
pages.

- **[`REVIEW.md`](REVIEW.md)**: referee-style assessment. It covers what is right, every error with its equation
  number, novelty against the literature, what is publishable, and where.
- **[`SUBMISSION.md`](SUBMISSION.md)**: submission checklist. It lists the items only the authors can fill in, what to
  check on each journal's site, and the recommended journal order.
- **[`paper/manuscript.pdf`](paper/manuscript.pdf)** (10 pp., source `paper/manuscript.tex`): the
  submission-ready, self-contained manuscript:
  - rank theorem;
  - matrix factorizations and minimal sizes (Weyl 2×2, Dirac 4×4);
  - the null gradient as a spinor squared;
  - a Hermitian root shown equivalent to massless Dirac and split into Weyl (explicit unitary and change of variables);
  - geometric-optics transport;
  - the massive case (Hamilton–Jacobi → Dirac);
  - curved spacetime and external fields: tetrad root, spin connection fixed up to U(1), and the
    eikonal as a selection rule for minimal coupling;
  - a comparison table with KG, Weyl, Dirac, Majorana and Maxwell;
  - Statements and Declarations, keywords, MSC codes and line numbers.
- **`submission/`**: cover letters for [AACA](submission/cover_letter_AACA.md) and
  [IJTP](submission/cover_letter_IJTP.md), and `supplementary_code.zip` (the verification scripts).
  The errata for the original notes are in `REVIEW.md` §3, not in the paper.
- **[`checks/verify.py`](checks/verify.py)**: SymPy verification of every algebraic claim (68 checks).
  Output is in [`checks/RESULTS.txt`](checks/RESULTS.txt).
- **[`checks/curved.py`](checks/curved.py)**: verification of the curved-spacetime section (29 checks):
  Schwarzschild and FRW tetrads, spin-connection uniqueness, current conservation, the leading-order
  coupling criterion, and exact FRW solutions. Output is in [`checks/RESULTS_curved.txt`](checks/RESULTS_curved.txt).

```
cd checks && python3 verify.py         # needs sympy; ~5 s
cd checks && python3 curved.py         # needs sympy, numpy; ~5 min
cd paper  && latexmk -pdf manuscript.tex
```
