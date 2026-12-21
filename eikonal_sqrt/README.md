# `eikonal_sqrt/` — the square root of the eikonal equation

Review and completion of the notes *Problem of Identity and the "Complete Primitive" of a Second
Degree PDE*, *On the square root of eikonal equation*, and the handwritten separation-of-variables
pages.

- **[`REVIEW.md`](REVIEW.md)**: referee-style assessment. It covers what is right, every error with its equation
  number, novelty against the literature, what is publishable, and where.
- **[`paper/sqrt_eikonal.pdf`](paper/sqrt_eikonal.pdf)** (12 pp., source `paper/sqrt_eikonal.tex`): a
  draft manuscript that completes the calculation:
  - rank theorem;
  - matrix factorizations and minimal sizes (Weyl 2×2, Dirac 4×4);
  - the null gradient as a spinor squared;
  - the notes' equations identified with massless Dirac and Weyl (explicit unitary and change of variables);
  - geometric-optics transport;
  - the massive case (Hamilton–Jacobi → Dirac);
  - a comparison table with KG, Weyl, Dirac, Majorana and Maxwell;
  - an errata appendix.
- **[`checks/verify.py`](checks/verify.py)**: SymPy verification of every algebraic claim (68 checks).
  Output is in [`checks/RESULTS.txt`](checks/RESULTS.txt).

```
cd checks && python3 verify.py         # needs sympy; ~5 s
cd paper  && latexmk -pdf sqrt_eikonal.tex
```
