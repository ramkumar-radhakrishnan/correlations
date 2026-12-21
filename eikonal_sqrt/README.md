# `eikonal_sqrt/` — the square root of the eikonal equation

Review and completion of the notes *Problem of Identity and the "Complete Primitive" of a Second
Degree PDE*, *On the square root of eikonal equation*, and the handwritten separation-of-variables
pages.

- **[`REVIEW.md`](REVIEW.md)**: referee-style assessment. It covers what is right, every error with its equation
  number, novelty against the literature, what is publishable, and where.
- **[`paper/sqrt_eikonal.pdf`](paper/sqrt_eikonal.pdf)** (14 pp., source `paper/sqrt_eikonal.tex`): a
  draft manuscript that completes the calculation:
  - rank theorem;
  - matrix factorizations and minimal sizes (Weyl 2×2, Dirac 4×4);
  - the null gradient as a spinor squared;
  - the notes' equations identified with massless Dirac and Weyl (explicit unitary and change of variables);
  - geometric-optics transport;
  - the massive case (Hamilton–Jacobi → Dirac);
  - curved spacetime and external fields: tetrad root, spin connection fixed up to U(1), and the
    eikonal as a selection rule for minimal coupling;
  - a comparison table with KG, Weyl, Dirac, Majorana and Maxwell;
  - an errata appendix.
- **[`checks/verify.py`](checks/verify.py)**: SymPy verification of every algebraic claim (68 checks).
  Output is in [`checks/RESULTS.txt`](checks/RESULTS.txt).
- **[`checks/curved.py`](checks/curved.py)**: verification of the curved-spacetime section (29 checks):
  Schwarzschild and FRW tetrads, spin-connection uniqueness, current conservation, the leading-order
  coupling criterion, and exact FRW solutions. Output is in [`checks/RESULTS_curved.txt`](checks/RESULTS_curved.txt).

```
cd checks && python3 verify.py         # needs sympy; ~5 s
cd checks && python3 curved.py         # needs sympy, numpy; ~5 min
cd paper  && latexmk -pdf sqrt_eikonal.tex
```
