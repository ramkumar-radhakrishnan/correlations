# Photon + hadron production in DIS with massive quarks

`main.pdf` (source `main.tex`, `explicit_terms.tex`): gamma*_T + A -> gamma + h + X at leading order, obtained from
the massive trijet result of `../trijet/paper/` by replacing the gluon with a photon.

- `checks/check_photon.py`: Dirac-spinor check of the amplitudes (both emitters, before and after the shock wave),
  the momentum-space helicity sums, and the soft and collinear limits. Needs numpy, runs in about a second.
- `checks/make_explicit_terms.py`: regenerates `explicit_terms.tex` from the trijet cross-section section.

Build: `pdflatex main.tex` (three times).
