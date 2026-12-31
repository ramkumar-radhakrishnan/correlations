# Photon + hadron production in pA at NLO (LCPT + shock wave)

- `paper.pdf` (source `paper.tex`): the paper, JHEP format.
- `calculation.pdf` (source `calculation.tex`): the same calculation with every step written out.

These replace the earlier working note `main.tex`. Section 12 of `calculation.pdf` lists what is and is not verified.
Build: run `pdflatex` twice on either file. No custom macros are used.

Checks (numpy, scipy, sympy; each runs in under a minute, from inside `checks/`):

| script | tests |
|---|---|
| `lcpt.py` | the engine: every time ordering with four-component light-cone spinors |
| `check_no_scattering.py` | LO normalisation; sum over shock-wave positions vanishes without scattering |
| `check_formulas.py` | the formulas printed in the note vs the engine; small-xi limit of the crossing graphs |
| `check_uv.py` | UV coefficients and their cancellation; self-energy vs coincident crossing graph |
| `check_vertex.py`, `vertex.py` | one-loop vertex in 2-2eps dimensions vs the closed form |
| `check_vertex_analytic.py 0`, `... 1` | symbolic derivation of the vertex before / after the shock wave |
| `check_beta_integrand.py` | the Feynman-parameter integrands printed in `calculation.tex` |
| `check_soft_coll.py` | soft and collinear limits of q -> q gamma g |
| `check_ln2.py` | cancellation of ln^2(alpha): pointwise and integrated over the loop momentum |
| `check_gluon.py` | gluon channel: amplitudes, colour, normalisation, soft fermions; O(eps) terms of the splitting functions (uses the amplitudes in `check_photon_dis.py`, a copy of the DIS check) |
