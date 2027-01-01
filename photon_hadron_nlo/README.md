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

## Numerics (`numerics/`)

All channels (observed quark, incoming gluon, observed gluon), large N_c, Gaussian quadrupole; double parton scattering is not included. Needs `CT18NLO` and `NNFF10_PIsum_nlo` from
`https://lhapdfsets.web.cern.ch/current/<set>.tar.gz`, saved as `<set>.tgz` in the directory given by `PDFDIR`.

| script | purpose |
|---|---|
| `nlo.py` | partonic virtual and real terms |
| `bkevol.py` | running-coupling BK solver and dipole tables |
| `scan.py dphi`, `pt`, `rap`, `closure` | hadronic cross-section (about 1-2 min each on 4 cores); results in `out_*.json` |
| `gluon.py dphi`, `pt`, `var`, `conv` | incoming-gluon channel with isolation cone, at the points of `scan.py`; results in `out_gluon_*.json` |
| `test_gluon.py`, `test_gluon_mu.py` | tests of the gluon channel: amplitude, collinear limits, cutoff; normalisation through the scale dependence |
| `obsgluon.py dphi`, `pt`, `var`, `xA` | observed-gluon channel with the Gaussian quadrupole (several minutes each on 4 cores); results in `out_obsgluon_*.json` |
| `test_obsgluon.py`, `test_obsgluon_mu.py` | tests: collinear limits, unitarity sum rule of the quadrupole; normalisation through the scale dependence |
| `plot.py` | the figure of the paper |
| `hadron.py` | form with the full subtraction (xi_f = 1) and a Gaussian dipole: negative, for comparison |
| `test_pointwise.py`, `test_nlo.py`, `test_mc.py`, `test_bk_limit.py` | tests |
