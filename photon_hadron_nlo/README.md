# Photon + hadron production in pA at NLO (LCPT + shock wave)

`main.pdf` (source `main.tex`): real and virtual amplitudes for q A -> q gamma (g), massless quarks, with UV,
collinear and rapidity divergences, and the g A -> q qbar gamma channel. Section 8 lists what is and is not verified.

Checks (numpy, scipy, sympy; each runs in under a minute, from inside `checks/`):

| script | tests |
|---|---|
| `lcpt.py` | the engine: every time ordering with four-component light-cone spinors |
| `check_no_scattering.py` | LO normalisation; sum over shock-wave positions vanishes without scattering |
| `check_formulas.py` | the formulas printed in the note vs the engine; small-xi limit of the crossing graphs |
| `check_uv.py` | UV coefficients and their cancellation; self-energy vs coincident crossing graph |
| `check_vertex.py`, `vertex.py` | one-loop vertex in 2-2eps dimensions vs the closed form |
| `check_soft_coll.py` | soft and collinear limits of q -> q gamma g |
| `check_ln2.py` | cancellation of ln^2(alpha): pointwise and integrated over the loop momentum |
| `check_gluon.py` | gluon channel: amplitudes, colour, normalisation, soft fermions; O(eps) terms of the splitting functions (uses the amplitudes in `check_photon_dis.py`, a copy of the DIS check) |
