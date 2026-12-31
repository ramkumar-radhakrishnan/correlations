# Single inclusive gluon production at midrapidity, NLO

Draft: `single_gluon_nlo.pdf` (source `single_gluon_nlo.tex`, built with `latexmk -pdf`).

Checks (need `numpy`, `sympy`; output in `checks/RESULTS.txt`):

- `check1_real_amplitude.py`: two-gluon amplitude: symmetries, LM (3.94), soft/hard limits, P_gg
- `check2_integrals.py`: Fourier and collinear integrals, one-loop constants
- `check3b_two_sites.py`: operator ordering of the g^3 one-gluon component, by exact diagonalisation
- `check4_virtual.py`: virtual two-charge sector against LM (3.101); limits of the rescattering kernel

What has not been checked is listed in Sec. 7 of the draft.
