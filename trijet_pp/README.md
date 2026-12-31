# `trijet_pp/`: LO forward trijets in dilute-dense pp / pA collisions, all channels, massive quarks

**[`trijet_pp.pdf`](trijet_pp.pdf)** (source `trijet_pp.tex`) extends the massive-quark DIS trijet
calculation to a coloured projectile, with the same light-cone wave function method:

| channel | cascades | masses |
|---|---|---|
| `g -> Q Qbar g` | 3 | `m` |
| `q -> q g g` | 3 | projectile `m` (0 for light quarks) |
| `q -> q Q Qbar` (+ identical flavours) | 1 (+ exchange) | projectile `m`, pair `M` |
| `g -> g g g` | 3 + quartic vertex | none |

Antiquark channels follow by charge conjugation.

| what | where in the paper |
|---|---|
| radial functions and closed forms | sec. 3 |
| outgoing states: vertices, instantaneous terms, Wilson lines | sec. 4 |
| colour correlators, finite and large `N_c` | sec. 5 |
| partonic cross-section, helicity-sum tables | sec. 6.1-6.5 |
| hadronic cross-section with PDFs | sec. 6.6 |
| massless, soft (JIMWLK) and collinear (DGLAP) limits | sec. 7-8 |

The helicity-sum tables in `generated/` are written by `checks/make_tables.py`; do not edit them by hand.

## Checks

Run from `checks/` (needs `numpy`, `scipy`, `sympy`); every script takes about a minute or less.

| script | tests |
|---|---|
| `check_amplitude.py` | one-gluon-exchange amplitude of all channels, with masses and SU(3) colour, against an independent covariant recursion (`feynman.py`) |
| `check_onshell.py` | absolute normalisation against the 2->3 Parke-Taylor matrix elements (not `q -> q Q Qbar`) |
| `sums.py`, then `helicity.py` | helicity sums, tensor decomposition against helicity amplitudes |
| `make_tables.py` | writes the tables and tests them against brute-force helicity sums |
| `check_colour.py` | finite-`N_c` colour formulas against explicit SU(N) matrices |
| `check_limits.py` | radial functions, soft-gluon limit, collinear limits |
| `check_literature.py` | massless gluon channels against arXiv:2604.07509 |
| `check_iancu_mulian.py` | massless quark channels against arXiv:2009.11930, including the factor 2 |

Not done: numerical evaluation of the cross-section.

## Open points

- Differences from Iancu-Mulian, JHEP 03 (2021) 005 (sec. 7 of the paper, `check_iancu_mulian.py`): their
  `q -> q q qbar` prefactor (3.27) is twice what their own state (3.10) gives; their instantaneous
  `q -> q q qbar` term (3.11) is half of the correct one; their `q -> q g g` helicity sums (3.41), (3.48) lack an
  `eps eps` term. Worth confirming with the authors.
- In the DIS paper, eq. (2.3), third line: the instantaneous term needs a minus sign to be consistent with
  eqs. (2.12) and (3.19). The final DIS results are not affected.
- Author list and the reference to the DIS paper are placeholders.
