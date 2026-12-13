Explicit Sections 7.2 and 7.3 of the finite terms.

- `build.py`: writes the explicit 7.2 and 7.3 from the 7.1 equations of `finite_section.tex` (kernels cut from the 7.1 source, with a check that every 7.1 equation is fully covered) and the averaged colour factors.
- `ev.py`: evaluates a LaTeX colour expression numerically on a three-quark colour singlet projectile with random SU(3) Wilson lines.
- `direct.py`: the colour operators of 7.1, transcribed independently, and their direct averages on the same projectile.
- `check.py`: compares the two for all placements of the charges on the three quarks (contact terms included).

Every averaged colour factor printed in 7.2 and 7.3 is checked this way before it is written (agreement to about 1e-14).
