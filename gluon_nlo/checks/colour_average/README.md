Checks for the colour-singlet form of the finite terms (finite_section.tex, subsection "Finite terms in colour-singlet form").

- `dipole.py`: checks the averaged formulas for ordered and anticommutator products of three charges on a quark-antiquark singlet.
- `ops.py`: the colour operators of every row, transcribed from the section as numeric tensors.
- `decomp.py`: each three-charge operator written as a sum of f^{ijk} L1 L2 L3 with one Wilson-line leg; `avg.py` checks the decomposition, the symmetrised traces and the contact traces against direct contractions with random SU(3) Wilson lines.
- `quadavg.py`: the traces of the two-charge operators.
- `mktex.py`: writes the LaTeX of the averages from the checked token lists.

Run `python3 dipole.py`, `python3 avg.py`, `python3 quadavg.py`, `python3 mktex.py > rhs.tex` in this directory.
