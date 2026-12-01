"""Re-read paper/appendix_rho2.tex as written and check that the sum of all listed quadratic terms
equals -H_JIMWLK O_LO for colour-singlet projectiles."""
import re, numpy as np
import texeval as te, usertex as ut
from lattice import Lattice
tex = open('../paper/appendix_rho2.tex').read()
bodies = re.findall(r'\\label\{eq:app2[gft]\d+\}\n[GQC]_\{\d+\}=\\ (.*?)\\end\{align\}', tex, re.S)
mons = []
for b in bodies:
    b = b.replace(r'\notag', '').replace('\\\\', '').replace('&', '').replace(r'\qquad', '').replace(r'\v ', '').replace(r'\,.', '')
    b = re.sub(r'\\frac\{(\d+)\}\{(\d+)\}(?!\})', lambda m: repr(int(m.group(1)) / int(m.group(2))), b)
    mons += te.parse('[' + b + ']')
print(len(bodies), 'equations,', len(mons), 'monomials')
lat = Lattice(L=3, N=3, seed=3); S, NA = lat.S, lat.NA
src = open('rho3_user_cancel.py').read(); ns = {}
exec(src[src.index('def charges'):src.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': NA, 'rng': np.random.default_rng(5)}, ns)
_cj = open('check_jimwlk.py').read(); exec(_cj[_cj.index('def lo_G'):_cj.index('for N in (2, 3):')])
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('qqbar qqbar', [0, 2, 5, 7], ['q', 'qb', 'q', 'qb']), ('baryon', [1, 4, 6], 'qqq')):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    v = te.Evaluator(lat, P2=P2).total(mons, ['x', "x'", 'z', 'w', "w'"], [("w'", 1), ('w', -1)])
    print(f'{kind:12s}: appendix sum = {v.real:+.10e}   -H O_LO = {minus_H_on_LO(lat, P2).real:+.10e}')
