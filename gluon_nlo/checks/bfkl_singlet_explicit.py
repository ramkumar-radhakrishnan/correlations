"""eq:BFKLsinglet with O_LO written out as Tr{[U^dag(a)-U^dag(w)][U(b)-U(w')]}: generate LaTeX, expand the traces,
evaluate with texeval and compare with the verified numpy form (bfkl_user_check.BFKL_singlet)."""
import re, numpy as np
import texeval as te
SCR = '/tmp/claude-0/-home-user-correlations/138228ef-c8e1-57db-863f-e807c2602912/scratchpad/'
rows = [  # (kernel latex, coefficient latex, a, b)
 (r"\mathcal K(\v x-\v w)\cdot\mathcal K(\v y-\v w')\,K(\v x,\v y,\v z)", '2N_{c}', 'x', 'y'),
 (r"\mathcal K(\v x-\v w)\cdot\mathcal K(\v y-\v w')\,K(\v x,\v x,\v z)", '-N_{c}', 'x', 'y'),
 (r"\mathcal K(\v x-\v w)\cdot\mathcal K(\v y-\v w')\,K(\v y,\v y,\v z)", '-N_{c}', 'x', 'y'),
 (r"K(\v w,\v w',\v z)\,K(\v x,\v y,\v z)", '2N_{c}', 'z', 'z'),
 (r"\mathcal K(\v x-\v w')\cdot\mathcal K(\v w-\v z)\,K(\v x,\v y,\v z)", '2N_{c}', 'z', 'x'),
 (r"\mathcal K(\v x-\v w')\cdot\mathcal K(\v w-\v z)\,K(\v y,\v y,\v z)", '-N_{c}', 'z', 'x'),
 (r"\mathcal K(\v x-\v w)\cdot\mathcal K(\v w'-\v z)\,K(\v x,\v y,\v z)", '2N_{c}', 'x', 'z'),
 (r"\mathcal K(\v x-\v w)\cdot\mathcal K(\v w'-\v z)\,K(\v y,\v y,\v z)", '-N_{c}', 'x', 'z')]
def tr(a, b):
    return r"{\rm Tr}\Big\{\big[U^{\dagger}(\v %s)-U^{\dagger}(\v w)\big]\big[U(\v %s)-U(\v w')\big]\Big\}" % (a, b)
L = []
for k, c, a, b in rows:
    sign = '' if c.startswith('-') else '+'
    L.append(r"&+%s\notag\\" % k)
    L.append(r"&\qquad\times\Big[%s%s\,%s\Big]\notag\\" % ('' if c.startswith('-') else '', c, tr(a, b)))
L[-1] = L[-1].replace(r'\Big]\notag\\', r'\Big]\Bigg]\,,')
open(SCR + 'bfkl_singlet_rows.tex', 'w').write('\n'.join(L))
print('\n'.join(L[:4]))
# ---- verification: expand each trace into four single traces and evaluate
from lattice import Lattice
exec(open('bfkl_user_check.py').read().split('# the author')[0])
body = ''
for k, c, a, b in rows:
    kk = k.replace(r'\v ', '').replace(r'\mathcal K', r'\mathcal{K}')
    kk = re.sub(r"K\((\w'?),(\w'?),(\w'?)\)", r'K(\1,\2,\3)', kk)
    cc = c.replace('N_{c}', 'N_{c}')
    t = (r"[{\rmTr}\{U^\dagger(%s)U(%s)\}-{\rmTr}\{U^\dagger(%s)U(w')\}-{\rmTr}\{U^\dagger(w)U(%s)\}+{\rmTr}\{U^\dagger(w)U(w')\}]" % (a, b, a, b))
    body += '+' + cc + kk + t
mons = te.parse(r"\rho^{f}(x)\rho^{f}(y)[" + body + ']')
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('baryon', [1, 4, 6], 'qqq')):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    n = np.einsum('xfyf->xy', P2).real
    v = te.Evaluator(lat, P2=P2).total(mons, ['x', 'y', 'z', 'w', "w'"], [('w', 1), ("w'", -1)])
    print(f'{kind}: explicit-trace form {v.real:+.10e}   verified numpy form {BFKL_singlet(n).real:+.10e}')
