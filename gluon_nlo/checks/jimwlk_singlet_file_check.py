"""The JIMWLK singlet (trace) form as written in paper/bfkl_jimwlk_section.tex == Final_terms block == -H O_LO."""
import re, numpy as np
import texeval as te, usertex as ut
from lattice import Lattice
s = open('../paper/bfkl_jimwlk_section.tex').read()
eq = re.search(r'\\label\{eq:JIMWLKsinglet\}(.*?)\\end\{align\}', s, re.S).group(1)
eq = eq.replace(r'\v ', '').replace(r'\Bigg]\,.', r'\Bigg]')
eq = eq.replace(r'\notag', ' ').replace('\\\\', ' ').replace('&', ' ').replace(r'\times', ' ').replace(r'\quad', ' ')
body = eq[eq.index(r'\Bigg[') + 6: eq.rindex(r'\Bigg]')]
body = r'\rho^{f}(x)\rho^{f}(y)[' + body + ']'
mine = te.parse(body)
fin = open('/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/4e55063f-Final_terms.tex').read()
blk = re.findall(r'\\begin\{align\}(.*?)\\end\{align\}', fin, re.S)[6]
src = te.parse(te.singlet_body(blk))
lat = Lattice(L=3, N=3, seed=5); S, NA = lat.S, lat.NA
code = open('rho3_user_cancel.py').read(); ns = {}
exec(code[code.index('def charges'):code.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': NA, 'rng': np.random.default_rng(2)}, ns)
INT = ['x', 'y', 'z', 'w', "w'"]; PH = [('w', 1), ("w'", -1)]
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('baryon', [1, 4, 6], 'qqq')):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    ev = te.Evaluator(lat, P2=P2)
    print(kind, 'file:', ev.total(mine, INT, PH), ' Final_terms:', ev.total(src, INT, PH))
