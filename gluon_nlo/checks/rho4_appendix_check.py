"""Checks behind Appendix app:rho4 (four-rho cancellation), using the author's 4rho.tex verbatim.
Symmetrised charges are represented by a real classical field v^a(x) (hermitian charges -> real),
so the complex conjugate of a term is the complex conjugate of its value."""
import re, string, numpy as np, opt_einsum as oe
import texeval as te, usertex  # usertex: float coefficients
from lattice import Lattice
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
lat = Lattice(L=3, N=3, seed=3); rng = np.random.default_rng(2)
INT = ['x', 'y', 'z', 'u', "x'", 'w', "w'"]; PH = [("w'", 1), ('w', -1)]
src = open(UP + 'a048ff1d-4rho.tex').read().replace(r'^{\prime}', "'")
blocks = {src[:m.start()].count('\n') + 1: m.group(1)
          for m in re.finditer(r'(?m)^[^%\n]*\\begin\{align\}(.*?)\\end\{align\}', src, re.S)}
PREF = re.compile(r"\\frac\{1\}\{\(2\\pi\)\^\{3\}\}\\frac\{g\^\{4\}\}\{8\\pi\^\{3\}\}\\frac\{1\}\{2\\pi\^\{2\}\} \\frac\{1\}\{k\^\{\+\}\}.*?\\frac\{\(x-z\)\\cdot \(y-z\)\}\{\(x-z\)\^\{2\}\(y-z\)\^\{2\}\}", re.S)
KER = r"\mathcal{K}(x'-w')\cdot\mathcal{K}(u-w)\mathcal{K}(x-z)\cdot\mathcal{K}(y-z)"
ANTI = re.compile(r"\\\{(\\rho\^\{[a-z]'?\}\([^()]*\)),(\\rho\^\{[a-z]'?\}\([^()]*\))\\\}")
def prep(t):
    t = t.replace(r'\notag', ' ').replace('\\\\', ' ').replace('&', ' ').replace(r'\times', ' ')
    t = t.replace(r'\bigg(', '[').replace(r'\bigg)', ']').replace(r'\frac{1}{2}', '0.5')
    t = ANTI.sub(r'[\1\2+\2\1]', t)
    return t
def classical(mons, v):
    tot = 0
    for coef, fac in mons:
        letters = iter(string.ascii_letters); names = {}
        L = lambda q: names.setdefault(q, next(letters))
        ops, arrs = [], []
        for f in fac:
            k = f[0]
            if k == 'KDOT':
                (a, b), (c, d) = te.split_pos(f[1][0]), te.split_pos(f[1][1]); vv = ('vec', len(ops))
                ops += [['p'+a, 'p'+b, vv], ['p'+c, 'p'+d, vv]]; arrs += [lat.KV, lat.KV]
            elif k == 'U': ops.append(['p'+f[1][1]] + ['c'+q for q in te.split_idx(f[1][0])]); arrs.append(lat.U)
            elif k == 'RHO': ops.append(['p'+f[1][1], 'c'+te.split_idx(f[1][0])[0]]); arrs.append(v)
            else: raise ValueError(k)
        for pos, sg in PH: ops.append(['p'+pos]); arrs.append(lat.ph if sg > 0 else lat.ph.conj())
        used = {q for o in ops for q in o if isinstance(q, str) and q.startswith('p')}
        miss = [p for p in INT if 'p'+p not in used]
        tot += coef * oe.contract(','.join(''.join(L(q) for q in o) for o in ops) + '->', *arrs) * lat.S ** len(miss)
    return tot
nU = lambda m: sum(1 for f in m[1] if f[0] == 'U')
# ---- eq:4rho: three parts (Group I with c.c., Group II, Group III with c.c.)
b = blocks[64]
parts = PREF.split(b)[1:]
assert len(parts) == 3
bodies = []
for p in parts:
    p = p[p.index(r'\Bigg\{') + 7:]
    p = p[:p.index(r'\Bigg\}+\rm{c.c}')] if r'\Bigg\}+\rm{c.c}' in p else p[:p.rindex(r'\Bigg\}')]
    bodies.append(te.parse(KER + '[' + prep(p) + ']'))
cc = [True, False, True]
v = rng.normal(size=(lat.S, lat.NA))
def val(sel):
    t = 0
    for mons, c in zip(bodies, cc):
        m = [x for x in mons if sel(x)]
        z = classical(m, v); t += 2 * z.real if c else z
    return t
scale = max(abs(classical([m], v)) for m in bodies[0][:5])
print('scale of a single term          :', f'{scale:.3e}')
print('eq:4rho total, symmetric charges :', val(lambda m: True))
for n in (2, 3, 4, 5, 6):
    print(f'  monomials with {n} Wilson lines  :', val(lambda m, n=n: nU(m) == n))
def blockval(l):
    bb = blocks[l]
    ker_rho = KER + ''.join(re.findall(r"\\rho\^\{[^}]*\}\([^()]*\)", bb)[:4])
    us = re.findall(r'\\bigg\[(.*?)\\bigg\]', bb, re.S)
    return classical(te.parse(ker_rho + '[' + '+'.join('[' + prep(u) + ']' for u in us) + ']'), v)
print('two-Wilson-line block (L71)      :', blockval(71))
print('four-Wilson-line block raw (L75) :', blockval(75))
print('four-Wilson-line simplified (L81):', blockval(81))
print('--- per part (c.c. included for I and III) ---')
for i, (mons, c) in enumerate(zip(bodies, cc)):
    for n in (2, 4, 6):
        z = classical([m for m in mons if nU(m) == n], v)
        print(f'  part {i+1}, {n} WL: {(2*z.real if c else z):+.6e}')
