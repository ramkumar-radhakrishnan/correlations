"""4rho.tex: do the four-Wilson-line rho^4 terms (eqs. at L75 and L81) vanish once the rho's are
symmetrised?  Symmetric <rho rho rho rho> is spanned by classical (commuting) fields v^a(x), so we
evaluate with rho -> v for several random complex v.  Also checks L75 == L81 (the simplification)."""
import re, string, numpy as np, opt_einsum as oe
import texeval as te, usertex as ut
from lattice import Lattice
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
lat = Lattice(L=3, N=3, seed=3); rng = np.random.default_rng(1)

def classical(mons, integ, phase, v):
    tot = 0
    for coef, factors in mons:
        letters = iter(string.ascii_letters); names = {}
        L = lambda n: names.setdefault(n, next(letters))
        ops, arrs, nc = [], [], 1.0
        for fac in factors:
            k = fac[0]
            if k == 'NC': nc *= lat.N
            elif k == 'KDOT':
                (a, b), (c, d) = te.split_pos(fac[1][0]), te.split_pos(fac[1][1]); vv = ('vec', len(ops))
                ops += [['p'+a, 'p'+b, vv], ['p'+c, 'p'+d, vv]]; arrs += [lat.KV, lat.KV]
            elif k == 'INV2':
                a, b = te.split_pos(fac[1][0]); ops.append(['p'+a, 'p'+b]); arrs.append(lat.INV2)
            elif k == 'F':
                ops.append(['c'+q for q in te.split_idx(fac[1][0])]); arrs.append(lat.f)
            elif k == 'U':
                ops.append(['p'+fac[1][1]] + ['c'+q for q in te.split_idx(fac[1][0])]); arrs.append(lat.U)
            elif k == 'RHO':
                ops.append(['p'+fac[1][1], 'c'+te.split_idx(fac[1][0])[0]]); arrs.append(v)
            else: raise ValueError(k)
        for pos, s in phase:
            ops.append(['p'+pos]); arrs.append(lat.ph if s > 0 else lat.ph.conj())
        used = {q for o in ops for q in o if isinstance(q, str) and q.startswith('p')}
        miss = [p for p in integ if 'p'+p not in used]
        sub = ','.join(''.join(L(q) for q in o) for o in ops) + '->'
        tot += coef * nc * oe.contract(sub, *arrs) * lat.S ** len(miss)
    return tot

src = open(UP + 'a048ff1d-4rho.tex').read().replace(r'^{\prime}', "'")
blocks = dict(ut.live_blocks.__wrapped__(src) if hasattr(ut.live_blocks, '__wrapped__') else
              [(src[:m.start()].count('\n')+1, m.group(1)) for m in re.finditer(r'(?m)^[^%\n]*\\begin\{align\}(.*?)\\end\{align\}', src, re.S)])
FR = re.compile(r"\\frac\{\(([^()]*)\)\\cdot\s*\(([^()]*)\)\}\{\(\1\)\^\{2\}\s*\(\2\)\^\{2\}\}")
def kernel_and_rho(b):
    k = FR.findall(b)[:2]
    rho = "".join(re.findall(r"\\rho\^\{[^}]*\}\([^()]*\)", b)[:4])
    return ''.join(r'\mathcal{K}(%s)\cdot\mathcal{K}(%s)' % kk for kk in k) + rho
def ubrackets(b):
    return re.findall(r'\\bigg\[(.*?)\\bigg\]', b, re.S)
INT = ['x', 'y', 'z', 'u', "x'", 'w', "w'"]; PH = [("w'", 1), ('w', -1)]
for l in (75, 81):
    b = blocks[l]
    body = kernel_and_rho(b) + '[' + '+'.join('[' + u + ']' for u in ubrackets(b)) + ']'
    mons = te.parse(body)
    vals = [classical(mons, INT, PH, rng.normal(size=(lat.S, lat.NA)) + 1j*rng.normal(size=(lat.S, lat.NA))) for _ in range(3)]
    print(f'L{l}: {len(ubrackets(b))} U-brackets, {len(mons)} monomials; symmetric-rho values:', ['%+.2e%+.2ei' % (z.real, z.imag) for z in vals])
# scale: one monomial alone
mons = te.parse(kernel_and_rho(blocks[81]) + '[' + ubrackets(blocks[81])[0].split('+2')[0] + ']')
print('scale of a single monomial:', abs(classical(mons[:1], INT, PH, rng.normal(size=(lat.S, lat.NA)))))
