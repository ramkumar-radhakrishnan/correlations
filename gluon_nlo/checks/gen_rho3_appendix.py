"""Generate the twelve cancellation brackets of Evolution_three_rho.tex in paper notation (operator
order and anticommutators as written) and verify the generated text against the source with ordered
(non-symmetric) charges and with symmetric charges."""
import re, numpy as np
import texeval as te, usertex as ut
from lattice import Lattice
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
blocks = [(l, b) for l, b in ut.live_blocks(UP + 'b89c4477-Evolution_three_rho.tex') if l >= 253]
order = [256, 261, 267, 274, 279, 285, 290, 294, 299, 304, 312, 308]       # beta': 2, 3, 4 WL
B = dict(blocks)
def inner(b):
    b = b[b.index(r'\times') :]
    b = b[b.index(r'\Bigg[') + 6 : b.rindex(r'\Bigg]')]
    b = ut.strip_color(b)
    b = re.sub(r'\\notag|\\nonumber|\\\\|&', ' ', b)
    b = b.replace(r'\,', ' ')
    b = re.sub(r'\s+', '', b)
    b = b.replace('U^', 'U^')
    return b
def split_terms(s):
    s = s.replace(r'\big\{', '\x01').replace(r'\big\}', '\x02')
    terms, depth, cur = [], 0, ''
    for ch in s:
        if ch in '{\x01': depth += 1
        if ch in '}\x02': depth -= 1
        if ch in '+-' and depth == 0 and cur:
            terms.append(cur); cur = ''
        cur += ch
    terms.append(cur)
    out = []
    for t in terms:
        t = t.replace('\x01', r'\big\{').replace('\x02', r'\big\}')
        if t[0] not in '+-': t = '+' + t
        t = re.sub(r"\(([a-z]'?)\)", lambda m: r'(\v ' + m.group(1) + ')', t)
        t = re.sub(r'^([+-])2', r'\g<1>2\\,', t)
        t = t.replace(r'\frac{1}{2}', r'\frac{1}{2}\,')
        out.append(t)
    return out
gen = {}
for l in order:
    terms = split_terms(inner(B[l]))
    lines, cur = [], ''
    for t in terms:
        if cur and len(cur) + len(t) > 150:
            lines.append(cur); cur = ''
        cur += t
    lines.append(cur)
    if lines[0].startswith('+'): lines[0] = lines[0][1:]
    gen[l] = lines
# ---- verification
lat = Lattice(L=3, N=3, seed=3); S, NA = lat.S, lat.NA
src = open('rho3_user_cancel.py').read()
ns = {}; exec(src[src.index('def charges'):src.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': NA, 'rng': np.random.default_rng(5)}, ns)
rho = ns['charges']([1, 4, 6], 'qqq'); psi = ns['state'](rho, True); P2, P3 = ns['correlators'](rho, psi)
v = np.random.default_rng(1).normal(size=(S, NA)); P3s = np.einsum('ua,vb,sc->uavbsc', v, v, v)
INT = ['x', 'y', 'z', "x'", 'w', "w'"]; PH = [("w'", 1), ('w', -1)]
KER = {256: 'x', 261: 'x', 267: 'x'}
ok = True
for l in order:
    u = KER.get(l, "x'")
    body = r"f^{abc}\mathcal{K}(x'-w')\cdot\mathcal{K}(x-w)\mathcal{K}(%s-z)\cdot\mathcal{K}(y-z)[" % u + ''.join(gen[l]).replace(r'\v ', '') + ']'
    body = ut.ANTI.sub(r'[\1\2+\2\1]', body.replace(r'\frac{1}{2}', '0.5'))
    mons = te.parse(body)
    for P, tag in ((P3, 'ordered'), (P3s, 'symmetric')):
        ev = te.Evaluator(lat, P3=P)
        g = 1j * ev.total(mons, INT, PH)
        s_, _ = ut.evaluate(ev, B[l], INT)
        if abs(g - s_) > 1e-9 * max(1, abs(s_)): ok = False; print('MISMATCH', l, tag, g, s_)
print('generated == source for all blocks (ordered and symmetric charges):', ok)
import json; json.dump(gen, open('rho3_blocks_generated.json', 'w'), indent=0)
for l in order: print(l, len(gen[l]), 'lines')
# ---- worked example: X_alpha^(2) (ordered, baryon) == commutator remainder, eq:app3a2rem
ev = te.Evaluator(lat, P2=P2, P3=P3)
blk, _ = ut.evaluate(ev, B[256], INT)
rem = te.parse(r"f^{abc}\mathcal{K}(x'-w')\cdot\mathcal{K}(x-w)\mathcal{K}(x-z)\cdot\mathcal{K}(x'-z)"
               r"[0.5f^{adg}U^{ed}(w')U^{eb}(w)+f^{eag}U^{de}(x')U^{db}(w)]\rho^{g}(x')\rho^{c}(x)")
rv = (1j) * (1j) * ev.total(rem, ['x', 'z', "x'", 'w', "w'"], PH)
print('X_alpha^(2) block (ordered):', blk, '  remainder formula:', rv)
