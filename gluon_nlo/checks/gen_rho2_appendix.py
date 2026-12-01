"""Generate the appendix list of quadratic ln(k+/Lambda) terms from Evolution_JIMWLK__terms.tex
(genuine terms, remainders of the quartic and of the cubic terms) in paper notation, and verify:
generated text == source block by block, and the total == -H_JIMWLK O_LO (colour-singlet projectiles)."""
import re, numpy as np
import texeval as te, usertex as ut
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
B = dict(ut.live_blocks(UP + '7f57826b-Evolution_JIMWLK__terms.tex'))
GEN = [(41, 'Group I, Row II'), (66, 'Group I, Row V'), (93, None), (111, None), (137, None),
       (157, 'Group II, Row I'), (181, 'Group II, Row IV'), (205, 'Group III, Row III')]
F4 = [(230, None), (252, None)]
F3 = [(290, 'Group I, Row II'), (316, 'Group I, Row III'), (339, None), (367, 'Group I, Row IV'), (403, None),
      (418, 'Group I, Row V'), (438, 'Group II, Row I'), (480, 'Group III, Row I'), (512, None),
      (531, 'Group III, Row II'), (567, None), (581, 'Group III, Row III'), (602, 'Group III, Row V'),
      (629, 'Group III, Row VI')]
def body(b):
    m = re.search(r"e\^\{-ik\\?c?d?o?t?\s*\(w(\^\{\\prime\}|')-w\)\}", b); b = b[m.end():]
    b = b[b.index(r'\Bigg[') + 6: b.rindex(r'\Bigg]')]
    b = re.sub(r'\\notag|\\\\|&', ' ', b)
    return re.sub(r'\s+', '', b)
def terms(s):
    out, d, cur = [], 0, ''
    for ch in s:
        if ch in '{(': d += 1
        if ch in '})': d -= 1
        if ch in '+-' and d == 0 and cur:
            out.append(cur); cur = ''
        cur += ch
    out.append(cur)
    return [t if t[0] in '+-' else '+' + t for t in out if t]
def vpos(t):
    t = re.sub(r"\(([a-z]'?)-([a-z]'?)\)", r'(\\v \1-\\v \2)', t)
    t = re.sub(r"\(([a-z]'?)\)", r'(\\v \1)', t)
    return t.replace(r'\mathcal{K}', r'\mathcal K')
def eqn(l, label):
    ts = [vpos(t) for t in terms(body(B[l]))]
    ts[0] = ts[0][1:] if ts[0].startswith('+') else ts[0]
    lines = [('&' if i == 0 else '&') + t + (r'\notag\\' if i < len(ts) - 1 else r'\,.') for i, t in enumerate(ts)]
    return '\\begin{align}\\label{%s}\nT_{%s}=\\ ' % (label, label.split(':')[1]) + '\n'.join(lines) + '\n\\end{align}\n', len(ts)
# ---- verification against the source
from lattice import Lattice
lat = Lattice(L=3, N=3, seed=3); S, NA = lat.S, lat.NA
src = open('rho3_user_cancel.py').read(); ns = {}
exec(src[src.index('def charges'):src.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': NA, 'rng': np.random.default_rng(5)}, ns)
_cj = open('check_jimwlk.py').read(); exec(_cj[_cj.index('def lo_G'):_cj.index('for N in (2, 3):')])
INT = ['x', "x'", 'z', 'w', "w'"]; PH = [("w'", 1), ('w', -1)]
def gen_val(ev, l):
    tex, _ = eqn(l, 'eq:tmp')
    b = tex.split('=\\ ', 1)[1].rsplit('\\end{align}', 1)[0].replace(r'\v ', '').replace(r'\,.', '')
    b = re.sub(r'\\frac\{(\d+)\}\{(\d+)\}(?!\})', lambda m: repr(int(m.group(1))/int(m.group(2))), b)
    return ev.total(te.parse('[' + b + ']'), INT, PH)
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('baryon', [1, 4, 6], 'qqq')):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    ev = te.Evaluator(lat, P2=P2)
    tot = 0; ok = True
    for l, _ in GEN + F4 + F3:
        g = gen_val(ev, l); s_, _ = ut.evaluate(ev, B[l], INT); tot += g
        ok &= abs(g - s_) < 1e-9 * max(1, abs(s_))
    print(f'{kind}: generated == source: {ok};  sum of all quadratic terms = {tot.real:+.10e}{tot.imag:+.1e}i;  -H O_LO = {minus_H_on_LO(lat, P2).real:+.10e}')
# ---- write the LaTeX pieces
out = {}
for grp, lst, pre in (('gen', GEN, 'g'), ('f4', F4, 'f'), ('f3', F3, 't')):
    pieces, n = [], 0
    for i, (l, head) in enumerate(lst):
        tex, k = eqn(l, 'eq:app2%s%d' % (pre, i + 1)); n += k
        pieces.append((head, tex))
    out[grp] = (pieces, n)
import pickle; pickle.dump(out, open('rho2_appendix_pieces.pkl', 'wb'))
print({g: n for g, (p, n) in out.items()})
