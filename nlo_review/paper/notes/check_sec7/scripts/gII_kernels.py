#!/usr/bin/env python3
# gII_kernels.py -- transverse kernels of Group II term I in the draft (Single_gluon_production_at_NLO_1.pdf,
# Eqs. (7.17)-(7.30), (7.34), (7.45)), transcribed by hand from the PDF, compared numerically with the verified
# kernels of nlo_review/paper/jhep_final/rows/K-*.tex (converted from TeX automatically); behaviour on the
# surfaces where the denominators vanish.
# Run: python3 -I gII_kernels.py
import os, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = os.path.join(HERE, '..', '..', '..', 'jhep_final', 'rows')
rng = np.random.default_rng(7)

def K(v): return v / (v @ v)
def sq(v): return v @ v
log = np.log

# ---------- automatic TeX -> python conversion of the verified kernels ----------
def frac(s):
    while r'\frac' in s:
        i = s.index(r'\frac'); j = i + 5
        def grp(j):
            assert s[j] == '{', s[j:j + 20]
            d = 0; k = j
            while True:
                if s[k] == '{': d += 1
                elif s[k] == '}':
                    d -= 1
                    if d == 0: return s[j + 1:k], k + 1
                k += 1
        a, j = grp(j); b, j = grp(j)
        s = s[:i] + '((' + a + ')/(' + b + '))' + s[j:]
    return s

def tex2py(t):
    t = t[t.index(r'\equiv') + len(r'\equiv'):]
    t = t[:t.rindex(r'\end{align}')] if r'\end{align}' in t else t
    for a, b in ((r'\notag', ' '), ('&', ' '), (r'\\', ' '), (r'\quad', ' '), (r'\Kv', 'K'), (r'\mathcal{K}', 'K'),
                 ("^{\\prime}", 'p'), ("'", 'p'), (r'\left[', '('), (r'\right]', ')'), (r'\Bigg[', '('), (r'\Bigg]', ')'),
                 (r'\bigg[', '('), (r'\bigg]', ')'), (r'\big[', '('), (r'\big]', ')'), (r'\bigg\{', '('), (r'\bigg\}', ')'),
                 (r'\Big[', '('), (r'\Big]', ')'), (r'\log', ' log'), (r'\cdot', '@'), (r'\times', '*'), (r'\,', ' ')):
        t = t.replace(a, b)
    t = frac(t)
    t = t.strip().rstrip(',').rstrip('.').strip()
    t = re.sub(r'(\([^()]*\))\^\{2\}', r'sq\1', t)
    assert '\\' not in t and '{' not in t, t[:200]
    # implicit multiplication
    toks = re.findall(r'sq\(|K\(|log\(|[A-Za-z]+|\d+\.?\d*|[()+\-*/@]', t)
    out = []
    for tk in toks:
        if out:
            L = out[-1]
            left_atom = L == ')' or re.fullmatch(r'[A-Za-z]+|\d+\.?\d*', L)
            right_atom = tk in ('(', 'sq(', 'K(', 'log(') or re.fullmatch(r'[A-Za-z]+|\d+\.?\d*', tk)
            if left_atom and right_atom: out.append('*')
        out.append(tk)
    return ''.join(out)

def load(name):
    t = open(os.path.join(ROWS, name)).read()
    return eval('lambda x,y,z,w,xp,wp: ' + tex2py(t))

ref = {k: load(f) for k, f in (('K1', 'K-1_rm_II_I.tex'), ('K2', 'K-2_rm_II_I.tex'), ('a', 'K-rm_quad_a_rm_II_I.tex'),
                               ('b', 'K-rm_quad_b_rm_II_I.tex'), ('c', 'K-rm_quad_c_rm_II_I.tex'),
                               ('d', 'K-rm_quad_d_rm_II_I.tex'), ('III', 'K-rm_III_II.tex'))}

# ---------- the draft, transcribed by hand from the PDF (pages 50-56, 57, 65) ----------
def draft_K1(x, y, z, w, xp, wp):       # (7.17) = (7.18) = (7.45) = (7.46) kernel, without the prefactor
    return log(sq(x - z) / sq(x - w)) * (K(xp - wp) @ K(y - z) / (2 * sq(z - w))
            + K(xp - wp) @ K(z - w) * K(y - z) @ K(x - z) - K(xp - wp) @ K(x - w) * K(y - z) @ K(x - z)
            - K(xp - wp) @ K(x - w) * K(y - z) @ K(z - w))
def draft_K1b(x, y, z, w, xp, wp):      # (7.19) = (7.20)
    return log(sq(x - z) / sq(x - wp)) * (K(xp - w) @ K(y - z) / (2 * sq(z - wp))
            + K(xp - w) @ K(z - wp) * K(y - z) @ K(x - z) - K(xp - w) @ K(x - wp) * K(y - z) @ K(x - z)
            - K(xp - w) @ K(x - wp) * K(y - z) @ K(z - wp))
def draft_K3(x, y, z, w, xp, wp):       # (7.34) = (7.35)
    return log(sq(x - z) / sq(x - w)) * (K(xp - wp) @ K(y - z) / (2 * sq(z - w))
            + K(x - z) @ K(y - z) * K(z - w) @ K(xp - wp) - K(x - w) @ K(xp - wp) * K(z - w) @ K(y - z)
            - K(x - z) @ K(y - z) * K(x - w) @ K(xp - wp))
def Dden(x, z, w, xp, wp): return sq(xp - wp) * sq(x - z) - sq(x - w) * sq(xp - z)
def Nab(x, z, w, xp, wp):               # bracket of (7.21) = (7.22) = (7.26) = (7.27)
    return ((x - w) @ K(z - wp) * (xp - z) @ K(z - w) - 0.5 * (x - w) @ K(xp - wp) * K(z - w) @ (xp - z)
            + 0.5 * K(x - z) @ (xp - z) * (x - w) @ K(z - wp) - 0.25 * (xp - z) @ K(x - z) * K(xp - wp) @ (x - w)
            + (xp - wp) @ K(z - w) * (x - z) @ K(z - wp) + 0.5 * (xp - wp) @ K(z - w) * (x - z) @ K(xp - z)
            - 0.5 * (x - z) @ K(z - wp) * (xp - wp) @ K(x - w) - 0.25 * (xp - wp) @ K(x - w) * (x - z) @ K(xp - z))
def Nc(x, z, w, xp, wp):                # bracket of (7.23) = (7.28)
    A = sq(x - z); B = sq(x - w); Ap = sq(xp - z); Bp = sq(xp - wp); zw = sq(z - w); zwp = sq(z - wp)
    t1 = -(A / B) * ((xp - wp) @ (x - w) * (z - w) @ (z - wp) / (zw * zwp)
                     + (xp - wp) @ (x - w) * (xp - z) @ (z - w) / (2 * zw * Ap)
                     + (x - w) @ (xp - wp) * (x - z) @ (z - wp) / (2 * A * zwp)
                     + (x - z) @ (xp - z) * (xp - wp) @ (x - w) / (4 * A * Ap))
    t2 = -(B / A) * ((xp - z) @ (x - z) * (z - w) @ (z - wp) / (zw * zwp)
                     - (xp - z) @ (x - z) * (xp - wp) @ (z - w) / (2 * zw * Bp)
                     - (x - w) @ (z - wp) * (x - z) @ (xp - z) / (2 * B * zwp)
                     + (x - z) @ (xp - z) * (xp - wp) @ (x - w) / (4 * B * Bp))
    t3 = 1 / (A - B) * (A * ((x - w) @ (z - w) * (Ap - Bp) / (2 * zw * zwp) + (x - z) @ (x - w) * (Ap - Bp) / (4 * A * zwp)
                             + (xp - wp) @ (z - wp) * (A - B) / (2 * zw * zwp) + (xp - z) @ (xp - wp) * (A - B) / (4 * zw * Ap))
                        - B * ((x - z) @ (z - w) * (Ap - Bp) / (2 * zw * zwp) - (x - z) @ (x - w) * (Ap - Bp) / (4 * B * zwp)
                               + (xp - z) @ (z - wp) * (A - B) / (2 * zw * zwp) - (xp - z) @ (xp - wp) * (A - B) / (4 * zw * Bp)))
    t4 = -0.5 * A * B * (Ap - Bp) / (zw * zwp * (A - B))
    return t1 + t2 + t3 + t4
def Nd(x, z, w, xp, wp):                # bracket of (7.24) = (7.29)
    A = sq(x - z); B = sq(x - w); Ap = sq(xp - z); Bp = sq(xp - wp); zw = sq(z - w); zwp = sq(z - wp)
    t1 = (Ap / Bp) * ((xp - wp) @ (x - w) * K(z - w) @ K(z - wp) + 0.5 * (xp - wp) @ (x - w) * K(xp - z) @ K(z - w)
                      + 0.5 * (x - w) @ (xp - wp) * K(x - z) @ K(z - wp) + 0.25 * K(x - z) @ K(xp - z) * (xp - wp) @ (x - w))
    t2 = (Bp / Ap) * ((xp - z) @ (x - z) * K(z - w) @ K(z - wp) - 0.5 * (xp - z) @ (x - z) * K(xp - wp) @ K(z - w)
                      - 0.5 * K(x - w) @ K(z - wp) * (x - z) @ (xp - z) + 0.25 * (x - z) @ (xp - z) * K(xp - wp) @ K(x - w))
    t3 = 1 / (Bp - Ap) * (Ap * ((x - w) @ K(z - w) * (Ap - Bp) / (2 * zwp) + (x - w) @ K(x - z) * (Ap - Bp) / (4 * zwp)
                                + (xp - wp) @ K(z - wp) * (A - B) / (2 * zw) + (xp - wp) @ K(xp - z) * (A - B) / (4 * zw))
                          - Bp * ((x - z) @ K(z - w) * (Ap - Bp) / (2 * zwp) - (x - z) @ K(x - w) * (Ap - Bp) / (4 * zwp)
                                  + (xp - z) @ K(z - wp) * (A - B) / (2 * zw) - (xp - z) @ K(xp - wp) * (A - B) / (4 * zw)))
    t4 = 0.5 * Bp * Ap * (A - B) / (zw * zwp * (Ap - Bp))
    return t1 + t2 + t3 + t4
def draft_quad(x, z, w, xp, wp):
    """the five terms (7.21)-(7.25) [= (7.26)-(7.30)] in units of g^4/(8 pi^5) /((2pi)^3 k^+), common colour factor"""
    D = Dden(x, z, w, xp, wp)
    c = log(sq(x - z) / sq(xp - z)) / D * Nab(x, z, w, xp, wp)
    d = -log(sq(x - w) / sq(xp - wp)) / D * Nab(x, z, w, xp, wp)
    e = log(sq(x - z) / sq(x - w)) / D * Nc(x, z, w, xp, wp)
    f = log(sq(xp - z) / sq(xp - wp)) / D * Nd(x, z, w, xp, wp)
    g = -0.5 / (sq(z - w) * sq(z - wp))
    return c, d, e, f, g

def rnd(): return rng.normal(size=2) * rng.choice([0.3, 1, 3])

def main():
    worst = {}
    def rec(k, a, b):
        worst[k] = max(worst.get(k, 0), abs(a - b) / max(abs(a), abs(b), 1e-300))
    for _ in range(4000):
        x, y, z, w, xp, wp = (rnd() for _ in range(6))
        rec('(7.17) kernel  vs jhep -K^(1)', draft_K1(x, y, z, w, xp, wp), -ref['K1'](x, y, z, w, xp, wp))
        rec('(7.19) kernel  vs jhep +K^(2)', draft_K1b(x, y, z, w, xp, wp), ref['K2'](x, y, z, w, xp, wp))
        rec('(7.34) kernel  vs jhep K_III.II', draft_K3(x, y, z, w, xp, wp), ref['III'](x, y, z, w, xp, wp))
        rec('(7.34) kernel  vs (7.17) kernel', draft_K3(x, y, z, w, xp, wp), draft_K1(x, y, z, w, xp, wp))
        rec('(7.19) kernel  vs (7.17) kernel with w<->w\'', draft_K1b(x, y, z, w, xp, wp), draft_K1(x, y, z, wp, xp, w))
        c, d, e, f, g = draft_quad(x, z, w, xp, wp)
        rec('(7.21) kernel  vs jhep K^quad,a', c, ref['a'](x, y, z, w, xp, wp))
        rec('(7.22) kernel  vs jhep -K^quad,b', d, -ref['b'](x, y, z, w, xp, wp))
        rec('(7.23) kernel  vs jhep K^quad,c', e, ref['c'](x, y, z, w, xp, wp))
        rec('(7.24) kernel  vs jhep K^quad,d', f, ref['d'](x, y, z, w, xp, wp))
    for k, v in worst.items(): print('%-48s max rel. dev. %.1e' % (k, v))
    # --- denominators: approach the surfaces along a line in w'
    print('\nApproach to the surfaces (x\'-w\')^2 (x-z)^2 = (x-w)^2 (x\'-z)^2 [D=0], (x-z)^2=(x-w)^2, (x\'-z)^2=(x\'-w\')^2:')
    from scipy.optimize import brentq
    x, z, w, xp = (np.array(v) for v in ([0.0, 0.0], [1.0, 0.3], [-0.4, 0.9], [0.2, -0.7]))
    dirn = np.array([0.6, 0.8])
    wp0 = np.array([0.5, 0.5])
    s0 = brentq(lambda s: Dden(x, z, w, xp, wp0 + s * dirn), -1.1, 0.0)
    print('  D=0 at w\' = w\'_0 + s0 dir, s0 = %.6f' % s0)
    for eps in (1e-2, 1e-4, 1e-6):
        vals = draft_quad(x, z, w, xp, wp0 + (s0 + eps) * dirn)
        print('  eps=%.0e: c=%+.3e d=%+.3e c+d=%+.6f | e=%+.3e f=%+.3e e+f=%+.6f' % (eps, vals[0], vals[1], vals[0] + vals[1], vals[2], vals[3], vals[2] + vals[3]))
    # (x-z)^2 = (x-w)^2 : move w on the circle |x-w| = |x-z|
    r = np.sqrt(sq(x - z)); wp = np.array([0.5, 0.5])
    for eps in (1e-2, 1e-4, 1e-6):
        wc = x + (r + eps) * np.array([np.cos(2.0), np.sin(2.0)])
        vals = draft_quad(x, z, wc, xp, wp)
        print('  (x-z)^2-(x-w)^2 -> 0, eps=%.0e: e=%+.8f (term (7.23) alone)' % (eps, vals[2]))
    rp = np.sqrt(sq(xp - z)); w = np.array([-0.4, 0.9])
    for eps in (1e-2, 1e-4, 1e-6):
        wpc = xp + (rp + eps) * np.array([np.cos(0.7), np.sin(0.7)])
        vals = draft_quad(x, z, w, xp, wpc)
        print('  (x\'-z)^2-(x\'-w\')^2 -> 0, eps=%.0e: f=%+.8f (term (7.24) alone)' % (eps, vals[3]))

if __name__ == '__main__':
    main()

def on_surface():
    """N_c + N_d on the surface D = 0 (random points), and N_ab there (no zero needed: log ratio of 1c+1d vanishes)"""
    from scipy.optimize import brentq
    mx = 0; scale = 0
    for _ in range(200):
        x, z, w, xp, wp0 = (rnd() for _ in range(5))
        dirn = rng.normal(size=2); dirn /= np.linalg.norm(dirn)
        ss = np.linspace(-4, 4, 801); vals = [Dden(x, z, w, xp, wp0 + s * dirn) for s in ss]
        idx = [i for i in range(800) if vals[i] * vals[i + 1] < 0]
        if not idx: continue
        i = idx[0]; s0 = brentq(lambda s: Dden(x, z, w, xp, wp0 + s * dirn), ss[i], ss[i + 1], xtol=1e-15)
        wp = wp0 + s0 * dirn
        a, b = Nc(x, z, w, xp, wp), Nd(x, z, w, xp, wp)
        mx = max(mx, abs(a + b) / max(abs(a), abs(b))); scale = max(scale, abs(a))
    print('N_c + N_d on D=0 (200 random points): max |N_c+N_d|/max(|N_c|,|N_d|) = %.1e' % mx)
on_surface()
