# d1_integrands.py -- integrand-level comparison: our LCPT diagrams for the two-rho part of A^(3)_2
# (matrix elements of jhep_final app_states.tex, series Eq. (pt3)) against DKL arXiv:2412.05085 Eq. (4.5),
# psi^3..psi^7, at fixed p^+, k^+, p, k.  Dictionary: f_n = - g^3 sqrt(k^+)/(32 pi^{9/2}) psi^n.
# Part S: exact (sympy, rational simplification of the difference);  Part N: numerics at random kinematics.
# Part A: DKL Appendix A identities (A.3), (A.4), (A.9) and (A.5) [with the sign F^2 -> -F^2].
# Run: python3 -I d1_integrands.py > d1_integrands.log
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, sympy as sp
from common import *

out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ------------------------------------------------------------------ Part S (sympy, exact)
kx, ky, px, py = sp.symbols('kx ky px py', real=True)
kp, pp = sp.symbols('kp pp', positive=True)
K = sp.Matrix([kx, ky]); P = sp.Matrix([px, py])
sdot = lambda a, b: (a.T * b)[0]
SE = lambda v, vp: sdot(v, v) / (2 * vp)
se = lambda v, vp: v / (4 * sp.pi ** sp.Rational(3, 2) * vp ** sp.Rational(3, 2))

def sGamma(Kv, Kp_, Pv, Pp_, Qv, Qp_):
    v1 = Pv - Qv + (Qp_ - Pp_) / Kp_ * Kv
    v2 = Kv + Qv - (Kp_ + Qp_) / Pp_ * Pv
    v3 = (Kp_ + Pp_) / Qp_ * Qv - Pv - Kv
    return lambda i, j, l: v1[i] * int(j == l) + v2[j] * int(i == l) + v3[l] * int(i == j)

def s_inst():
    return -sp.Rational(1, 2) * (pp + kp) * se(P, pp) / (2 * (2 * sp.pi) ** 3 * sp.sqrt(pp * kp) * (pp - kp) ** 2 * SE(K, kp) * SE(P, pp))
def s_pair():
    return sp.Rational(1, 2) * se(P, pp) * (kp - pp) / (2 * (2 * sp.pi) ** 3 * sp.sqrt(pp * kp) * (pp + kp) ** 2 * SE(K, kp) * (SE(K, kp) + SE(P, pp)))
def s_split():   # P^+ = pp > kp
    r, rp = P - K, pp - kp
    G = sGamma(P, pp, r, rp, K, kp); er, eP = se(r, rp), se(P, pp)
    amp = sp.Matrix([sum(G(m, j, i) * er[j] * eP[m] for m in range(2) for j in range(2)) for i in range(2)])
    return -sp.Rational(1, 2) * amp / (8 * sp.pi ** sp.Rational(3, 2) * sp.sqrt(pp * rp * kp) * SE(K, kp) * (SE(K, kp) + SE(r, rp)) * SE(P, pp))
def s_merge():   # pp < kp
    w, wp = K - P, kp - pp
    G = sGamma(K, kp, w, wp, P, pp); ew, ep = se(w, wp), se(P, pp)
    amp = sp.Matrix([sum(G(i, j, m) * ew[j] * ep[m] for m in range(2) for j in range(2)) for i in range(2)])
    return -sp.Rational(1, 2) * amp / (8 * sp.pi ** sp.Rational(3, 2) * sp.sqrt(kp * wp * pp) * SE(K, kp) * (SE(P, pp) + SE(w, wp)) * SE(P, pp))
def s_reord():
    Db = 1 / (SE(K, kp) * (SE(K, kp) + SE(P, pp)) * SE(P, pp))
    return -sp.Rational(1, 2) * Db * se(K, kp) * sdot(se(P, pp), se(P, pp))

kk, p2, kmp = sdot(K, K), sdot(P, P), K - P
d2 = sdot(kmp, kmp)
br = (-(kp + pp) / (kp - pp) ** 2 * d2 + (kk - p2) / (kp - pp) - 2 * p2 / pp) * P + 2 * (p2 / pp - sdot(P, kmp) / kp) * K
dkl = {
    3: (kp + pp) / (kp - pp) ** 2 / pp * P / (kk * p2),
    4: -(kp - pp) / (kp + pp) ** 2 * kp / pp * P / (kk * (kp * p2 + pp * kk)),
    5: 1 / (kk * p2) * kp / pp / (kp * d2 + (pp - kp) * kk) * br,
    6: 1 / (kk * p2) / (pp * d2 + (kp - pp) * p2) * br,
    7: 2 / kk / pp * K / (kp * p2 + pp * kk)}
ours = {3: s_inst(), 4: s_pair(), 5: s_split(), 6: s_merge(), 7: s_reord()}
dct = -sp.sqrt(kp) / (32 * sp.pi ** sp.Rational(9, 2))
pr('Part S: f_n - (-sqrt(k+)/(32 pi^{9/2})) psi^n_DKL, simplified (exact; no antisymmetrisation, no integration):')
for n in range(3, 8):
    diff = sp.simplify(sp.together(ours[n] - dct * dkl[n]))
    pr('  n=%d :' % n, list(diff), ('  -> IDENTICAL' if diff == sp.zeros(2, 1) else '  -> DIFFERENT'))

# ------------------------------------------------------------------ Part N (numerics)
rng = np.random.default_rng(1)
def rel(a, b): return np.linalg.norm(a - b) / max(np.linalg.norm(a), np.linalg.norm(b))
table = {}
funcs = [(3, f_inst, dkl_psi3, None), (4, f_pair, dkl_psi4, None), (5, f_split, dkl_psi5, 'p+>k+'),
         (6, f_merge, dkl_psi6, 'p+<k+'), (7, f_reord, dkl_psi7, None)]
NPT = 4000
for _ in range(NPT):
    k = rng.normal(size=2) * np.exp(rng.normal()); p = rng.normal(size=2) * np.exp(rng.normal()); kpl = np.exp(2 * rng.normal())
    for n, f, d, cond in funcs:
        for side in ['p+>k+', 'p+<k+']:
            if cond and side != cond: continue
            ppl = kpl * np.exp(rng.uniform(1e-3, 5)) if side == 'p+>k+' else kpl * np.exp(-rng.uniform(1e-3, 5))
            a = f(k, kpl, p, ppl); b = DICT(kpl) * d(k, kpl, p, ppl)
            t = table.setdefault((n, side), 0.0); table[(n, side)] = max(t, rel(a, b))
pr('Part N: %d random points per entry, k^+ = exp(2N(0,1)), p^+/k^+ = exp(+-U(0.001,5)), |k|,|p| log-normal' % NPT)
for (n, side), v in sorted(table.items()):
    pr('  psi^%d  %s : max rel. deviation |f_n - DICT psi^n|/|f_n| = %.1e' % (n, side, v))

# ------------------------------------------------------------------ Part A (DKL Appendix A, internal)
def A3(k, kp_, p, pp_):   # (A.3) = psi5 + psi3u  (p+ > k+)
    kmp = k - p
    br = (-(pp_ * dot(k, k) + kp_ * dot(p, p)) / (kp_ * (kp_ - pp_)) - 2 * dot(p, p) / pp_) * p + 2 * (dot(p, p) / pp_ - dot(p, kmp) / kp_) * k
    return 1 / (dot(k, k) * dot(p, p)) * kp_ / pp_ / (kp_ * dot(kmp, kmp) + (pp_ - kp_) * dot(k, k)) * br
def A4(k, kp_, p, pp_):   # (A.4) = psi6 + psi3d  (p+ < k+)
    kmp = k - p
    br = ((kp_ * dot(p, p) + pp_ * dot(k, k)) / (pp_ * (kp_ - pp_)) - 2 * dot(p, p) / pp_) * p + 2 * (dot(p, p) / pp_ - dot(p, kmp) / kp_) * k
    return 1 / (dot(k, k) * dot(p, p)) / (pp_ * dot(kmp, kmp) + (kp_ - pp_) * dot(p, p)) * br
def A9(k, kp_, p, pp_):
    kmp = k - p
    br = ((dot(p, p) + dot(k, k)) / (kp_ - pp_) - dot(p, p) / pp_) * p + 2 * (dot(p, p) / pp_ - dot(p, kmp) / kp_) * k
    return 1 / (dot(k, k) * dot(p, p)) / (pp_ * dot(kmp, kmp) + (kp_ - pp_) * dot(p, p)) * br
def A5(k, kp_, p, pp_):   # (A.5): psi5 after p+ -> p+ + k+, p -> k - p
    kmp = k - p
    br = 2 * (-kp_ / pp_ - dot(p, k) / dot(p, p) - dot(kmp, kmp) / dot(p, p) * pp_ / (kp_ + pp_)) * p \
        + 2 * (kp_ / pp_ + dot(p, kmp) / dot(p, p) * pp_ / kp_ + dot(p, k) / dot(p, p)) * k
    return 1 / (dot(k, k) * dot(kmp, kmp)) / (pp_ + kp_) / pp_ * kp_ * dot(p, p) / (kp_ * dot(p, p) + pp_ * dot(k, k)) * br
def A3u(k, kp_, p, pp_):  # (A.5) second line
    kmp = k - p
    return -(2 * kp_ + pp_) / pp_ ** 2 / (pp_ + kp_) / (dot(k, k) * dot(kmp, kmp)) * (k - p)
m = {'A3': 0, 'A4': 0, 'A9': 0, 'A5+': 0, 'A5-': 0, 'A3u+': 0, 'A3u-': 0}
for _ in range(2000):
    k = rng.normal(size=2); p = rng.normal(size=2); kpl = np.exp(rng.normal()); q = np.exp(rng.uniform(0.01, 3))
    up, dn = kpl * q, kpl / q
    m['A3'] = max(m['A3'], rel(A3(k, kpl, p, up), dkl_psi5(k, kpl, p, up) + dkl_psi3(k, kpl, p, up)))
    m['A4'] = max(m['A4'], rel(A4(k, kpl, p, dn), dkl_psi6(k, kpl, p, dn) + dkl_psi3(k, kpl, p, dn)))
    m['A9'] = max(m['A9'], rel(A9(k, kpl, p, dn), A4(k, kpl, p, dn)))
    s = kpl * (q - 1)       # new p^+ after the shift
    for sg in (+1, -1):
        m['A5%s' % ('+' if sg > 0 else '-')] = max(m['A5%s' % ('+' if sg > 0 else '-')], rel(A5(k, kpl, p, s), sg * dkl_psi5(k, kpl, k - p, s + kpl)))
        m['A3u%s' % ('+' if sg > 0 else '-')] = max(m['A3u%s' % ('+' if sg > 0 else '-')], rel(A3u(k, kpl, p, s), sg * dkl_psi3(k, kpl, k - p, s + kpl)))
pr('Part A: DKL appendix identities (2000 random points)')
pr('  (A.3) = psi5+psi3u : %.1e ;  (A.4) = psi6+psi3d : %.1e ;  (A.9) = (A.4) : %.1e' % (m['A3'], m['A4'], m['A9']))
pr('  (A.5) psi5 = +psi5(p+ + k+, k-p): %.1e ;  = -psi5(p+ + k+, k-p): %.1e' % (m['A5+'], m['A5-']))
pr('  (A.5) psi3u = +psi3(p+ + k+, k-p): %.1e ;  = -psi3(p+ + k+, k-p): %.1e' % (m['A3u+'], m['A3u-']))

open(os.path.splitext(os.path.abspath(__file__))[0] + '.log', 'w').write('\n'.join(out) + '\n')
