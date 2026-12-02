# d4_bins.py -- integrated forms.  DKL arXiv:2412.05085 Eqs. (4.6)-(4.11) integrate psi^n over the bin
# Lambda_+ e^{-Delta} < k^+, p^+ < Lambda_+ with measure dk^+ dp^+ (set Lambda_+ = 1).
# Part 1: exact A^+, B^+, C^+ (one-dimensional quadrature after an analytic inner integral) vs the LL forms of
#         Eq. (4.8); fit of the difference to a Delta^2 + b Delta + c for Delta > ln(p^2/k^2) and Delta < ln(p^2/k^2).
# Part 2: Eq. (4.9) from the LL forms (sympy).
# Part 3: our coefficient.  By the dictionary (d1) int dp^+ sum_{n=3}^7 psi^n = - [bracket]/(k^+ p^2 k^2), with the
#         bracket of Eq. (A3tworho) evaluated with Lambda = Lambda_+ e^{-Delta}, vee = Lambda_+.  Hence
#         I_ours(Delta) = - int_Lambda^vee dk^+/k^+ [bracket]/(p^2 k^2)   (antisymmetrised under p -> k-p),
#         compared with DKL (4.7) + psi7bar = 2 B^+ k_i/k^2 (LL forms (4.8)), and with (4.7) alone (psi^7 dropped),
#         by fits in Delta at fixed transverse momenta (LL content: Delta^2, Delta ln(p^2/k^2), ln^2(p^2/k^2)).
# Part 4: size of psi7bar relative to the terms kept in (4.11), antisymmetrised, at large p.
# Run: python3 -I d4_bins.py > d4_bins.log
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, sympy as sp, warnings
from scipy.integrate import quad
from common import *
from dklint import *
warnings.simplefilter('ignore')
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ---------------- Part 1
pr('Part 1: exact - LL of Eq. (4.8), times p^2; fit a D^2 + b D + c')
for L in [2, 4, 6, 8, 10]:
    a, bk = np.exp(L), 1.0
    for regime, Ds in [('D>L', np.arange(L + 6, L + 20.1, 1.0)), ('D<L', np.arange(1.0, L - 3.9, 0.5))]:
        if len(Ds) < 4: continue
        row = []
        for nm, ex, ll, arg in [('A', A_ex, A_LL, bk), ('B', B_ex, B_LL, bk), ('C', C_ex, C_LL, a)]:
            diff = np.array([(ex(a, arg, D) - ll(a, arg, D)) * a for D in Ds])
            row.append('%s: %+.1e %+.3f %+.3f' % ((nm,) + tuple(np.polyfit(Ds, diff, 2))))
        pr('  L=ln(p^2/k^2)=%2d %s  ' % (L, regime) + ' | '.join(row))
for r in [np.exp(-1), np.exp(1)]:
    Ds = np.arange(10, 24.1, 1.0)
    diff = np.array([(C_ex(1.0, r, D) - C_LL(1.0, r, D)) for D in Ds])
    pr('  C^+ with (k-p)^2/p^2 = %.3f: exact - LL fit  D^2 %+.1e  D %+.4f  (ln(p^2/(k-p)^2) = %+.4f)  const %+.3f' %
       ((r,) + tuple(np.polyfit(Ds, diff, 2)[:2]) + (np.log(1 / r),) + (np.polyfit(Ds, diff, 2)[2],)))

# ---------------- Part 2
D, Lg, p2 = sp.symbols('Delta L p2', positive=True)
A1 = (D - Lg / 2) * Lg / p2; B1 = (D ** 2 / 2 + D * Lg - Lg ** 2 / 2) / p2; C1 = D ** 2 / (2 * p2)      # Delta > L
A2 = D ** 2 / (2 * p2); B2 = D ** 2 / p2; C2 = C1                                                   # Delta < L
pr('Part 2 (Delta>L): B-A-C =', sp.simplify(B1 - A1 - C1), '; B+A-C =', sp.factor(sp.simplify(B1 + A1 - C1)), '; 2B-A =', sp.expand(sp.simplify(2 * B1 - A1)))
pr('       (Delta<L): B-A-C =', sp.simplify(B2 - A2 - C2), '; B+A-C =', sp.simplify(B2 + A2 - C2), '; 2B-A =', sp.simplify(2 * B2 - A2))
pr('       [(4.9) as printed: B-A-C = 0; B+A-C = 2[D L - L^2/2] th(D-L) + D^2 th(L-D) (no 1/p^2 in the print);'
   ' 2B-A = (1/p^2)[D^2 + D L - L^2/2] th(D-L) + (3/2)(1/p^2) D^2 th(L-D)]')

# ---------------- Part 3
def vquad(f, lo, hi):
    return np.array([quad(lambda t: f(t)[c], lo, hi, limit=400, epsrel=1e-11, epsabs=0)[0] for c in range(2)])
def I_ours(k, p, Dl):
    Lam = np.exp(-Dl)
    Kb = lambda q, kp: bracket(k, kp, q, Lam, 1.0) / (dot(q, q) * dot(k, k))
    return vquad(lambda t: -0.5 * (Kb(p, np.exp(t)) - Kb(k - p, np.exp(t))), -Dl, 0.0)
def dkl47(k, p, Dl, with7):
    def R(q):
        a, b = dot(q, q), dot(k, k); kq = k - q; d = dot(kq, kq)
        A, B, C = A_LL(a, b, Dl), B_LL(a, b, Dl), C_LL(a, d, Dl)
        v = -(2 * B - A) * kq / d + (B - A - C) * (dot(q, k) * k - b * q) / (b * d) + (B + A - C) * dot(q, kq) / d * k / b
        return v + (2 * B * k / b if with7 else 0)
    return 0.5 * (R(p) - R(k - p))
pr('Part 3: I_ours - DKL_LL, antisymmetrised; fit a D^2 + b D + c on D in [Lmax+6, Lmax+20]; entries scaled by |p|^3 '
   '(the size of the antisymmetrised kernel); k = (1,0), p = s (cos 1, sin 1)')
pr('   L1=ln p^2/k^2  L2=ln (k-p)^2/k^2 | with psi7: a b c (comp 1) ; a b c (comp 2) | without psi7: a b (comp 1) ; a b (comp 2)')
k = np.array([1.0, 0.0])
for L in [2, 4, 6, 8, 10, 12]:
    p = np.exp(L / 2) * np.array([np.cos(1.0), np.sin(1.0)])
    L1, L2 = np.log(dot(p, p)), np.log(dot(k - p, k - p))
    Ds = np.arange(max(L1, L2) + 6, max(L1, L2) + 20.1, 2.0)
    io = np.array([I_ours(k, p, Dl) for Dl in Ds])
    w7 = np.array([dkl47(k, p, Dl, True) for Dl in Ds]); n7 = np.array([dkl47(k, p, Dl, False) for Dl in Ds])
    sc = np.linalg.norm(p) ** 3
    f1 = [np.polyfit(Ds, (io - w7)[:, c] * sc, 2) for c in range(2)]
    f2 = [np.polyfit(Ds, (io - n7)[:, c] * sc, 2) for c in range(2)]
    pr('   %5.2f %5.2f | %+.1e %+.3f %+.2f ; %+.1e %+.3f %+.2f | %+.3f %+.2f ; %+.3f %+.2f' %
       (L1, L2, *f1[0], *f1[1], f2[0][0], f2[0][1], f2[1][0], f2[1][1]))
pr('   reference: LL Delta^2 coefficient of psi7bar (antisym, scaled), comp 1, 2 at the largest L:',
   ' '.join('%+.3f' % x for x in (np.polyfit(Ds, (w7 - n7) * sc, 2)[0])))

# ---------------- Part 4
pr('Part 4: |psi7bar| / |sum of the terms kept in (4.11)|, antisymmetrised, LL forms, Delta = ln(p^2/k^2) + 10:')
for L in [4, 8, 12, 16]:
    for ang in [0.3, 1.0, 2.0]:
        p = np.exp(L / 2) * np.array([np.cos(ang), np.sin(ang)]); Dl = L + 10
        def k411(q):
            a = dot(q, q); kq = k - q
            return (Dl ** 2 + Dl * np.log(a / dot(k, k))) / a * (q - k) / dot(kq, kq)
        def k7(q):
            return 2 * B_LL(dot(q, q), dot(k, k), Dl) * k / dot(k, k)
        A11 = 0.5 * (k411(p) - k411(k - p)); A7 = 0.5 * (k7(p) - k7(k - p))
        pr('   L=%2d angle %.1f : |psi7bar|/|(4.11)| = %.3f' % (L, ang, np.linalg.norm(A7) / np.linalg.norm(A11)))

open(os.path.splitext(os.path.abspath(__file__))[0] + '.log', 'w').write('\n'.join(out) + '\n')
