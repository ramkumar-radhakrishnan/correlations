# d2_pplus.py -- longitudinal integral at fixed k^+ of the DKL integrands (= our diagrams, d1) with the
# kinematic restrictions of the paper, compared with our integrated two-rho coefficient Eq. (A3tworho):
#   int dp^+ [ DICT(k^+) sum_{n=3}^{7} psi^n ]  vs  K_ours = g^3 [bracket]/(32 pi^{9/2} p^2 k^2 sqrt(k^+)),
# both antisymmetrised under p -> k - p (the colour structure i f^{abc}{rho^b(-p),rho^c(p-k)} is odd).
# Supports: inst (psi3): Lambda<p^+<vee, |p^+-k^+|>Lambda; split (psi5): k^++Lambda<p^+<vee;
# merge (psi6): Lambda<p^+<k^+-Lambda; reorder remainder (psi7): Lambda<p^+<vee;
# pair (psi4): Lambda<p^+<vee-k^+ [support of the instantaneous term of B_2, Theta(vee-k^+-p^+)]  -- and, as a
# test, Lambda<p^+<vee.
# Run: python3 -I d2_pplus.py > d2_pplus.log
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from common import *

out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

def integ(fun, a, b, kp, mode):
    res = np.zeros(2)
    for c in range(2):
        if mode == 'below':
            g = lambda t: fun(kp - np.exp(t))[c] * np.exp(t); lo, hi = np.log(kp - b), np.log(kp - a)
        elif mode == 'above':
            g = lambda t: fun(kp + np.exp(t))[c] * np.exp(t); lo, hi = np.log(a - kp), np.log(b - kp)
        else:
            g = lambda t: fun(np.exp(t))[c] * np.exp(t); lo, hi = np.log(a), np.log(b)
        res[c] = quad(g, lo, hi, limit=500, epsabs=0, epsrel=1e-12)[0]
    return res

def pieces(k, kp, p, Lam, Vee):
    d = {}
    d['3+6 (p+<k+)'] = integ(lambda x: f_inst(k, kp, p, x) + f_merge(k, kp, p, x), Lam, kp - Lam, kp, 'below')
    d['3+5 (p+>k+)'] = integ(lambda x: f_inst(k, kp, p, x) + f_split(k, kp, p, x), kp + Lam, Vee, kp, 'above')
    d['4 (p+<vee-k+)'] = integ(lambda x: f_pair(k, kp, p, x), Lam, Vee - kp, kp, 'plain')
    d['4 extra (vee-k+<p+<vee)'] = integ(lambda x: f_pair(k, kp, p, x), Vee - kp, Vee, kp, 'plain')
    d['7'] = integ(lambda x: f_reord(k, kp, p, x), Lam, Vee, kp, 'plain')
    return d

def anti(fun, k, p):
    return 0.5 * (fun(p) - fun(k - p))

import warnings; warnings.simplefilter('ignore')
rng = np.random.default_rng(7)
dev_main, dev_alt, dev_raw, dev_no7 = [], [], [], []
NPT = 40
for it in range(NPT):
    k = rng.normal(size=2) * np.exp(0.5 * rng.normal()); p = rng.normal(size=2) * np.exp(0.7 * rng.normal())
    kp = np.exp(rng.normal()); Lam = kp * 1e-7; Vee = kp * 10 ** rng.uniform(0.2, 3)
    P1 = pieces(k, kp, p, Lam, Vee); P2 = pieces(k, kp, k - p, Lam, Vee)
    tot = lambda P, extra: sum(v for kk_, v in P.items() if 'extra' not in kk_) + (P['4 extra (vee-k+<p+<vee)'] if extra else 0)
    ours = 0.5 * (K_ours(k, kp, p, Lam, Vee) - K_ours(k, kp, k - p, Lam, Vee))
    main = 0.5 * (tot(P1, False) - tot(P2, False))
    alt = 0.5 * (tot(P1, True) - tot(P2, True))
    no7 = main - 0.5 * (P1['7'] - P2['7'])
    nrm = np.linalg.norm(ours)
    dev_main.append(np.linalg.norm(main - ours) / nrm); dev_alt.append(np.linalg.norm(alt - ours) / nrm)
    dev_no7.append(np.linalg.norm(no7 - ours) / nrm)
    dev_raw.append(np.linalg.norm(tot(P1, False) - K_ours(k, kp, p, Lam, Vee)) / np.linalg.norm(K_ours(k, kp, p, Lam, Vee)))
pr('%d random points, Lambda/k^+ = 1e-7, vee/k^+ = 10^U(0.2,3); relative deviations (2-vector norm):' % NPT)
pr('  sum psi^3..psi^7, pair support p^+<vee-k^+, antisymmetrised : max %.1e  median %.1e' % (max(dev_main), np.median(dev_main)))
pr('  same, pair support p^+<vee                                  : max %.1e  median %.1e  (min %.1e)' % (max(dev_alt), np.median(dev_alt), min(dev_alt)))
pr('  sum psi^3..psi^6 only (psi^7 dropped)                        : max %.1e  median %.1e  (min %.1e)' % (max(dev_no7), np.median(dev_no7), min(dev_no7)))
pr('  sum psi^3..psi^7, NOT antisymmetrised                        : max %.1e  median %.1e' % (max(dev_raw), np.median(dev_raw)))

# convergence in Lambda (Eq. (A3tworho) is the Lambda -> 0 form)
k = np.array([0.8, -0.3]); p = np.array([0.4, 1.1]); kp = 1.3; Vee = 40 * kp
ours_f = lambda Lam: 0.5 * (K_ours(k, kp, p, Lam, Vee) - K_ours(k, kp, k - p, Lam, Vee))
for r in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
    Lam = kp * r
    P1 = pieces(k, kp, p, Lam, Vee); P2 = pieces(k, kp, k - p, Lam, Vee)
    main = 0.5 * (sum(v for kk_, v in P1.items() if 'extra' not in kk_) - sum(v for kk_, v in P2.items() if 'extra' not in kk_))
    pr('  Lambda/k^+ = %.0e : rel. deviation %.2e' % (r, np.linalg.norm(main - ours_f(Lam)) / np.linalg.norm(ours_f(Lam))))

open(os.path.splitext(os.path.abspath(__file__))[0] + '.log', 'w').write('\n'.join(out) + '\n')
