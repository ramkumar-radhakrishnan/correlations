# d3_ordering.py -- the three-H_g terms of Eq. (pt3) for the one-gluon component, and the ordering of the charges.
# Diagrams (X = rho^a(-k), Y_p = rho^b(p) rho^b(-p), weight w(p) = e^i(k) e(p).e(p)):
#   (a) emit k, emit p, absorb p : - D_a  Y_p X               D_a = 1/(E_k^2 (E_k+E_p))
#   (b) emit p, emit k, absorb p : - D_b  rho^b(p) X rho^b(-p)  D_b = 1/(E_k E_p (E_k+E_p))
#   (N) normalisation terms      : + D_N  X Y_p               D_N = 1/(E_k^2 E_p) + 1/(2 E_k E_p^2)   [V_{n0} left]
# Part 1 (sympy): S = D_N - D_a - D_b = 1/(2 E_k E_p^2); w (D_a + D_b) is independent of the transverse p;
#   w S integrated over p^+ gives A^(1) N_2 of Eq. (A3threerho); w D_b gives DKL psi^7 (cf. d1).
# Part 2 (exact operator algebra on a lattice): SU(2) charges rho^a(x) = sigma^a/2 on N sites (dimension 2^N),
#   rho^a(p) = sum_x e^{ipx} rho^a(x), [rho^a(k), rho^b(p)] = i eps^{abc} rho^c(k+p).  With weights that have the
#   properties of Part 1 (even in p, D_a + D_b = const) we verify the operator identities
#   Sum = X sum_p S Y_p + R,  R = - sum_p D_b rho^b(p)[X, rho^b(-p)]   (the remainder of LM / DKL psi^7)
#   Sum = sum_p S Y_p X + sum_p S [X, Y_p] + R                      (ordering Y X: extra two-rho term)
#   R   = -1/2 sum_p D_b i eps^{abc}{rho^b(-p), rho^c(p-k)} + (N_c/2) sum_p D_b rho^a(-k)   (N_c = 2)
#   sum_p c [X, Y_p] = 0 for p-independent c.
# Run: python3 -I d3_ordering.py > d3_ordering.log
import sys, os, itertools
import numpy as np, sympy as sp

out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ---------------- Part 1
kp, pp, k2, p2 = sp.symbols('kp pp k2 p2', positive=True)
Ek, Ep = k2 / (2 * kp), p2 / (2 * pp)
Da = 1 / (Ek ** 2 * (Ek + Ep)); Db = 1 / (Ek * Ep * (Ek + Ep)); DN = 1 / (Ek ** 2 * Ep) + 1 / (2 * Ek * Ep ** 2)
S = sp.simplify(DN - Da - Db)
pr('Part 1: S = D_N - D_a - D_b =', S, '  equals 1/(2 E_k E_p^2):', sp.simplify(S - 1 / (2 * Ek * Ep ** 2)) == 0)
w = p2 / pp ** 3        # e(p).e(p) up to a constant: p^2/(16 pi^3 p^{+3})
pr('        d/d(p^2) [ w (D_a + D_b) ] =', sp.simplify(sp.diff(w * (Da + Db), p2)), ' (p-independent: drops against the odd colour structure)')
kx, ky = sp.symbols('kx ky', real=True); L, V = sp.symbols('Lambda vee', positive=True)
ek = sp.Matrix([kx, ky]) / (4 * sp.pi ** sp.Rational(3, 2) * kp ** sp.Rational(3, 2)); kk = kx ** 2 + ky ** 2
coef = sp.simplify((ek * p2 / (16 * sp.pi ** 3 * pp ** 3) * S.subs(k2, kk)))
I3 = sp.simplify(sp.integrate(coef, (pp, L, V)))        # coefficient of rho^a(-k) rho^b(p) rho^b(-p) per d^2p in psi(k)
A3rrr = sp.simplify(I3 * (2 * sp.pi) ** sp.Rational(3, 2))   # A_2 = (2pi)^{3/2} psi
A1 = -sp.sqrt(2) * sp.Matrix([kx, ky]) / (sp.sqrt(kp) * kk)          # A^(1) / rho^a(-k)   Eq. (A1mom), g = 1
N2 = -sp.log(V / L) / (8 * sp.pi ** 3) / p2                          # N_2 / (rho rho) per d^2p, Eq. (N2mom)
pr('        (2pi)^{3/2} int dp^+ w S  -  A^(1) N_2  =', list(sp.simplify(A3rrr - A1 * N2)), ' [Eq. (A3threerho), order rho^a(-k) rho^b(p) rho^b(-p)]')
r = sp.simplify(Db * w / (kp ** sp.Rational(-3, 2) * 1))
pr('        w D_b  propto  1/(p^+ (k^+ p^2 + p^+ k^2))  :', sp.simplify(Db * w * pp * (kp * p2 + pp * k2)).free_symbols <= {kp, k2})
pr('        S-commutator weight / D_b weight = (k^+ p^2 + p^+ k^2)/(2 k^+ p^2):', sp.simplify(S / Db - (kp * p2 + pp * k2) / (2 * kp * p2)) == 0)

# ---------------- Part 2
N = 4
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def site_op(m, x):
    ops = [np.eye(2)] * N; ops[x] = m
    o = ops[0]
    for q in ops[1:]: o = np.kron(o, q)
    return o
rx = [[site_op(s / 2, x) for x in range(N)] for s in sig]
def rho(a, n):          # momentum n (integer mod N)
    return sum(np.exp(2j * np.pi * n * x / N) * rx[a][x] for x in range(N))
eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
comm = lambda A, B: A @ B - B @ A
err = max(np.abs(comm(rho(a, 1), rho(b, 2)) - 1j * sum(eps[a, b, c] * rho(c, 3) for c in range(3))).max() for a in range(3) for b in range(3))
pr('Part 2: lattice N=%d, SU(2); algebra check [rho^a(1),rho^b(2)] = i eps rho(3): %.1e' % (N, err))
rng = np.random.default_rng(3)
ps = range(N)
even = lambda f: {n: 0.5 * (f[n] + f[(-n) % N]) for n in ps}
dev = {}
for trial in range(20):
    Da_ = even({n: rng.normal() for n in ps}); c0 = rng.normal()
    Db_ = {n: c0 - Da_[n] for n in ps}                 # D_a + D_b = const
    DN_ = even({n: rng.normal() for n in ps})
    S_ = {n: DN_[n] - Da_[n] - Db_[n] for n in ps}
    kq = rng.integers(N)
    for a in range(3):
        X = rho(a, -kq)
        Yp = {n: sum(rho(b, n) @ rho(b, -n) for b in range(3)) for n in ps}
        Sum = sum(-Da_[n] * Yp[n] @ X - Db_[n] * sum(rho(b, n) @ X @ rho(b, -n) for b in range(3)) + DN_[n] * X @ Yp[n] for n in ps)
        R = -sum(Db_[n] * sum(rho(b, n) @ comm(X, rho(b, -n)) for b in range(3)) for n in ps)
        XY = sum(S_[n] * X @ Yp[n] for n in ps); YX = sum(S_[n] * Yp[n] @ X for n in ps)
        Scomm = sum(S_[n] * comm(X, Yp[n]) for n in ps)
        Rdec = -0.5 * sum(Db_[n] * 1j * sum(eps[a, b, c] * (rho(b, -n) @ rho(c, n - kq) + rho(c, n - kq) @ rho(b, -n))
                                            for b in range(3) for c in range(3)) for n in ps) + 1.0 * sum(Db_[n] for n in ps) * X
        Ccomm = sum(comm(X, Yp[n]) for n in ps)
        Tcomm = sum(S_[n] * 1j * sum(eps[a, b, c] * (rho(c, n - kq) @ rho(b, -n) + rho(b, -n) @ rho(c, n - kq)) for b in range(3) for c in range(3)) for n in ps)
        for key, val in [('Sum = XY + R', np.abs(Sum - XY - R).max()), ('Sum = YX + S[X,Y] + R', np.abs(Sum - YX - Scomm - R).max()),
                         ('R = -1/2 D_b T + (N_c/2) D_b X', np.abs(R - Rdec).max()), ('sum_p [X,Y_p] = 0', np.abs(Ccomm).max()),
                         ('S[X,Y] = S i eps {rho(p-k),rho(-p)} (pure two-rho)', np.abs(Scomm - Tcomm).max())]:
            dev[key] = max(dev.get(key, 0), val)
        dev['norm |Sum|'] = max(dev.get('norm |Sum|', 0), np.abs(Sum).max())
for kk_, v in dev.items():
    pr('   %-55s : max |dev| = %.1e' % (kk_, v))

open(os.path.splitext(os.path.abspath(__file__))[0] + '.log', 'w').write('\n'.join(out) + '\n')
