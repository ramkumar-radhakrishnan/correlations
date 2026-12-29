# gIII_fpart.py -- does global colour invariance alone force the f^{abc} part of the symmetrised
# three-point function <{rho^a(1) rho^b(2) rho^c(3)}_sym> to vanish?  (draft Eq. (7.3) vs assumption (A2))
# Explicit SU(3) charge matrices on three distinct sites (charges at distinct sites commute), colour-singlet states.
import sys, os, itertools, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../../final_explicit/scripts'))
from fe_colour import SUN
S = SUN(3); n = S.n
F = S.t; Fb = -np.conj(S.t); A = -1j*S.f         # 3, 3bar, 8
def kron3(a, b, c): return np.kron(np.kron(a, b), c)
def run(reps, names, rng):
    dims = [r.shape[1] for r in reps]; I = [np.eye(d) for d in dims]
    rho = [[kron3(*(reps[s][a] if k == s else I[k] for k in range(3))) for a in range(n)] for s in range(3)]
    Q = [sum(rho[s][a] for s in range(3)) for a in range(n)]
    M = sum(q.conj().T @ q for q in Q); w, v = np.linalg.eigh(M); sing = v[:, w < 1e-9]
    if sing.shape[1] == 0: print(names, 'no singlet'); return
    for trial in range(3):
        c = rng.normal(size=sing.shape[1]) + 1j*rng.normal(size=sing.shape[1]); psi = sing @ c; psi /= np.linalg.norm(psi)
        G = np.einsum('i,aij,bjk,ckl,l->abc', psi.conj(), np.array(rho[0]), np.array(rho[1]), np.array(rho[2]), psi, optimize=True)
        gf = np.einsum('abc,abc->', S.f, G)/np.einsum('abc,abc->', S.f, S.f)
        gd = np.einsum('abc,abc->', S.d, G)/np.einsum('abc,abc->', S.d, S.d)
        res = np.abs(G - gf*S.f - gd*S.d).max()
        print('%-10s singlets %d  g_d = %+.4f%+.4fi   g_f = %+.4f%+.4fi   residual %.1e' % (names, sing.shape[1], gd.real, gd.imag, gf.real, gf.imag, res))
rng = np.random.default_rng(7)
for reps, names in [((F, F, F), '3 3 3'), ((F, A, Fb), '3 8 3b'), ((A, A, A), '8 8 8'), ((F, Fb, A), '3 3b 8')]:
    run(reps, names, rng)
# four sites: is the f-part of <rho(1) rho(2) rho(3)> zero when a fourth charged site is present?
def run4(reps, names, rng):
    dims = [r.shape[1] for r in reps]; I = [np.eye(d) for d in dims]
    def op(s, a):
        m = np.array([[1.0]])
        for k in range(4): m = np.kron(m, reps[s][a] if k == s else I[k])
        return m
    rho = [[op(s, a) for a in range(n)] for s in range(4)]
    Q = [sum(rho[s][a] for s in range(4)) for a in range(n)]
    M = sum(q.conj().T @ q for q in Q); w, v = np.linalg.eigh(M); sing = v[:, w < 1e-9]
    for trial in range(2):
        c = rng.normal(size=sing.shape[1]) + 1j*rng.normal(size=sing.shape[1]); psi = sing @ c; psi /= np.linalg.norm(psi)
        G = np.einsum('i,aij,bjk,ckl,l->abc', psi.conj(), np.array(rho[0]), np.array(rho[1]), np.array(rho[2]), psi, optimize=True)
        gf = np.einsum('abc,abc->', S.f, G)/np.einsum('abc,abc->', S.f, S.f)
        gd = np.einsum('abc,abc->', S.d, G)/np.einsum('abc,abc->', S.d, S.d)
        res = np.abs(G - gf*S.f - gd*S.d).max(); qres = max(np.linalg.norm(q @ psi) for q in Q)
        print('%-12s singlets %d  g_d = %+.4f%+.4fi   g_f = %+.4f%+.4fi   residual %.1e  |Q psi| %.1e' % (names, sing.shape[1], gd.real, gd.imag, gf.real, gf.imag, res, qres))
for reps, names in [((F, F, Fb, Fb), '3 3 3b 3b'), ((F, Fb, F, Fb), '3 3b 3 3b'), ((F, F, F, A), '3 3 3 8')]:
    run4(reps, names, rng)
