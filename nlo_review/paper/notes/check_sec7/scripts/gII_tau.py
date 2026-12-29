#!/usr/bin/env python3
# gII_tau.py -- Group II cubic averages (7.18), (7.20), (7.46) for a projectile that violates assumption (7.3)/(A2):
# SU(3) singlet q q qbar qbar on four sites, tau(x',y,x) = f^{efg}<{rho^e(x') rho^f(y) rho^g(x)}_sym> != 0.
# Checks the printed averages + the f-part terms 2 tau/(N(N^2-1)) [..] derived here (and the (7.46) one of groupIII.tex).
import sys, itertools
sys.argv = ['x']
src = open(__file__.replace('gII_tau.py', 'gII_colour.py')).read().replace("if __name__ == '__main__':\n    main()", '')
exec(src)

def tau_1a(c, U, w, wp):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    return (N * Tr(Ud[wp] @ U[w]) - TT(c, Ud['z'] @ U[wp], Ud[wp] @ U['x'])
            - TT(c, Ud[w] @ U['xp'], Ud['y'] @ U['z']) + TT(c, Ud['y'] @ U['xp'], Ud['xp'] @ U['x']))
def tau_746_gIII(c, U):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    return (N * Tr((Ud['wp'] - Ud['xp']) @ U['w']) - TT(c, Ud['wp'] @ U['z'], Ud['x'] @ U['wp'])
            + TT(c, Ud['xp'] @ U['z'], Ud['x'] @ U['xp']))

N = 3; c = Ctx(N)
ops = particle_ops(c.t, ['q', 'q', 'qb', 'qb'])
for cc in (0.37, -1.3, 0.37 + 0.8j, -0.5 - 1.1j):
    psi = np.zeros(N ** 4, complex)
    for i, j in itertools.product(range(N), repeat=2):
        psi[((i * N + j) * N + i) * N + j] += 1.0          # delta_{ik} delta_{jl}
        psi[((i * N + j) * N + j) * N + i] += cc           # delta_{il} delta_{jk}
    psi /= np.linalg.norm(psi)
    R0 = {s: ops[s] for s in range(4)}
    Q = sum(R0.values()); assert np.abs(np.einsum('aij,j->ai', Q, psi)).max() < 1e-12
    worst = {}
    def rec(k, a, b): worst[k] = max(worst.get(k, 0), abs(a - b) / max(abs(a), abs(b), 1e-9))
    taumax = 0
    for assign in itertools.permutations(range(4), 3):          # three distinct sites (contact terms off)
        lab = dict(xp=assign[0], y=assign[1], x=assign[2])
        U = {k: adj(randSU(N), c.t) for k in ('xp', 'y', 'x', 'z', 'w', 'wp')}
        R = {k: R0[v] for k, v in lab.items()}
        dl = lambda a, b: 1.0 if lab[a] == lab[b] else 0.0
        n = lambda a, b: expect(psi, R, [(np.eye(c.A), (a, b))])
        sig = lambda a, b, d_: expect(psi, R, [(c.d / 6, p) for p in itertools.permutations((a, b, d_))])
        L3 = ('xp', 'y', 'x')
        tau = expect(psi, R, [(np.linalg.det(np.eye(3)[list(p)]) * c.f / 6, tuple(L3[i] for i in p)) for p in itertools.permutations((0, 1, 2))]) * 6 / 6
        # tau as defined: f^{efg}<{rho^e(x')rho^f(y)rho^g(x)}_sym>, sym = (1/6) sum over orderings of the (index,point) pairs
        taumax = max(taumax, abs(tau))
        k = 2 * tau / (N * (N * N - 1))
        e1a = expect(psi, R, terms_1a(c, U)); e1b = expect(psi, R, terms_1b(c, U)); eA = expect(psi, R, terms_A(c, U, dl('xp', 'y')))
        rec('(7.18) as printed', e1a, avg_718(c, U, sig, n, dl))
        rec('(7.18) + 2tau/(N(N^2-1)) F_1a(w,w\')', e1a, avg_718(c, U, sig, n, dl) + k * tau_1a(c, U, 'w', 'wp'))
        rec('(7.20) as printed', e1b, avg_720(c, U, sig, n, dl))
        rec('(7.20) + 2tau/(N(N^2-1)) F_1a(w\',w)', e1b, avg_720(c, U, sig, n, dl) + k * tau_1a(c, U, 'wp', 'w'))
        rec('(7.46) as printed', eA, avg_746(c, U, sig, n, dl))
        rec('(7.46) + tau term of groupIII.tex', eA, avg_746(c, U, sig, n, dl) + k * tau_746_gIII(c, U))
    print('state q q qbar qbar, c=%s: max |tau| = %.4f' % (complex(cc), taumax))
    for kk, v in worst.items(): print('   %-46s max rel. dev. %.1e' % (kk, v))
