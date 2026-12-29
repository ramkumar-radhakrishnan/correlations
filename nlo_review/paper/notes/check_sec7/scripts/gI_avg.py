#!/usr/bin/env python3
"""Explicit charge-operator test of the projectile averages used in Sec. 7 of the draft:
(7.2) <1/2{rho^a(u),rho^b(v)}> = delta^{ab}/(N^2-1) <rho^f(u) rho^f(v)>,
(7.3) <{rho^a rho^b rho^c}_sym> = N d^{abc}/((N^2-4)(N^2-1)) <d^{efg}{rho^e rho^f rho^g}_sym>,
and the contact rule for ordered products rho rho rho, rho{rho,rho} (the i/2, i coefficients of
Eqs. (7.9), (7.11), (7.14)).

Model projectile: four particles at four sites, q at P1, qbar at P2, q at P3, qbar at P4 (SU(3)),
rho^a(P) = t^a on a quark, -t^{a*} on an antiquark (so [rho^a(P),rho^b(Q)] = i f^{abc} rho^c(P) delta_PQ).
Global colour singlet states: the 2-dimensional singlet space; (i) a real state, (ii) a random complex
superposition. For (ii) the symmetrised three-point function at distinct points can have an f^{abc}
part g_f (totally antisymmetric in the positions): (7.3) then requires the assumption g_f = 0.
"""
import numpy as np, itertools
from functools import reduce
rng = np.random.default_rng(7)
N = 3

def gellmann(N):
    ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k
        ts.append(m * np.sqrt(1.0 / (2 * k * (k + 1))))
    return np.array(ts)
t = gellmann(N); A = N * N - 1
f = np.zeros((A, A, A)); d = np.zeros((A, A, A))
for a, b, c in itertools.product(range(A), repeat=3):
    f[a, b, c] = (-2j * np.trace((t[a] @ t[b] - t[b] @ t[a]) @ t[c])).real
    d[a, b, c] = (2 * np.trace((t[a] @ t[b] + t[b] @ t[a]) @ t[c])).real

kinds = ['q', 'qb', 'q', 'qb']
gen = {'q': t, 'qb': np.array([-m.conj() for m in t])}
I3 = np.eye(N)
def op(site, a):
    mats = [I3] * 4; mats[site] = gen[kinds[site]][a]
    return reduce(np.kron, mats)
rho = [[op(s, a) for a in range(A)] for s in range(4)]
# check algebra
err = 0
for s in range(4):
    for a in range(A):
        for b in range(A):
            c = rho[s][a] @ rho[s][b] - rho[s][b] @ rho[s][a] - 1j * np.einsum('c,cij->ij', f[a, b], np.array(rho[s]))
            err = max(err, abs(c).max())
print('algebra [rho^a(P),rho^b(P)] = i f rho(P): max dev %.1e' % err)
# singlet space: eigenvectors of total Casimir with eigenvalue 0
Q = [sum(rho[s][a] for s in range(4)) for a in range(A)]
Cas = sum(q @ q for q in Q)
w, v = np.linalg.eigh(Cas)
S = v[:, abs(w) < 1e-9]
print('dimension of singlet space:', S.shape[1])
states = {'real singlet (first eigvec, made real)': None, 'random complex singlet': None}
s0 = S[:, 0]; ph = s0[np.argmax(abs(s0))]; s0 = s0 / ph * abs(ph)
states['real singlet (first eigvec, made real)'] = s0 / np.linalg.norm(s0)
z = S @ (rng.normal(size=S.shape[1]) + 1j * rng.normal(size=S.shape[1]))
states['random complex singlet'] = z / np.linalg.norm(z)

def ev(psi, M): return np.vdot(psi, M @ psi)

for name, psi in states.items():
    print('\n=== state:', name, ' imag part of state max %.2e' % abs(psi.imag).max())
    print('  <rho^a(P)> max: %.1e' % max(abs(ev(psi, rho[s][a])) for s in range(4) for a in range(A)))
    # (7.2) at u != v and u = v
    dev = 0
    for (u, vv) in [(0, 1), (0, 2), (1, 1), (2, 2)]:
        n = sum(ev(psi, rho[u][e] @ rho[vv][e]) for e in range(A))
        for a in range(A):
            for b in range(A):
                lhs = 0.5 * ev(psi, rho[u][a] @ rho[vv][b] + rho[vv][b] @ rho[u][a])
                dev = max(dev, abs(lhs - (a == b) * n / (N * N - 1)))
    print('  (7.2) max dev (incl. u=v): %.1e' % dev)
    # symmetrised three-point function at distinct points P1,P2,P3
    def sym3(p1, p2, p3):
        T3 = np.zeros((A, A, A), complex)
        for a, b, c in itertools.product(range(A), repeat=3):
            ops = [rho[p1][a], rho[p2][b], rho[p3][c]]
            T3[a, b, c] = sum(ev(psi, ops[i] @ ops[j] @ ops[k]) for i, j, k in itertools.permutations(range(3))) / 6
        return T3
    for P in [(0, 1, 2), (0, 2, 3), (0, 0, 1)]:
        T3 = sym3(*P)
        sig = np.einsum('abc,abc->', d, T3)
        gf = np.einsum('abc,abc->', f, T3) / (N * (N * N - 1))
        model = d * N / ((N * N - 4) * (N * N - 1)) * sig + f * gf
        print('  positions', P, ': sigma = %.6f%+.6fi,  f-part g_f = %.3e%+.3ei,  |T - (d-part + f-part)| = %.1e,  |T - d-part only| = %.1e'
              % (sig.real, sig.imag, gf.real, gf.imag, abs(T3 - model).max(), abs(T3 - (model - f * gf)).max()))
    # contact rule, random c-number tensor C
    C = rng.normal(size=(A, A, A))
    n = lambda p, q: sum(ev(psi, rho[p][e] @ rho[q][e]) for e in range(A))
    def sig(p1, p2, p3): return np.einsum('abc,abc->', d, sym3(p1, p2, p3))
    def gfp(p1, p2, p3): return np.einsum('abc,abc->', f, sym3(p1, p2, p3)) / (N * (N * N - 1))
    Cd = np.einsum('abc,abc->', C, d); Cf = np.einsum('abc,abc->', C, f)
    pref = N / ((N * N - 4) * (N * N - 1))
    for P in [(0, 1, 2), (0, 0, 1), (1, 0, 1), (0, 1, 1), (2, 2, 2)]:
        p1, p2, p3 = P
        d12, d23, d13 = float(p1 == p2), float(p2 == p3), float(p1 == p3)
        lhs = sum(C[a, b, c] * ev(psi, rho[p1][a] @ rho[p2][b] @ rho[p3][c]) for a, b, c in itertools.product(range(A), repeat=3))
        rhs = pref * Cd * sig(p1, p2, p3) + 1j / (2 * (N * N - 1)) * Cf * (d12 * n(p1, p3) + d23 * n(p1, p2) - d13 * n(p1, p2))
        lhs2 = sum(C[a, b, c] * ev(psi, rho[p1][a] @ (rho[p2][b] @ rho[p3][c] + rho[p3][c] @ rho[p2][b])) for a, b, c in itertools.product(range(A), repeat=3))
        rhs2 = 2 * pref * Cd * sig(p1, p2, p3) + 1j / (N * N - 1) * Cf * (d12 * n(p1, p3) - d13 * n(p1, p2))
        print('  ordered rho rho rho at', P, ': |lhs-rhs| = %.1e (f-part term C.f g_f = %.1e);  rho{rho,rho}: |lhs-rhs| = %.1e (2 C.f g_f = %.1e)'
              % (abs(lhs - rhs), abs(Cf * gfp(p1, p2, p3)), abs(lhs2 - rhs2), abs(2 * Cf * gfp(p1, p2, p3))))
