"""Do the rho^3 ln(k+/Lambda) terms of Evolution_three_rho.tex cancel?  Mechanical evaluation
with explicit SU(3) charges (operator order as written), on a periodic lattice."""
import sys, functools, numpy as np, itertools
import texeval as te, usertex as ut
from lattice import Lattice
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
L = int(sys.argv[1]) if len(sys.argv) > 1 else 3
MODE = sys.argv[2] if len(sys.argv) > 2 else 'sym'
lat = Lattice(L=L, N=3, seed=3)
S, NA = lat.S, lat.NA
rng = np.random.default_rng(5)

def charges(sites, reps):
    n = len(sites); D = 3 ** n
    rho = np.zeros((S, NA, D, D), complex)
    for s, (x, r) in enumerate(zip(sites, reps)):
        for a in range(NA):
            g = lat.t[a] if r == 'q' else -lat.t[a].T
            ops = [np.eye(3)] * n; ops[s] = g
            M = ops[0]
            for o in ops[1:]: M = np.kron(M, o)
            rho[x, a] += M
    return rho

def state(rho, singlet=True):
    Q = rho.sum(0); C2 = sum(Q[a] @ Q[a] for a in range(NA))
    ev, vec = np.linalg.eigh(C2)
    if singlet:
        v = vec[:, np.abs(ev) < 1e-9]; psi = v @ (rng.normal(size=v.shape[1]) + 1j * rng.normal(size=v.shape[1]))
    else:
        psi = rng.normal(size=len(ev)) + 1j * rng.normal(size=len(ev))
    return psi / np.linalg.norm(psi)

def correlators(rho, psi):
    r1 = np.einsum('scFG,G->scF', rho, psi)                 # rho psi
    l1 = np.einsum('D,uaDE->uaE', psi.conj(), rho)          # psi^dag rho
    P2 = np.einsum('uaE,scE->uasc', l1, r1)
    P3 = np.einsum('uaE,vbEF,scF->uavbsc', l1, rho, r1, optimize=True)
    return P2, P3

def symmetrise(P3):
    perms = ['uavbsc', 'uascvb', 'vbuasc', 'vbscua', 'scuavb', 'scvbua']
    return sum(np.einsum(p + '->uavbsc', P3) for p in perms) / 6

INT = ['x', 'y', 'z', "x'", 'w', "w'"]
blocks = [(l, b) for l, b in ut.live_blocks(UP + 'b89c4477-Evolution_three_rho.tex') if l >= 178]
src_blocks = [(l, b) for l, b in blocks if l < 253]
can_blocks = [(l, b) for l, b in blocks if l >= 253]

Rg = rng.normal(size=(S, NA, S, NA, S, NA)) + 1j * rng.normal(size=(S, NA, S, NA, S, NA))
cases = {
  'random classical symmetric tensor': (None, None),
  'baryon (singlet)': (charges([1, 4, 6], 'qqq'), True),
  'q q q, non-singlet state': (charges([1, 4, 6], 'qqq'), False),
  'q q qbar qbar ... (q at 0,2; qb at 5)': (charges([0, 2, 5], ['q', 'q', 'qb']), False),
}
for name, (rho, sing) in cases.items():
    if rho is None:
        P2, P3 = None, Rg
    else:
        psi = state(rho, sing)
        P2, P3 = correlators(rho, psi)
    P3 = symmetrise(P3) if MODE == 'sym' else P3
    ev = te.Evaluator(lat, P2=P2, P3=P3)
    print('====', name, ' |<rho rho rho>| =', np.abs(P3).max())
    tot = 0
    for l, b in src_blocks:
        v, m = ut.evaluate(ev, b, INT)
        tot += v
        print(f'  source L{l:3d}: {len(m):3d} monomials  value {v.real:+.6e}{v.imag:+.6e}i')
    print(f'  SUM of source rho^3 terms     : {tot.real:+.6e}{tot.imag:+.6e}i   (2 Re = {2*tot.real:+.3e})')
    tc = 0
    for l, b in can_blocks:
        v, m = ut.evaluate(ev, b, INT)
        tc += v
        print(f'  cancellation L{l:3d}: {len(m):3d} monomials  value {v.real:+.3e}{v.imag:+.3e}i')
    print(f'  SUM of cancellation blocks    : {tc.real:+.6e}{tc.imag:+.6e}i')
