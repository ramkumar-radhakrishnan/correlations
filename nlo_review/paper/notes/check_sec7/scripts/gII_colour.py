#!/usr/bin/env python3
# gII_colour.py -- colour checks of Group II (draft Single_gluon_production_at_NLO_1, Sec. 7.1/7.2):
#   (7.17)/(7.19)/(7.34) operators, (7.18), (7.20), (7.35) averages, the operator identity (7.44)-(7.45),
#   the average (7.46), the quadratic part (7.21)-(7.25) -> (7.26)-(7.30), and proposed simplified forms.
# Method: exact expectation values in colour-singlet projectile states built from explicit SU(N) charge
# matrices (baryon eps_{ijk} and q-qbar dipole, particles grouped into lattice sites; delta^(2) -> Kronecker),
# random adjoint Wilson lines U^{ab}=2tr(t^a V t^b V^dag) at every label. Charges: rho^a(site)=sum t^a(particle),
# antiquark generator -t^{aT}; [rho^a(x),rho^b(y)] = i f^{abc} rho^c(x) delta_xy is checked.
# Run: python3 -I gII_colour.py
import itertools, functools, numpy as np
_einsum = np.einsum
np.einsum = functools.partial(_einsum, optimize='greedy')
rng = np.random.default_rng(20261229)

def gellmann(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k; m *= 1 / np.sqrt(2 * k * (k + 1)); T.append(m)
    return np.array(T)

def setup(N):
    t = gellmann(N); A = len(t)
    f = np.real(-2j * np.einsum('aij,bjk,cki->abc', t, t, t) + 2j * np.einsum('bij,ajk,cki->abc', t, t, t))
    d = np.real(2 * np.einsum('aij,bjk,cki->abc', t, t, t) + 2 * np.einsum('bij,ajk,cki->abc', t, t, t))
    T = -1j * f            # (T^e)_{bc} = -i f^{ebc}
    D = d.astype(complex)  # (D^e)_{bc} = d^{ebc}
    return t, f, d, T, D, A

def randSU(N):
    z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / np.sqrt(2)
    q, r = np.linalg.qr(z); q = q @ np.diag(np.diag(r) / abs(np.diag(r)))
    return q / np.linalg.det(q) ** (1 / N)

def adj(V, t):
    return np.real(2 * np.einsum('aij,jk,bkl,li->ab', t, V, t, V.conj().T))

# ---------------- projectile states ----------------
def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms: out = np.kron(out, m)
    return out

def particle_ops(t, kinds):
    """generators of each particle on the tensor product space; kinds: 'q' or 'qb'"""
    N = t.shape[1]; n = len(kinds); I = np.eye(N)
    ops = []
    for p, k in enumerate(kinds):
        g = t if k == 'q' else -np.transpose(t, (0, 2, 1))
        ops.append(np.array([kron_list([g[a] if s == p else I for s in range(n)]) for a in range(len(t))]))
    return ops

def baryon(N):
    psi = np.zeros(N ** N, complex)
    for perm in itertools.permutations(range(N)):
        sgn = np.linalg.det(np.eye(N)[list(perm)])
        idx = 0
        for p in perm: idx = idx * N + p
        psi[idx] = sgn
    return psi / np.linalg.norm(psi)

def dipole(N):
    psi = np.zeros(N * N, complex)
    for i in range(N): psi[i * N + i] = 1
    return psi / np.linalg.norm(psi)

def make_states(t, N):
    """list of (name, psi, site->rho operators)"""
    out = []
    # dipole: q at site 0, qbar at site 1
    ops = particle_ops(t, ['q', 'qb']); out.append(('dipole', dipole(N), {0: ops[0], 1: ops[1]}))
    # baryon: N quarks, grouped into sites
    ops = particle_ops(t, ['q'] * N); psi = baryon(N)
    if N == 3:
        out.append(('baryon[1|2|3]', psi, {0: ops[0], 1: ops[1], 2: ops[2]}))
        out.append(('baryon[12|3]', psi, {0: ops[0] + ops[1], 1: ops[2]}))
    if N == 4:
        out.append(('baryon[1|2|3|4]', psi, {0: ops[0], 1: ops[1], 2: ops[2], 3: ops[3]}))
        out.append(('baryon[12|3|4]', psi, {0: ops[0] + ops[1], 1: ops[2], 2: ops[3]}))
    return out

# ---------------- colour operators of the draft ----------------
def ev(psi, M): return psi.conj() @ M @ psi

class Ctx:
    def __init__(s, N):
        s.N = N; s.t, s.f, s.d, s.T, s.D, s.A = setup(N)
        s.cA = N / ((N * N - 4) * (N * N - 1)) if N > 2 else 0.0

def beta_t(c, U, w):
    return np.einsum('cbr,ac->abr', c.f, U[w]) - np.einsum('acd,cb,dr->abr', c.f, U['z'], U['x'])

def terms_1a(c, U, dxy=None):
    """(7.17): [U^{ac'}(w'){rho^{c'}(x'),rho^b(y)} - U^{c'b}(z)U^{ad'}(x')U^{c'e'}(y){rho^{d'}(x'),rho^{e'}(y)}]
               x [f^{cbd}U^{ac}(w)rho^d(x) - f^{acd}U^{cb}(z)U^{de}(x)rho^e(x)]"""
    alpha = np.einsum('ap,bq->abpq', U['wp'], np.eye(c.A)) - np.einsum('cb,ap,cq->abpq', U['z'], U['xp'], U['y'])
    C = np.einsum('abpq,abr->pqr', alpha, beta_t(c, U, 'w'))
    return [(C, ('xp', 'y', 'x')), (np.transpose(C, (1, 0, 2)), ('y', 'xp', 'x'))]

def terms_1b(c, U, dxy=None):
    """(7.19): [f^{c'bd'}U^{ac'}(w')rho^{d'}(x) - f^{ac'd'}U^{c'b}(z)U^{d'e'}(x)rho^{e'}(x)]
               x [U^{ac}(w){rho^c(x'),rho^b(y)} - U^{cb}(z)U^{ad}(x')U^{ce}(y){rho^d(x'),rho^e(y)}]"""
    alpha = np.einsum('ap,bq->abpq', U['w'], np.eye(c.A)) - np.einsum('cb,ap,cq->abpq', U['z'], U['xp'], U['y'])
    C = np.einsum('abr,abpq->rpq', beta_t(c, U, 'wp'), alpha)
    return [(C, ('x', 'xp', 'y')), (np.transpose(C, (0, 2, 1)), ('x', 'y', 'xp'))]

def terms_3(c, U, dxy=None):
    """(7.34): [U^{c'd'}(y)U^{ab'}(x')U^{c'b}(z)rho^{d'}(y)rho^{b'}(x') - U^{ab'}(x')rho^b(y)rho^{b'}(x')] x [beta]"""
    alpha = np.einsum('cq,ap,cb->abqp', U['y'], U['xp'], U['z']) - np.einsum('ap,bq->abqp', U['xp'], np.eye(c.A))
    C = np.einsum('abqp,abr->qpr', alpha, beta_t(c, U, 'w'))
    return [(C, ('y', 'xp', 'x'))]

def terms_A(c, U, dxy):
    """(7.45) without c.c.: {[U^{ab'}(w')-U^{ab'}(x')]{rho^{b'}(x'),rho^b(y)}
          + i delta(x'-y) f^{ac'h}U^{hg}(x')[U^{c'b}(x')-U^{c'b}(z)]rho^g(x')} x [beta]"""
    beta = beta_t(c, U, 'w')
    C = np.einsum('ap,abr->pbr', U['wp'] - U['xp'], beta)
    out = [(C, ('xp', 'y', 'x')), (np.transpose(C, (1, 0, 2)), ('y', 'xp', 'x'))]
    if dxy:
        gam = np.einsum('ach,hg,cb->abg', c.f, U['xp'], U['xp'] - U['z'])
        out.append((1j * np.einsum('abg,abr->gr', gam, beta), ('xp', 'x')))
    return out

def terms_quad(c, U, dxy=None):
    """(7.21)-(7.25) colour"""
    f = c.f; N = c.N
    t1 = np.einsum('cbp,ebq,ac,ae->pq', f, f, U['wp'], U['w'])                 # f^{c'bd'}f^{cbd}U^{ac'}(w')U^{ac}(w)
    t2 = np.einsum('cbp,aed,ac,eb,dq->pq', f, f, U['wp'], U['z'], U['x'])       # f^{c'bd'}f^{acd}U^{ac'}(w')U^{cb}(z)U^{de}(x)
    t3 = np.einsum('acd,ebg,ae,cb,dp->pg', f, f, U['w'], U['z'], U['xp'])       # f^{ac'd'}f^{cbd}U^{ac}(w)U^{c'b}(z)U^{d'e'}(x')
    t4 = N * np.einsum('dp,dq->pq', U['xp'], U['x'])
    return [(t1 - t2 - t3 + t4, ('xp', 'x'))]

def expect(psi, R, terms):
    tot = 0
    for C, labs in terms:
        v = psi
        for l in reversed(labs):                      # rightmost charge acts first
            v = np.einsum('aij,...j->a...i', R[l], v)
        E = np.einsum('i,...i->...', psi.conj(), v)  # E[p,q,(r)] = <rho^p(l1) rho^q(l2) (rho^r(l3))>
        sub = 'pqr'[:len(labs)]
        tot = tot + np.einsum(sub + ',' + sub + '->', C, E)
    return tot

def operator(R, terms):
    tot = 0
    for C, labs in terms:
        if len(labs) == 3:
            M = np.einsum('pqr,pij,qjk,rkl->il', C, R[labs[0]], R[labs[1]], R[labs[2]], optimize=True)
        else:
            M = np.einsum('pq,pij,qjk->ik', C, R[labs[0]], R[labs[1]], optimize=True)
        tot = tot + M
    return tot

# ---------------- averaged forms printed in the draft ----------------
def Tr(M): return np.trace(M)
def fd(c, A_, B_):    # f^{hmn} d^{hst} A^{ns} B^{tm}
    return np.einsum('hmn,hst,ns,tm->', c.f, c.d, A_, B_)
def TT(c, A_, B_):    # Tr{T^e A T^e B}
    return np.einsum('eij,jk,ekl,li->', c.T, A_, c.T, B_)
def TD(c, A_, B_):    # Tr{T^h A D^h B}
    return np.einsum('eij,jk,ekl,li->', c.T, A_, c.D, B_)

def avg_718(c, U, sig, n, dl):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    S = (fd(c, Ud['x'] @ U['z'], Ud['wp'] @ U['x']) - fd(c, Ud['x'] @ U['y'], Ud['xp'] @ U['x'])
         + fd(c, Ud['z'] @ U['y'], Ud['xp'] @ U['w']))
    out = -2 * c.cA * sig('xp', 'y', 'x') * S
    b1 = (N * Tr(Ud['x'] @ U['xp']) + N * Tr(Ud['w'] @ U['wp']) - TT(c, Ud['x'] @ U['z'], Ud['z'] @ U['wp'])
          - TT(c, Ud['x'] @ U['z'], Ud['w'] @ U['xp']))
    b2 = (N * Tr(Ud['x'] @ U['y']) + N * Tr(Ud['w'] @ U['wp']) - TT(c, Ud['x'] @ U['z'], Ud['z'] @ U['wp'])
          - TT(c, Ud['x'] @ U['w'], Ud['z'] @ U['y']))
    out += (1 / (N * N - 1)) * (1j * dl('y', 'x') * n('x', 'xp') * b1 - 1j * dl('xp', 'x') * n('x', 'y') * b2)
    return out

def avg_720(c, U, sig, n, dl):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    S = (fd(c, Ud['x'] @ U['z'], Ud['w'] @ U['x']) - fd(c, Ud['x'] @ U['y'], Ud['xp'] @ U['x'])
         + fd(c, Ud['z'] @ U['y'], Ud['xp'] @ U['wp']))
    out = -2 * c.cA * sig('x', 'xp', 'y') * S
    b1 = (N * Tr(Ud['x'] @ U['y']) + N * Tr(Ud['w'] @ U['wp']) - TT(c, Ud['x'] @ U['z'], Ud['z'] @ U['w'])
          - TT(c, Ud['x'] @ U['wp'], Ud['z'] @ U['y']))
    b2 = (N * Tr(Ud['x'] @ U['xp']) + N * Tr(Ud['w'] @ U['wp']) - TT(c, Ud['x'] @ U['z'], Ud['z'] @ U['w'])
          - TT(c, Ud['x'] @ U['z'], Ud['wp'] @ U['xp']))
    out += (1 / (N * N - 1)) * (1j * dl('xp', 'x') * n('x', 'y') * b1 - 1j * dl('y', 'x') * n('x', 'xp') * b2)
    return out

def avg_735(c, U, sig, n, dl):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    S = (fd(c, Ud['x'] @ U['y'], Ud['xp'] @ U['x']) + fd(c, Ud['x'] @ U['xp'], Ud['z'] @ U['x'])
         - fd(c, Ud['z'] @ U['y'], Ud['xp'] @ U['w']))
    out = -c.cA * sig('y', 'xp', 'x') * S
    b1 = (N * Tr(Ud['x'] @ U['y']) + N * Tr(Ud['y'] @ U['w']) - TT(c, Ud['x'] @ U['y'], Ud['y'] @ U['z'])
          - TT(c, Ud['y'] @ U['z'], Ud['z'] @ U['w']))
    b2 = (N * Tr(Ud['x'] @ U['y']) - N * Tr(Ud['x'] @ U['z']) + N * Tr(Ud['x'] @ U['w'])
          - TT(c, Ud['x'] @ U['w'], Ud['z'] @ U['y']))
    b3 = (N * Tr(Ud['x'] @ U['xp']) + N * Tr(Ud['xp'] @ U['w']) - TT(c, Ud['x'] @ U['xp'], Ud['xp'] @ U['z'])
          - TT(c, Ud['x'] @ U['z'], Ud['w'] @ U['xp']))
    out += (1 / (N * N - 1)) * (0.5j * dl('xp', 'y') * n('y', 'x') * b1 + 0.5j * dl('xp', 'x') * n('x', 'y') * b2
                                - 0.5j * dl('y', 'x') * n('x', 'xp') * b3)
    return out

def avg_746(c, U, sig, n, dl):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    out = -2 * c.cA * sig('xp', 'y', 'x') * fd(c, Ud['x'] @ U['z'], (Ud['wp'] - Ud['xp']) @ U['x'])
    b1 = N * Tr((Ud['wp'] - Ud['xp']) @ U['w']) - TT(c, Ud['x'] @ U['z'], (Ud['wp'] - Ud['xp']) @ U['x'])
    b2 = N * Tr((Ud['wp'] - Ud['x']) @ U['w']) - TT(c, Ud['x'] @ U['z'], (Ud['wp'] - Ud['x']) @ U['x'])
    b3 = (TT(c, Ud['w'] @ U['xp'], (Ud['xp'] - Ud['z']) @ U['w'])
          - TT(c, U['xp'] @ Ud['x'], U['z'] @ (Ud['xp'] - Ud['z'])))
    out += (1j / (N * N - 1)) * (dl('y', 'x') * n('xp', 'x') * b1 - dl('xp', 'x') * n('x', 'y') * b2
                                 + dl('xp', 'y') * n('xp', 'x') * b3)
    return out

def avg_746_simpl(c, U, sig, n, dl):
    """proposed form: every term a product of two differences (see note, Eq. (S2))"""
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    I = np.eye(c.A)
    out = -2 * c.cA * sig('xp', 'y', 'x') * fd(c, Ud['x'] @ (U['z'] - U['x']), (Ud['wp'] - Ud['xp']) @ U['x'])
    def con(Dp):   # Dp = U^dag(w') - U^dag(p), p = x' or x
        return (N * Tr(Dp @ (U['w'] - U['z'])) - TT(c, Ud['z'] @ (U['x'] - U['z']), Dp @ U['z']))
    b1 = con(Ud['wp'] - Ud['xp']); b2 = con(Ud['wp'] - Ud['x'])
    b3 = b3_simpl(c, U)
    out += (1j / (N * N - 1)) * (dl('y', 'x') * n('xp', 'x') * b1 - dl('xp', 'x') * n('x', 'y') * b2
                                 + dl('xp', 'y') * n('xp', 'x') * b3)
    return out

def b3_simpl(c, U):
    """contact delta(x'-y) of (7.46) written with two differences:
       f^{ac'h}U^{hg}(x')[U(x')-U(z)]^{c'b} beta^{ab}_g ,
       beta^{ab}_r = -f^{acd}{[U(z)-U(w)]^{cb}U^{dr}(x)+U^{cb}(w)[U(x)-U(w)]^{dr}}"""
    f = c.f
    gam = np.einsum('ach,hg,cb->abg', f, U['xp'], U['xp'] - U['z'])
    beta = -(np.einsum('acd,cb,dr->abr', f, U['z'] - U['w'], U['x']) + np.einsum('acd,cb,dr->abr', f, U['w'], U['x'] - U['w']))
    return np.einsum('abg,abg->', gam, beta)

def avg_726(c, U, n):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    br = (N * Tr((Ud['wp'] - Ud['z']) @ (U['w'] - U['z'])) + N * Tr((Ud['xp'] - Ud['z']) @ (U['x'] - U['z']))
          - TT(c, Ud['z'] @ (U['x'] - U['z']), (Ud['wp'] - Ud['z']) @ U['z'])
          - TT(c, Ud['z'] @ (U['xp'] - U['z']), (Ud['w'] - Ud['z']) @ U['z']))
    return n('xp', 'x') / (N * N - 1) * br

# jhep_final (verified reference) forms for the 1a part, rows/S-II_I-3.tex and S-II_I-2.tex (K^(1) = -K1)
def jhep_1a(c, U, sig, n, dl):
    N = c.N; Ud = {k: v.T for k, v in U.items()}
    S = (-TD(c, Ud['z'] @ (U['wp'] - U['xp']), (Ud['x'] - Ud['z']) @ U['z'])
         + TD(c, Ud['z'] @ (U['z'] - U['y']), Ud['xp'] @ (U['w'] - U['z']))
         - TD(c, Ud['xp'] @ (U['x'] - U['z']), (Ud['z'] - Ud['y']) @ U['xp']))
    out = c.cA * 2j * sig('xp', 'y', 'x') * S
    b1 = (N * Tr((Ud['wp'] - Ud['xp']) @ (U['w'] - U['z'])) - TT(c, Ud['z'] @ (U['x'] - U['z']), (Ud['wp'] - Ud['xp']) @ U['z'])
          + TT(c, Ud['z'] @ (U['z'] - U['x']), Ud['xp'] @ (U['w'] - U['z']))
          - TT(c, Ud['xp'] @ (U['x'] - U['z']), (Ud['z'] - Ud['x']) @ U['xp']))
    b2 = (N * Tr((Ud['wp'] - Ud['x']) @ (U['w'] - U['z'])) - TT(c, Ud['z'] @ (U['x'] - U['z']), (Ud['wp'] - Ud['x']) @ U['z'])
          + TT(c, Ud['z'] @ (U['z'] - U['y']), Ud['x'] @ (U['w'] - U['z']))
          - TT(c, Ud['x'] @ (U['x'] - U['z']), (Ud['z'] - Ud['y']) @ U['x']))
    out += (1 / (N * N - 1)) * (1j * dl('y', 'x') * n('x', 'xp') * b1 - 1j * dl('xp', 'x') * n('x', 'y') * b2)
    return out     # jhep: (+i c) K^(1) [..], K^(1) = -K1; draft (7.17): (-i c) K1 O_1a -> [..] = <O_1a>

# ---------------- driver ----------------
def main():
    worst = {}
    def rec(key, a, b):
        r = abs(a - b) / max(abs(a), abs(b), 1e-9)   # floor: configurations where both vanish (|.|<1e-12) are not relative tests
        worst[key] = max(worst.get(key, 0.0), r)
    def recm(key, M1, M2):
        worst[key] = max(worst.get(key, 0.0), np.abs(M1 - M2).max() / max(np.abs(M1).max(), 1e-12))
    ctrl = []; ncase = 0; viol = set()
    import sys, time
    for N in (3, 4):
        c = Ctx(N)
        for name, psi, R0 in make_states(c.t, N):
            dim = len(psi); t0 = time.time()
            for s_, Rs in R0.items():
                comm = np.einsum('aij,bjk->abik', Rs, Rs) - np.einsum('bij,ajk->abik', Rs, Rs)
                assert np.abs(comm - 1j * np.einsum('abc,cik->abik', c.f, Rs)).max() < 1e-12
            sites = list(R0.keys())
            for assign in itertools.product(sites, repeat=3):      # sites of (x', y, x)
                lab = dict(xp=assign[0], y=assign[1], x=assign[2])
                Us = {s_: adj(randSU(N), c.t) for s_ in sites}
                U = {k: Us[v] for k, v in lab.items()}
                for g in ('z', 'w', 'wp'): U[g] = adj(randSU(N), c.t)
                R = {k: R0[v] for k, v in lab.items()}
                dl = lambda a, b: 1.0 if lab[a] == lab[b] else 0.0
                dxy = dl('xp', 'y')
                n = lambda a, b: expect(psi, R, [(np.eye(c.A), (a, b))])
                sig = lambda a, b, cc: expect(psi, R, [(c.d / 6, p) for p in itertools.permutations((a, b, cc))])
                # f^{abc}<{rho^a(x')rho^b(y)rho^c(x)}_sym>: an ordering pi of the three (index, point) pairs carries sgn(pi) f
                perms = list(itertools.permutations((0, 1, 2))); L3 = ('xp', 'y', 'x')
                gf = expect(psi, R, [(np.linalg.det(np.eye(3)[list(p)]) * c.f / 6, tuple(L3[i] for i in p)) for p in perms])
                if abs(gf) > 1e-10:          # state violates assumption (A2) for this configuration: skip, but record
                    viol.add((N, name, assign)); continue
                worst['A2: |<f^{abc}{rho rho rho}_sym>| in the cases used'] = max(worst.get('A2: |<f^{abc}{rho rho rho}_sym>| in the cases used', 0), abs(gf))
                T1a, T1b, T3, TA = terms_1a(c, U), terms_1b(c, U), terms_3(c, U), terms_A(c, U, dxy)
                e1a = expect(psi, R, T1a); e1b = expect(psi, R, T1b); e3 = expect(psi, R, T3); eA = expect(psi, R, TA)
                rec('N=%d (7.18) vs <(7.17)>' % N, e1a, avg_718(c, U, sig, n, dl))
                rec('N=%d jhep S-II.I-3,-2 (1a part) vs <(7.17)>' % N, e1a, jhep_1a(c, U, sig, n, dl))
                rec('N=%d (7.20) vs <(7.19)>' % N, e1b, avg_720(c, U, sig, n, dl))
                rec('N=%d (7.35) vs <(7.34)>' % N, e3, avg_735(c, U, sig, n, dl))
                rec('N=%d <(7.17)>+2<(7.34)> vs <(7.45)>' % N, e1a + 2 * e3, eA)
                rec('N=%d (7.46) vs <(7.45)>' % N, eA, avg_746(c, U, sig, n, dl))
                rec('N=%d (S2) two-difference form vs <(7.45)>' % N, eA, avg_746_simpl(c, U, sig, n, dl))
                rec('N=%d (7.26)-(7.30) colour vs <(7.21)-(7.25) colour>' % N, expect(psi, R, terms_quad(c, U)), avg_726(c, U, n))
                if dim <= 30:     # operator (matrix) identities on the small spaces
                    recm('N=%d operator: (7.17)+2(7.34) = (7.45)' % N, operator(R, T1a) + 2 * operator(R, T3), operator(R, TA))
                    Usw = dict(U); Usw['w'], Usw['wp'] = U['wp'], U['w']
                    recm("N=%d operator: (7.19)(w,w') = [(7.17)(w',w)]^dagger" % N, operator(R, T1b), operator(R, terms_1a(c, Usw)).conj().T)
                if N == 3 and name == 'dipole' and assign == (0, 1, 1):
                    ctrl.append(abs(e1a - avg_718(c, U, sig, n, lambda a, b: 0.0)) / abs(e1a))
                    ctrl.append(abs(eA - avg_746(c, U, sig, n, lambda a, b: 0.0 if (a, b) == ('xp', 'y') else dl(a, b))) / abs(eA))
                ncase += 1
            print('  done N=%d %s (dim %d) %.0fs' % (N, name, dim, time.time() - t0), file=sys.stderr, flush=True)
    for k, v in worst.items(): print('%-62s max rel. dev. %.1e' % (k, v))
    print('states/configurations skipped because they violate (A2):', sorted(viol))
    print('relative deviations use the floor max(|a|,|b|,1e-9); typical |values| are O(0.01-1)')
    print('cases: %d (SU(3), SU(4); dipole and baryon states; all coincidence patterns of x\', y, x)' % ncase)
    print('control: (7.18) with its contact terms dropped, y=x: rel. dev. %.2f (must be O(1))' % ctrl[0])

if __name__ == '__main__':
    main()
