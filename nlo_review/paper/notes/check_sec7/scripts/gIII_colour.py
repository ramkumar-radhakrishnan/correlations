# gIII_colour.py -- independent numerical check of the colour structures of Group III and of Sec. 7.2 of the author's
# draft Single_gluon_production_at_NLO_1.pdf (Eqs. (7.33)-(7.49)), at the OPERATOR level with explicit charge matrices.
#
# Method.  Transverse positions are lattice sites.  The charges are rho^a(s) = generators of an irrep on site s
# (tensor product over sites), so that [rho^a(s), rho^b(t)] = i f^{abc} rho^c(s) delta_{st}: the lattice delta
# delta_{st} (unit cell) replaces delta^{(2)}.  The points x', y, x that carry charges are assigned to sites in all
# 27 ways (coincident points = same site, i.e. the contact terms are included); the other points (w, w', z, y') get
# independent random adjoint Wilson lines.  For a colour-singlet state psi of the sites we compare
#   (a) operator identities between the printed operators (I.IV = III.I colour, II.1b = (II.1a)^dagger,
#       N^(A) = II.1a + 2 III.II, N^(B) = III.3a + 2 III.5 + 2 III.6) as matrices, for every site assignment;
#   (b) <psi| printed operator |psi>  with  the printed colour-singlet average evaluated with
#       sigma(s1,s2,s3) = <d^{efg}{rho^e(s1) rho^f(s2) rho^g(s3)}_sym>  and  n(s,t) = <rho^f(s) rho^f(t)>
#       computed from the same psi (and the lattice delta in the contact terms).
# Common c-number factors (prefactor, kernel, phases, p^+ integral) are the same on both sides and are dropped;
# for rows with an L(y') and an L(z) part (instantaneous term) the two are checked separately.
# (c) four-site states: the printed averages miss the f^{abc} part of the three-point function, which global
#     colour invariance does not remove (see gIII_fpart.py); with it added the averages are exact again.
# Run: python3 -I gIII_colour.py  -> gIII_colour.log
import sys, os, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../../../final_explicit/scripts'))
from fe_colour import SUN
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
E = lambda sub, *ops: np.einsum(sub, *ops, optimize=True)

class Model:
    """charges on lattice sites; all matrix elements are reduced to the tensors
    G3[s1,s2,s3]^{pqr} = <u| rho^p(s1) rho^q(s2) rho^r(s3) |v>,  G2[s1,s2]^{pq} = <u| rho^p(s1) rho^q(s2) |v>"""
    def __init__(s, S, reps):
        s.S = S; n = S.n; s.ns = len(reps)
        dims = [r.shape[1] for r in reps]; I = [np.eye(d) for d in dims]
        def op(site, a):
            m = np.array([[1.0 + 0j]])
            for k in range(s.ns): m = np.kron(m, reps[site][a] if k == site else I[k])
            return m
        s.R = [np.array([op(si, a) for a in range(n)]) for si in range(s.ns)]
        s.D = s.R[0].shape[1]
        Q = sum(s.R[si] for si in range(s.ns))
        M = sum(Q[a].conj().T @ Q[a] for a in range(n)); w, v = np.linalg.eigh(M)
        s.sing = v[:, w < 1e-9]
    def tensors(s, u, v):
        R = s.R; ns = s.ns
        V1 = [E('rij,j->ri', R[k], v) for k in range(ns)]
        V2 = {(b, c): E('qij,rj->qri', R[b], V1[c]) for b in range(ns) for c in range(ns)}
        G3 = {(a, b, c): E('i,pij,qrj->pqr', u.conj(), R[a], V2[(b, c)]) for a in range(ns) for b in range(ns) for c in range(ns)}
        G2 = {(a, b): E('i,pij,qj->pq', u.conj(), R[a], V1[b]) for a in range(ns) for b in range(ns)}
        return G3, G2
    def state(s, rng):
        c = rng.normal(size=s.sing.shape[1]) + 1j * rng.normal(size=s.sing.shape[1])
        p = s.sing @ c; s.psi = p / np.linalg.norm(p)
        S = s.S
        s.G3, s.G2 = s.tensors(s.psi, s.psi)
        s.n2 = {k: np.einsum('ff->', g) for k, g in s.G2.items()}
        s.sig = {}; s.tau = {}
        for t in itertools.product(range(s.ns), repeat=3):
            sd = 0; sf = 0
            for p_ in itertools.permutations(range(3)):
                sgn = np.linalg.det(np.eye(3)[list(p_)])
                tt = (t[p_[0]], t[p_[1]], t[p_[2]])
                sd = sd + E('abc,abc->', S.d, s.G3[tt]); sf = sf + sgn * E('abc,abc->', S.f, s.G3[tt])
            s.sig[t] = sd / 6; s.tau[t] = sf / 6
        # a random bra/ket pair (not singlets) for the operator identities
        D = s.D
        s.u = rng.normal(size=D) + 1j * rng.normal(size=D); s.v = rng.normal(size=D) + 1j * rng.normal(size=D)
        s.H3, s.H2 = s.tensors(s.u, s.v)      # <u|..|v>
        s.K3, s.K2 = s.tensors(s.v, s.u)      # <v|..|u>
    # matrix elements of ordered products with c-number colour tensors:  which = 'psi' | 'uv' | 'vu'
    def T3(s, which): return {'psi': s.G3, 'uv': s.H3, 'vu': s.K3}[which]
    def T2(s, which): return {'psi': s.G2, 'uv': s.H2, 'vu': s.K2}[which]
    def op3(s, C, st, w='psi'): return E('pqr,pqr->', C, s.T3(w)[tuple(st)])
    def op3a(s, C, st, w='psi'):   # C^{pqr} rho^p(1) {rho^q(2), rho^r(3)}
        G = s.T3(w); return E('pqr,pqr->', C, G[tuple(st)]) + E('pqr,prq->', C, G[(st[0], st[2], st[1])])
    def op3b(s, C, st, w='psi'):   # C^{pqr} {rho^p(1), rho^q(2)} rho^r(3)
        G = s.T3(w); return E('pqr,pqr->', C, G[tuple(st)]) + E('pqr,qpr->', C, G[(st[1], st[0], st[2])])
    def op2(s, C, st, w='psi'): return E('pq,pq->', C, s.T2(w)[tuple(st)])

# ----------------------------------------------------------------------------------------------------------------
# colour tensors of the printed operators (draft), with U a dict of adjoint Wilson lines
def Rr(S, U):   # R^{ab}_E rho^E(x):  f^{cbE} U^{ac}(w) - f^{acd} U^{cb}(z) U^{dE}(x)
    return E('cbE,ac->abE', S.f, U['w']) - E('acd,cb,dE->abE', S.f, U['z'], U['x'])
def Lv(U, v): return U[v] - U['xp']
def T_I4(S, U):   # (7.12): [U^{ab'}(x')-U^{ab'}(w')] rho^{b'}(x') [f^{cdc'} U^{ac}(w) U^{bd}(z) U^{be}(y) rho^e(y) rho^{c'}(x) - f^{abc} U^{be}(y) U^{cd}(x) rho^e(y) rho^d(x)]
    L = U['xp'] - U['wp']
    return E('aB,ckC,ac,bk,be->BeC', L, S.f, U['w'], U['z'], U['y']) - E('aB,abc,be,cd->Bed', L, S.f, U['y'], U['x'])
def T_III1(S, U):  # (7.33), order x', y, x
    R = Rr(S, U)
    return E('aB,kD,kb,abE->BDE', U['xp'], U['y'], U['z'], R) - E('Db,De,aC,abE->CeE', U['z'], U['y'], U['wp'], R)
def T_III2(S, U):  # (7.34), order y, x', x
    R = Rr(S, U)
    return E('kD,aB,kb,abE->DBE', U['y'], U['xp'], U['z'], R) - E('aB,abE->bBE', U['xp'], R)
def T_1a(S, U):    # (7.17): [U^{ac'}(w'){rho^{c'}(x'),rho^b(y)} - U^{c'b}(z) U^{ad'}(x') U^{c'e'}(y){rho^{d'}(x'),rho^{e'}(y)}] R ; type {rr}r, order x', y, x
    R = Rr(S, U)
    return E('aC,abE->CbE', U['wp'], R) - E('kb,aD,ke,abE->DeE', U['z'], U['xp'], U['y'], R)
def T_1b(S, U):    # (7.19): [f^{c'bd'} U^{ac'}(w') rho^{d'}(x) - f^{ac'd'} U^{c'b}(z) U^{d'e'}(x) rho^{e'}(x)] [U^{ac}(w){rho^c(x'),rho^b(y)} - U^{cb}(z)U^{ad}(x')U^{ce}(y){rho^d(x'),rho^e(y)}]; type r{rr}, order x, x', y
    Rp = E('kbD,ak->abD', S.f, U['wp']) - E('akd,kb,dE->abE', S.f, U['z'], U['x'])
    return E('abE,ac->Ecb', Rp, U['w']) - E('abE,cb,ad,ce->Ede', Rp, U['z'], U['xp'], U['y'])
def T_A3(S, U):    # (7.45) cubic part: [U^{ab'}(w') - U^{ab'}(x')] {rho^{b'}(x'), rho^b(y)} R ; type {rr}r
    return E('aB,abE->BbE', U['wp'] - U['xp'], Rr(S, U))
def T_A2(S, U):    # (7.45) contact part (coefficient i delta(x'-y)): f^{ac'h} U^{hg}(x') [U^{c'b}(x') - U^{c'b}(z)] rho^g(x') R rho(x)
    return E('akh,hg,kb,abE->gE', S.f, U['xp'], U['xp'] - U['z'], Rr(S, U))
def T_3a(S, U, v):  # (7.36): rho^{e'}(x'){rho(y), rho(x)}, type r{rr}
    Lz = Lv(U, v)
    return E('kla,lQ,kE,aP->EPQ', S.f, U['z'], Lz, U['w']) - E('kla,lb,kE,cb,aP,cQ->EPQ', S.f, U['z'], Lz, U['z'], U['y'], U['x'])
def T_3b(S, U, v):  # (7.38): [f^{c'd'a}U^{c'e'}(v)U^{d'b}(z) - f^{c'd'a}U^{d'b}(z)U^{c'e'}(x')] rho^{e'}(x') R rho(x)
    return E('kla,kE,lb,abF->EF', S.f, Lv(U, v), U['z'], Rr(S, U))
def T_5(S, U, v):   # (7.40): order x', x, y
    return E('kca,kE,ce,ad->Eed', S.f, Lv(U, v), U['x'], U['y'] - U['w'])
def T_6(S, U, v):   # (7.42): order x', y, x
    return E('kla,kE,ad,le->Ede', S.f, Lv(U, v), U['y'], U['x'] - U['z'])
def T_B3(S, U, v):  # (7.48) cubic part: f^{c'd'a}[U^{c'p}(v)-U^{c'p}(x')] rho^p(x') [U^{ac}(w)-U^{ac}(y)][U^{d'b}(z)-U^{d'b}(x)]{rho^c(y),rho^b(x)}
    return E('kla,kP,ac,lb->Pcb', S.f, Lv(U, v), U['w'] - U['y'], U['z'] - U['x'])
def T_B2(S, U, v):  # (7.48) contact part (coefficient i delta(y-x)): f^{c'd'a}[U^{c'p}(v)-U^{c'p}(x')] rho^p(x') (f^{deg}U^{ad}(w)U^{d'e}(x) - f^{dbg}U^{ad}(x)U^{d'b}(z)) rho^g(x)
    return (E('kla,kP,deg,ad,le->Pg', S.f, Lv(U, v), S.f, U['w'], U['x']) - E('kla,kP,dbg,ad,lb->Pg', S.f, Lv(U, v), S.f, U['x'], U['z']))

# ----------------------------------------------------------------------------------------------------------------
# printed colour-singlet averages (draft), as functions of U, sigma(.,.,.), n(.,.), delta(.,.)
class Printed:
    def __init__(s, S, U, sig, n, dl):
        s.S, s.U, s.sig, s.n, s.dl = S, U, sig, n, dl; s.N = S.N; s.k3 = 1 / ((S.N**2 - 4) * (S.N**2 - 1)); s.c2 = 1 / (S.N**2 - 1)
    def M(s, a): return s.U[a]
    def Md(s, a): return s.U[a].T
    def D(s, a, b): return np.trace(s.U[a].T @ s.U[b])
    def tr(s, A): return np.trace(A)
    def Q(s, A, B): T = s.S.T; return E('eij,jk,ekl,li->', T, A, T, B)
    def G(s, A, B): return E('hmn,hst,ns,tm->', s.S.f, s.S.d, A, B)       # f^{hmn} d^{hst} [A]^{ns} [B]^{tm}
    def P(s, a, b): return s.U[a].T @ s.U[b]                              # U^dagger(a) U(b)
    def q(s, a, b, c, d): return s.Q(s.P(a, b), s.P(c, d))
    def g(s, a, b, c, d): return s.G(s.P(a, b), s.P(c, d))
    # (7.35)
    def III2(s):
        N, k3, c2, sg, n, dl, D, q, g = s.N, s.k3, s.c2, s.sig, s.n, s.dl, s.D, s.q, s.g
        return (-N * k3 * sg('y', 'xp', 'x') * (g('x', 'y', 'xp', 'x') + g('x', 'xp', 'z', 'x') - g('z', 'y', 'xp', 'w'))
                + c2 * (0.5j * dl('xp', 'y') * n('y', 'x') * (N * D('x', 'y') + N * D('y', 'w') - q('x', 'y', 'y', 'z') - q('y', 'z', 'z', 'w'))
                        + 0.5j * dl('xp', 'x') * n('x', 'y') * (N * D('x', 'y') - N * D('x', 'z') + N * D('x', 'w') - q('x', 'w', 'z', 'y'))
                        - 0.5j * dl('y', 'x') * n('x', 'xp') * (N * D('x', 'xp') + N * D('xp', 'w') - q('x', 'xp', 'xp', 'z') - q('x', 'z', 'w', 'xp'))))
    # (7.37)
    def III3a(s, v):
        N, k3, c2, sg, n, dl, D, q, g = s.N, s.k3, s.c2, s.sig, s.n, s.dl, s.D, s.q, s.g
        if v == 'yp':
            return (-2 * N * k3 * sg('xp', 'y', 'x') * (g('x', 'y', 'xp', 'x') - g('x', 'y', 'yp', 'x') - g('xp', 'z', 'w', 'xp') + g('yp', 'z', 'w', 'yp'))
                    + c2 * (1j * dl('xp', 'y') * n('y', 'x') * (-N * D('x', 'y') + q('x', 'y', 'y', 'yp') + q('y', 'z', 'z', 'w') - q('yp', 'z', 'z', 'w'))
                            - 1j * dl('xp', 'x') * n('x', 'y') * (-N * D('x', 'y') + q('x', 'y', 'y', 'yp') + q('x', 'z', 'z', 'w') - q('yp', 'z', 'z', 'w'))))
        return (-2 * N * k3 * sg('xp', 'y', 'x') * (g('x', 'y', 'xp', 'x') - g('x', 'y', 'z', 'x') - g('xp', 'z', 'w', 'xp'))
                + c2 * (1j * dl('xp', 'y') * n('y', 'x') * (-N * D('x', 'y') - N * D('z', 'w') + q('x', 'y', 'y', 'z') + q('y', 'z', 'z', 'w'))
                        - 1j * dl('xp', 'x') * n('x', 'y') * (-N * D('x', 'y') - N * D('z', 'w') + q('x', 'y', 'y', 'z') + q('x', 'z', 'z', 'w'))))
    # (7.39)
    def III3b(s, v):
        U = s.U; c2 = s.c2; N = s.N
        Ld = U[v].T - U['xp'].T
        return s.n('xp', 'x') * c2 * (N * s.tr(Ld @ (U['x'] - U['z'])) - s.Q(U['z'].T @ (U['w'] - U['z']), Ld @ U['z']))
    # (7.41)
    def III5(s, v):
        N, k3, c2, sg, n, dl, D, q, g = s.N, s.k3, s.c2, s.sig, s.n, s.dl, s.D, s.q, s.g
        return (-N * k3 * sg('xp', 'x', 'y') * (-g('x', 'y', 'xp', 'x') + g('x', 'y', v, 'x') - g('x', 'xp', 'w', 'x') + g('x', v, 'w', 'x'))
                + c2 * (0.5j * dl('xp', 'x') * n('x', 'y') * (-N * D('x', 'y') + N * D('x', 'w') + q('x', 'y', 'y', v) - q('x', v, v, 'w'))
                        + 0.5j * dl('y', 'x') * n('x', 'xp') * (-N * D('x', 'xp') + N * D('x', v) + q('x', 'xp', 'xp', 'w') - q('x', v, v, 'w'))
                        - 0.5j * dl('xp', 'y') * n('y', 'x') * (-N * D('x', 'y') + q('x', 'y', 'y', v) + q('x', 'y', 'y', 'w') - q('x', v, v, 'w'))))
    # (7.43)
    def III6(s, v):
        N, k3, c2, sg, n, dl, D, q, g = s.N, s.k3, s.c2, s.sig, s.n, s.dl, s.D, s.q, s.g
        if v == 'yp':
            return (-N * k3 * sg('xp', 'y', 'x') * (-g('x', 'y', 'xp', 'x') + g('x', 'y', 'yp', 'x') + g('y', 'xp', 'z', 'y') - g('y', 'yp', 'z', 'y'))
                    + c2 * (0.5j * dl('xp', 'y') * n('y', 'x') * (N * D('x', 'y') - N * D('y', 'z') - q('x', 'y', 'y', 'yp') + q('y', 'yp', 'yp', 'z'))
                            + 0.5j * dl('y', 'x') * n('x', 'xp') * (N * D('x', 'xp') - N * D('x', 'yp') - q('x', 'xp', 'xp', 'z') + q('x', 'yp', 'yp', 'z'))
                            - 0.5j * dl('xp', 'x') * n('x', 'y') * (N * D('x', 'y') - q('x', 'y', 'y', 'yp') - q('x', 'y', 'y', 'z') + q('y', 'yp', 'yp', 'z'))))
        return (-N * k3 * sg('xp', 'y', 'x') * (-g('x', 'y', 'xp', 'x') + g('x', 'y', 'z', 'x') + g('y', 'xp', 'z', 'y'))
                + c2 * (0.5j * dl('xp', 'y') * n('y', 'x') * (N * D('x', 'y') - q('x', 'y', 'y', 'z'))
                        + 0.5j * dl('y', 'x') * n('x', 'xp') * (N * D('x', 'xp') - q('x', 'xp', 'xp', 'z'))
                        - 0.5j * dl('xp', 'x') * n('x', 'y') * (N * D('x', 'y') + N * D('y', 'z') - 2 * q('x', 'y', 'y', 'z'))))
    # (7.46)
    def A(s):
        U = s.U; N, k3, c2 = s.N, s.k3, s.c2; Q, G, tr, n, dl = s.Q, s.G, s.tr, s.n, s.dl
        Wd = U['wp'].T - U['xp'].T; Wdx = U['wp'].T - U['x'].T
        return (-2 * N * k3 * s.sig('xp', 'y', 'x') * G(U['x'].T @ U['z'], Wd @ U['x'])
                + 1j * c2 * (dl('y', 'x') * n('xp', 'x') * (N * tr(Wd @ U['w']) - Q(U['x'].T @ U['z'], Wd @ U['x']))
                             - dl('xp', 'x') * n('x', 'y') * (N * tr(Wdx @ U['w']) - Q(U['x'].T @ U['z'], Wdx @ U['x']))
                             + dl('xp', 'y') * n('xp', 'x') * (Q(U['w'].T @ U['xp'], (U['xp'].T - U['z'].T) @ U['w'])
                                                              - Q(U['xp'] @ U['x'].T, U['z'] @ (U['xp'].T - U['z'].T)))))
    # (7.49)
    def B(s, v):
        U = s.U; N, k3, c2 = s.N, s.k3, s.c2; Q, G, n, dl = s.Q, s.G, s.n, s.dl
        Zx = U['z'] - U['x']; Vd = U[v].T - U['xp'].T; Vdx = U[v].T - U['x'].T
        return (2 * N * k3 * s.sig('xp', 'y', 'x') * (G(U['w'].T @ Zx, Vd @ U['w']) - G(U['y'].T @ Zx, Vd @ U['y']))
                + 1j * c2 * (dl('xp', 'y') * n('xp', 'x') * (Q(U['xp'].T @ Zx, Vd @ U['xp']) - Q(U['w'].T @ Zx, Vd @ U['w']))
                             - dl('xp', 'x') * n('x', 'y') * (Q(U['y'].T @ Zx, Vdx @ U['y']) - Q(U['w'].T @ Zx, Vdx @ U['w']))
                             + dl('y', 'x') * n('xp', 'x') * (Q(U['x'].T @ U['z'], Vd @ U['x']) - Q(U['w'].T @ U['x'], Vd @ U['w']))))

# ----------------------------------------------------------------------------------------------------------------
def run(N, reps, label, nstates=2, nU=2, fterm=False, seed=0):
    S = SUN(N); rng = np.random.default_rng(seed); Mo = Model(S, reps)
    if Mo.sing.shape[1] == 0: pr('no singlet for', label); return
    ns = Mo.ns; worst = {}; mag = {}
    def upd(k, v, m=None):
        worst[k] = max(worst.get(k, 0), v)
        if m is not None: mag[k] = max(mag.get(k, 0), m)
    for ist in range(nstates):
        Mo.state(rng)
        for iu in range(nU):
            Usite = [S.adj(S.randV(rng)) for _ in range(ns)]
            Ufree = {p: S.adj(S.randV(rng)) for p in ('w', 'wp', 'z', 'yp')}
            for asg in itertools.product(range(ns), repeat=3):
                site = {'xp': asg[0], 'y': asg[1], 'x': asg[2]}
                U = dict(Ufree); U.update({p: Usite[site[p]] for p in site})
                sig = lambda a, b, c: Mo.sig[(site[a], site[b], site[c])]
                n = lambda a, b: Mo.n2[(site[a], site[b])]
                dl = lambda a, b: 1.0 if site[a] == site[b] else 0.0
                tau = lambda a, b, c: Mo.tau[(site[a], site[b], site[c])]
                Pp = Printed(S, U, sig, n, dl)
                st = lambda *ps: [site[p] for p in ps]
                Cf = lambda C: E('abc,abc->', C, S.f)
                fcoef = 1 / (N * (N**2 - 1))
                def cmp(key, O, printed, ftrip=None):
                    lhs = O
                    rhs = printed + (fterm and ftrip is not None and ftrip or 0)
                    upd(key, abs(lhs - rhs) / max(1, abs(lhs)), abs(lhs))
                # (a) operator identities
                rel = lambda a_, b_: abs(a_ - b_) / max(1, abs(a_))
                upd0 = upd
                def upd(k, v, m=None, _u=upd0): _u(k, v, m)
                uv = 'uv'
                O4 = Mo.op3(T_I4(S, U), st('xp', 'y', 'x'), uv); O31 = Mo.op3(T_III1(S, U), st('xp', 'y', 'x'), uv)
                upd('(a) I.IV colour - III.I colour (operator)', rel(O4, O31))
                Uw = dict(U); Uw['w'], Uw['wp'] = U['wp'], U['w']
                O1a_vu = Mo.op3b(T_1a(S, U), st('xp', 'y', 'x'), 'vu'); O1b_sw = Mo.op3a(T_1b(S, Uw), st('x', 'xp', 'y'), uv)
                upd('(a) II.1b(w<->w\') - (II.1a)^dagger (operator)', rel(O1b_sw, np.conj(O1a_vu)))
                O1a = Mo.op3b(T_1a(S, U), st('xp', 'y', 'x'), uv); O2u = Mo.op3(T_III2(S, U), st('y', 'xp', 'x'), uv)
                OAu = Mo.op3b(T_A3(S, U), st('xp', 'y', 'x'), uv) + 1j * dl('xp', 'y') * Mo.op2(T_A2(S, U), st('xp', 'x'), uv)
                upd('(a) II.1a + 2 III.II - N^(A) of (7.45) (operator)', rel(O1a + 2 * O2u, OAu))
                O2 = Mo.op3(T_III2(S, U), st('y', 'xp', 'x'))
                OA = Mo.op3b(T_A3(S, U), st('xp', 'y', 'x')) + 1j * dl('xp', 'y') * Mo.op2(T_A2(S, U), st('xp', 'x'))
                for v in ('yp', 'z'):
                    O3au = Mo.op3a(T_3a(S, U, v), st('xp', 'y', 'x'), uv); O5u = Mo.op3(T_5(S, U, v), st('xp', 'x', 'y'), uv); O6u = Mo.op3(T_6(S, U, v), st('xp', 'y', 'x'), uv)
                    OBu = Mo.op3a(T_B3(S, U, v), st('xp', 'y', 'x'), uv) + 1j * dl('y', 'x') * Mo.op2(T_B2(S, U, v), st('xp', 'x'), uv)
                    upd('(a) III.3a + 2 III.5 + 2 III.6 - N^(B) of (7.48), L(%s) (operator)' % v, rel(O3au + 2 * O5u + 2 * O6u, OBu))
                    O3a = Mo.op3a(T_3a(S, U, v), st('xp', 'y', 'x')); O5 = Mo.op3(T_5(S, U, v), st('xp', 'x', 'y')); O6 = Mo.op3(T_6(S, U, v), st('xp', 'y', 'x'))
                    OB = Mo.op3a(T_B3(S, U, v), st('xp', 'y', 'x')) + 1j * dl('y', 'x') * Mo.op2(T_B2(S, U, v), st('xp', 'x'))
                    # (b) averages
                    cmp('(b) (7.37) <III.3a>, L(%s)' % v, O3a, Pp.III3a(v), 2 * fcoef * tau('xp', 'y', 'x') * Cf(T_3a(S, U, v)))
                    cmp('(b) (7.39) <III.3b>, L(%s)' % v, Mo.op2(T_3b(S, U, v), st('xp', 'x')), Pp.III3b(v))
                    cmp('(b) (7.41) <III.5>,  L(%s)' % v, O5, Pp.III5(v), fcoef * tau('xp', 'x', 'y') * Cf(T_5(S, U, v)))
                    cmp('(b) (7.43) <III.6>,  L(%s)' % v, O6, Pp.III6(v), fcoef * tau('xp', 'y', 'x') * Cf(T_6(S, U, v)))
                    cmp('(b) (7.49) <N^(B)>,  L(%s)' % v, OB, Pp.B(v), 2 * fcoef * tau('xp', 'y', 'x') * Cf(T_B3(S, U, v)))
                cmp('(b) (7.35) <III.II>', O2, Pp.III2(), fcoef * tau('y', 'xp', 'x') * Cf(T_III2(S, U)))
                cmp('(b) (7.46) <N^(A)>', OA, Pp.A(), 2 * fcoef * tau('xp', 'y', 'x') * Cf(T_A3(S, U)))
    pr('--- SU(%d), sites %s, %d singlet state(s) x %d Wilson-line sets x %d site assignments%s' % (N, label, nstates, nU, ns**3, ', printed + f-part' if fterm else ''))
    for k in sorted(worst): pr('   %-66s max rel dev %.1e' % (k, worst[k]) + ('   (max |value| %.2e)' % mag[k] if k in mag else ''))
    return worst

if __name__ == '__main__':
    S3 = SUN(3); S4 = SUN(4)
    F3, F3b, A3 = S3.t, -np.conj(S3.t), -1j * S3.f
    F4, F4b, A4 = S4.t, -np.conj(S4.t), -1j * S4.f
    if len(sys.argv) > 1 and sys.argv[1] == 'quick':
        import time; t0 = time.time(); run(3, (F3, F3, F3), '3 3 3', nstates=1, nU=1, seed=1); print('time', time.time() - t0); sys.exit()
    # closed forms of C.f (the f-part colour factors) of N^(A) and N^(B), used in groupIII.tex
    rng = np.random.default_rng(11)
    for S in (S3, S4):
        U = {p: S.adj(S.randV(rng)) for p in ('w', 'wp', 'z', 'yp', 'x', 'xp', 'y')}
        T = S.T; N = S.N; Tr = lambda *Ms: np.trace(np.linalg.multi_dot(Ms)) if len(Ms) > 1 else np.trace(Ms[0])
        cfA = E('abc,abc->', T_A3(S, U), S.f)
        clA = (N * Tr((U['wp'] - U['xp']).T @ U['w']) - sum(sg * E('eij,jk,ekl,li->', T, U[v].T @ U['z'], T, U['x'].T @ U[v]) for v, sg in (('wp', 1), ('xp', -1))))
        pr('C.f of N^(A), SU(%d): direct %.12f%+.12fi  closed form %.12f%+.12fi' % (N, cfA.real, cfA.imag, clA.real, clA.imag))
        for v in ('yp', 'z'):
            cfB = E('abc,abc->', T_B3(S, U, v), S.f)
            clB = -sum(sg * E('eij,jk,ekl,li->', T, U[vv].T @ (U['w'] - U['y']), T, (U['z'] - U['x']).T @ U[vv]) for vv, sg in ((v, 1), ('xp', -1)))
            pr('C.f of N^(B), L(%s), SU(%d): direct %.12f%+.12fi  closed form %.12f%+.12fi' % (v, N, cfB.real, cfB.imag, clB.real, clB.imag))
        # simplification S1: f^{ac'h} U^{hg}(x') U^{c'b}(x') = f^{mbg} U^{am}(x')  (invariance of f, det U = 1)
        lhs = E('akh,hg,kb->abg', S.f, U['xp'], U['xp']); rhs = E('mbg,am->abg', S.f, U['xp'])
        pr('S1 identity f^{ac\'h}U^{hg}(x\')U^{c\'b}(x\') = f^{mbg}U^{am}(x\'), SU(%d): max dev %.1e' % (N, np.abs(lhs - rhs).max()))
    run(3, (F3, F3, F3), '3 3 3', seed=1)
    run(3, (F3, F3b, A3), '3 3b 8', seed=2)
    run(3, (A3, A3, A3), '8 8 8', nstates=2, nU=1, seed=3)
    run(4, (F4, F4b, A4), '4 4b 15', nstates=1, nU=1, seed=4)
    pr('=== four charged sites (the points x\', y, x assigned to the four sites in all 64 ways):')
    run(3, (F3, F3, F3b, F3b), '3 3 3b 3b (printed)', nstates=2, nU=1, seed=5)
    run(3, (F3, F3, F3b, F3b), '3 3 3b 3b (printed + f-part)', nstates=2, nU=1, fterm=True, seed=5)
    open(os.path.join(HERE, 'gIII_colour.log'), 'w').write('\n'.join(out) + '\n')
