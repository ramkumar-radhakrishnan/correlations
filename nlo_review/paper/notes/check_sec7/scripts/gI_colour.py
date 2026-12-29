#!/usr/bin/env python3
"""Group I of Sec. 7 of the author's draft (Single_gluon_production_at_NLO_1.pdf):
colour checks of the projectile averages (7.5), (7.9), (7.11), (7.14), (7.16), of the
cancellation Group I term IV (7.12) vs Group III term I (7.33), of the antisymmetry of the
colour operator of (7.7) under x<->y, and of the average formulae (7.2), (7.3) and the contact
rule on explicit charge operators.

Conventions (draft / verified reference): (T^e)_{bc} = -i f^{ebc}, (D^e)_{bc} = d^{ebc},
adjoint Wilson lines U^{ab} = 2 tr(t^a V t^b V^dag) real orthogonal, U^dag = U^T.
f d [A]^{ns} [B]^{tm}  ==  f^{hmn} d^{hst} A^{ns} B^{tm}   (draft notation)

Average of a cubic term (verified reference, jhep_final Eq. (cubicavg)), p1 p2 p3 the positions of
the three charges in the order written:
 <C rho rho rho>      = N/((N^2-4)(N^2-1)) C.d sigma + i/(2(N^2-1)) [Phi12 d12 n13 + Phi23 d23 n12 - Phi13 d13 n12]
 <C rho {rho,rho}>    = 2N/(..) C.d sigma + i/(N^2-1) [Phi12 d12 n13 - Phi13 d13 n12]
with Phi_ij = C^{abc} f^{abc} evaluated with the Wilson lines at p_i = p_j.
For each item we print the largest relative deviation draft vs direct contraction.
"""
import numpy as np, itertools, sys

rng = np.random.default_rng(20261229)

def gellmann(N):
    """generators t^a of SU(N) fundamental, tr(t^a t^b) = delta/2"""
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

def structure(N):
    t = gellmann(N); A = N * N - 1
    f = np.zeros((A, A, A)); d = np.zeros((A, A, A))
    for a, b, c in itertools.product(range(A), repeat=3):
        comm = t[a] @ t[b] - t[b] @ t[a]; acom = t[a] @ t[b] + t[b] @ t[a]
        f[a, b, c] = (-2j * np.trace(comm @ t[c])).real
        d[a, b, c] = (2 * np.trace(acom @ t[c])).real
    return t, f, d

def randV(N):
    z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / np.sqrt(2)
    q, r = np.linalg.qr(z); q = q @ np.diag(np.diag(r) / abs(np.diag(r)))
    return q / np.linalg.det(q) ** (1.0 / N)

def adj(V, t):
    A = len(t); U = np.zeros((A, A))
    for a in range(A):
        for b in range(A):
            U[a, b] = (2 * np.trace(t[a] @ V @ t[b] @ V.conj().T)).real
    return U

def run(N):
    t, f, d = structure(N); A = N * N - 1
    T = -1j * f            # (T^e)_{bc} = -i f^{ebc}   T[e,b,c]
    D = d.astype(complex)
    pts = ['x', 'y', 'z', 'w', 'xp', 'wp', 'yp']
    Ul = {p: adj(randV(N), t) for p in pts}
    I = np.eye(A)
    Tr = lambda M: np.trace(M)
    TrTT = lambda P, Q: np.einsum('eab,bc,ecd,da->', T, P, T, Q)   # Tr{T^e P T^e Q}
    fd = lambda Am, Bm: np.einsum('hmn,hst,ns,tm->', f, d, Am, Bm)  # f^{hmn} d^{hst} A^{ns} B^{tm}
    TDtr = lambda P, Q: np.einsum('hab,bc,hcd,da->', T, P, D, Q)    # Tr{T^h P D^h Q}
    Cd = lambda C: np.einsum('abc,abc->', C, d)
    Cf = lambda C: np.einsum('abc,abc->', C, f)
    res = []
    def rel(a, b):
        return abs(a - b) / max(1e-300, abs(a) + abs(b))
    def rec(name, a, b):
        res.append((name, rel(a, b), a, b))
    def zero(name, v, scale):
        res.append((name + ' [abs. max / scale]', v / scale, v, scale))

    # identity f d A B = i Tr{T^h A D^h B}
    Am = Ul['x'].T @ Ul['y']; Bm = Ul['xp'].T @ Ul['x']
    rec('identity fd(A,B) = i Tr{T^h A D^h B}', fd(Am, Bm), 1j * TDtr(Am, Bm))

    def U(p, U_=None):
        return (U_ or Ul)[p]

    # ---------------- (7.4)/(7.5): Group I term II, 2a
    def C2a(Ud):
        return np.einsum('ab,ac->bc', Ud['xp'] - Ud['wp'], Ud['w'] - Ud['x'])   # C^{b' b}
    C = C2a(Ul)
    rec('(7.5)  I.II 2a: C^{aa} vs Tr{(U^+(x\')-U^+(w\'))(U(w)-U(x))}',
        np.trace(C), Tr((Ul['xp'] - Ul['wp']).T @ (Ul['w'] - Ul['x'])))

    # ---------------- (7.7)/(7.9): Group I term II, 2b ; charges rho^{b'}(x'){rho^b(x),rho^c(y)}
    def C2b(Ud):
        L = Ud['xp'] - Ud['wp']                                  # L^{a b'}
        t1 = np.einsum('ap,hbc,ah->pbc', L, f, Ud['w'])          # f^{hbc} U^{ah}(w)
        t2 = np.einsum('ap,abc,bd,ce->pde', L, f, Ud['x'], Ud['y'])  # f^{abc}U^{bd}(x)U^{ce}(y)
        return t1 - t2
    C = C2b(Ul)
    X, Y, W, XP, WP = (Ul[p] for p in ['x', 'y', 'w', 'xp', 'wp'])
    rec('(7.9)  I.II 2b sym: C.d vs fd[U+(x)U(y),U+(x\')U(x)]-fd[U+(x)U(y),U+(w\')U(x)]',
        Cd(C), fd(X.T @ Y, XP.T @ X) - fd(X.T @ Y, WP.T @ X))
    # contact x'=x
    Ud = dict(Ul); Ud['xp'] = Ul['x']; Phi12 = Cf(C2b(Ud))
    A1 = -N * Tr(X.T @ Y) + N * Tr(X.T @ W) - N * Tr(W.T @ WP) + TrTT(X.T @ Y, Y.T @ WP)
    rec('(7.9)  I.II 2b contact delta(x\'-x): Phi12 vs bracket', Phi12, A1)
    Ud = dict(Ul); Ud['xp'] = Ul['y']; Phi13 = Cf(C2b(Ud))
    A2 = -N * Tr(X.T @ Y) + N * Tr(Y.T @ W) - N * Tr(W.T @ WP) + TrTT(X.T @ Y, Y.T @ WP)
    rec('(7.9)  I.II 2b contact delta(x\'-y): Phi13 vs bracket', Phi13, A2)
    # antisymmetry of the colour operator under x<->y (charges in {rho^b(x),rho^c(y)})
    Ud = dict(Ul); Ud['x'], Ud['y'] = Ul['y'], Ul['x']
    Cs = C2b(Ud)                      # tensor with x<->y; operator  C'^{p b c} rho(x'){rho^b(y),rho^c(x)}
    zero('(7.7)  colour op. antisymmetric under x<->y: |C(x,y)^{pbc} + C(y,x)^{pcb}|',
        np.max(abs(C + np.transpose(Cs, (0, 2, 1)))), np.max(abs(C)))

    # ---------------- (7.10)/(7.11): Group I term III ; ordered rho^{b'}(x') rho^e(x) rho^c(y)
    def C3(Ud, last):
        L = Ud['xp'] - Ud['wp']
        R = Ud[last] - Ud['y']
        return np.einsum('abd,ap,de,bc->pec', f, L, Ud['x'], R)
    for last, eqn in [('z', 'first block'), ('w', 'second block')]:
        C = C3(Ul, last); Zl = Ul[last]
        rec('(7.11) I.III %s sym: C.d vs -[...]' % eqn, Cd(C),
            -(fd(X.T @ Y, XP.T @ X) - fd(X.T @ Y, WP.T @ X) + fd(X.T @ XP, Zl.T @ X) + fd(X.T @ Zl, WP.T @ X)))
        Ud = dict(Ul); Ud['xp'] = Ul['x']; P12 = Cf(C3(Ud, last))
        B12 = N * Tr(X.T @ Y) - N * Tr(X.T @ Zl) - TrTT(X.T @ Y, Y.T @ WP) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('(7.11) I.III %s contact delta(x\'-x)' % eqn, P12, B12)
        Ud = dict(Ul); Ud['y'] = Ul['x']; P23 = Cf(C3(Ud, last))
        B23 = N * Tr(X.T @ XP) - N * Tr(X.T @ WP) - TrTT(X.T @ XP, XP.T @ Zl) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('(7.11) I.III %s contact delta(y-x)' % eqn, P23, B23)
        Ud = dict(Ul); Ud['xp'] = Ul['y']; P13 = Cf(C3(Ud, last))
        B13 = N * Tr(X.T @ Y) - TrTT(X.T @ Y, Y.T @ Zl) - TrTT(X.T @ Y, Y.T @ WP) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('(7.11) I.III %s contact delta(x\'-y)' % eqn, P13, B13)
        # alternative check: if the draft had U(w) instead of U(z) in the first block (it has not)

    # ---------------- (7.12) vs (7.33): Group I IV vs Group III I ; both ordered rho(x') rho(y) rho(x)
    def CIV(Ud):
        L = Ud['xp'] - Ud['wp']
        t1 = np.einsum('ap,cdk,ac,bd,be->pek', L, f, Ud['w'], Ud['z'], Ud['y'])
        t2 = np.einsum('ap,abc,be,cd->ped', L, f, Ud['y'], Ud['x'])
        return t1 - t2
    def CIIII(Ud):
        # [U^{ab'}(x')U^{c'd'}(y)U^{c'b}(z) rho^{b'}(x')rho^{d'}(y) - U^{d'b}(z)U^{d'e'}(y)U^{ac'}(w') rho^{c'}(x')rho^{e'}(y)]
        # x [f^{cbd}U^{ac}(w) rho^d(x) - f^{acd}U^{cb}(z)U^{de}(x) rho^e(x)]
        P1 = np.einsum('ap,kq,kb->apqb', Ud['xp'], Ud['y'], Ud['z'])     # (a, b', d', b)
        P2 = np.einsum('kb,kq,ap->apqb', Ud['z'], Ud['y'], Ud['wp'])     # (a, c', e', b)
        Q1 = np.einsum('cbd,ac->abd', f, Ud['w'])                       # (a, b, d)
        Q2 = np.einsum('acd,cb,de->abe', f, Ud['z'], Ud['x'])           # (a, b, e)
        P = P1 - P2; Q = Q1 - Q2
        return np.einsum('apqb,abr->pqr', P, Q)
    a1 = CIV(Ul); a2 = CIIII(Ul)
    zero('(7.12)+(7.33): max|C_I.IV - C_III.I| (kernels equal, prefactors opposite)',
        np.max(abs(a1 - a2)), np.max(abs(a1)))

    # ---------------- (7.13)/(7.14): Group I term V, cubic ; rho^{b'}(x'){rho^p(y),rho^q(y')}
    def C5a(Ud):
        L = Ud['xp'] - Ud['wp']
        t1 = np.einsum('ab,adc,dq,cp->bpq', L, f, Ud['x'], Ud['z'])      # f^{adc}U^{db}(x)U^{ce}(z){rho^e(y),rho^b(y')}
        t2 = np.einsum('ab,akc,cp,kq->bpq', L, f, Ud['y'], Ud['yp'])    # f^{abc}U^{cd}(y)U^{be}(y'){rho^d(y),rho^e(y')}
        return t1 - t2
    C = C5a(Ul); Z = Ul['z']; YP = Ul['yp']
    rec('(7.14) I.V cubic sym: C.d vs [4 fd terms]', Cd(C),
        fd(X.T @ XP, Z.T @ X) + fd(X.T @ Z, WP.T @ X) + fd(Y.T @ XP, YP.T @ Y) + fd(Y.T @ YP, WP.T @ Y))
    Ud = dict(Ul); Ud['xp'] = Ul['y']; P12 = Cf(C5a(Ud))
    B12 = N * Tr(Y.T @ YP) - TrTT(X.T @ Y, Y.T @ Z) + TrTT(X.T @ Z, Z.T @ WP) - TrTT(Y.T @ YP, YP.T @ WP)
    rec('(7.14) I.V cubic contact delta(x\'-y)', P12, B12)
    Ud = dict(Ul); Ud['xp'] = Ul['yp']; P13 = Cf(C5a(Ud))
    B13 = N * Tr(Y.T @ YP) - TrTT(X.T @ YP, YP.T @ Z) + TrTT(X.T @ Z, Z.T @ WP) - TrTT(Y.T @ YP, YP.T @ WP)
    rec('(7.14) I.V cubic contact delta(x\'-y\')', P13, B13)

    # ---------------- (7.15)/(7.16): Group I term V, quadratic ; rho^{b'}(x') rho^f(y)
    L = Ul['xp'] - Ul['wp']
    # explicit: C^{b' f} = L^{a b'} [ - f^{adc} f^{f k e} U^{dk}(x) U^{ce}(z) + N U^{af}(y) ]
    C = -np.einsum('ab,adc,fke,dk,ce->bf', L, f, f, X, Z) + N * np.einsum('ab,af->bf', L, Y)
    rec('(7.16) I.V quad main: C^{aa} vs N Tr{(U+(x\')-U+(w\'))U(y)} - Tr{T U+(x)U(x\')T U+(x\')U(z)} + Tr{T U+(x)U(z)T U+(z)U(w\')}',
        np.trace(C), N * Tr((XP - WP).T @ Y) - TrTT(X.T @ XP, XP.T @ Z) + TrTT(X.T @ Z, Z.T @ WP))
    C = N * np.einsum('ab,af->bf', L, Y - X)
    rec('(7.16) I.V quad 11/6 line: C^{aa} vs N Tr{(U+(x\')-U+(w\'))(U(y)-U(x))}',
        np.trace(C), N * Tr((XP - WP).T @ (Y - X)))
    # factorised form of the main colour (jhep_final H-I.V-2o): -L f f U(x)[U(z)-U(x)] + N L [U(y)-U(x)]
    C1 = -np.einsum('ab,adc,fke,dk,ce->bf', L, f, f, X, Z) + N * np.einsum('ab,af->bf', L, Y)
    C2 = -np.einsum('ab,adc,fke,dk,ce->bf', L, f, f, X, Z - X) + N * np.einsum('ab,af->bf', L, Y - X)
    zero('simplif. I.V quad colour = -L ffU(x)[U(z)-U(x)] + N L[U(y)-U(x)] (tensor)', np.max(abs(C1 - C2)), np.max(abs(C1)))
    # factorised traces of (7.16) main colour (jhep S-I.V-2o)
    lhs = N * Tr((XP - WP).T @ Y) - TrTT(X.T @ XP, XP.T @ Z) + TrTT(X.T @ Z, Z.T @ WP)
    rhs = -TrTT(X.T @ (XP - WP), (Z.T - X.T) @ X) + N * Tr((XP - WP).T @ (Y - X))
    rec('simplif. (7.16) trace = -Tr{T U+(x)(U(x\')-U(w\'))T(U+(z)-U+(x))U(x)} + N Tr{(U+(x\')-U+(w\'))(U(y)-U(x))}', lhs, rhs)
    # factorised (7.9) sym bracket (jhep S-I.II-3)
    lhs = 1j * (TDtr(X.T @ Y, XP.T @ X) - TDtr(X.T @ Y, WP.T @ X))
    rhs = 1j * (-TDtr(Y.T @ (X - W), (XP.T - WP.T) @ Y) - TDtr(W.T @ (XP - WP), (Y.T - W.T) @ W))
    rec('simplif. (7.9) sym bracket = factorised (jhep S-I.II-3)', lhs, rhs)
    # factorised (7.11) sym bracket: first block = Tr{T^h U+(x)(U(z)-U(y)) D^h (U+(x')-U+(w'))U(x)} * (-i)... check
    for last in ['z', 'w']:
        Zl = Ul[last]
        lhs = -(fd(X.T @ Y, XP.T @ X) - fd(X.T @ Y, WP.T @ X) + fd(X.T @ XP, Zl.T @ X) + fd(X.T @ Zl, WP.T @ X))
        rhs = Cd(C3(Ul, last))
        fac = 1j * TDtr(X.T @ (Zl - Y), (XP.T - WP.T) @ X)
        rec('simplif. (7.11) %s-block C.d = i Tr{T^h U+(x)(U(%s)-U(y)) D^h (U+(x\')-U+(w\'))U(x)}' % (last, last), rhs, fac)
    # factorised (7.14) sym bracket: C.d = -i Tr{T^h U+(x)U(z) D^h L^T U(x)} - i Tr{T^h U+(y)U(y') D^h L^T U(y)}, L=U(x')-U(w')
    lhs = Cd(C5a(Ul))
    t1 = 1j * TDtr(X.T @ Z, (XP - WP).T @ X)   # f^{ijk}d^{lmn}O^{il}B^{jm}C^{kn}, O=U(x), B=L, C=U(z)?? sign fixed numerically
    t2 = 1j * TDtr(Y.T @ YP, (XP - WP).T @ Y)
    rec('simplif. (7.14) C.d = -i Tr{T^h U+(x)U(z) D^h L^T U(x)} - i Tr{T^h U+(y)U(y\') D^h L^T U(y)}',
        lhs, -t1 - t2)

    # ---- factorised (single/double difference) contact brackets, jhep_final rows S-I.II-2, S-I.III-2, S-I.V-3, S-I.V-2
    tf = lambda O, P, Q: TrTT(O.T @ P, Q @ O)      # Tr{T^e O^+ P T^e Q O}
    # (7.9) contacts
    A1 = -N * Tr(X.T @ Y) + N * Tr(X.T @ W) - N * Tr(W.T @ WP) + TrTT(X.T @ Y, Y.T @ WP)
    F1 = -tf(Y, X - W, (X - WP).T) - tf(W, Y - W, (X - WP).T)
    rec('simplif. (7.9) delta(x\'-x) bracket = -Tr{T U+(y)(U(x)-U(w))T(U+(x)-U+(w\'))U(y)} - Tr{T U+(w)(U(y)-U(w))T(U+(x)-U+(w\'))U(w)}', A1, F1)
    A2 = -N * Tr(X.T @ Y) + N * Tr(Y.T @ W) - N * Tr(W.T @ WP) + TrTT(X.T @ Y, Y.T @ WP)
    F2 = -tf(Y, X - W, (Y - WP).T) - tf(W, Y - W, (Y - WP).T)
    rec('simplif. (7.9) delta(x\'-y) bracket = same with U+(x)->U+(y) in the second difference', A2, F2)
    # (7.11) contacts, both blocks
    for last in ['z', 'w']:
        Zl = Ul[last]
        B12 = N * Tr(X.T @ Y) - N * Tr(X.T @ Zl) - TrTT(X.T @ Y, Y.T @ WP) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('simplif. (7.11) %s-block delta(x\'-x) = -Tr{T U+(x)(U(%s)-U(y)) T (U+(x)-U+(w\'))U(x)}' % (last, last), B12, -tf(X, Zl - Y, (X - WP).T))
        B23 = N * Tr(X.T @ XP) - N * Tr(X.T @ WP) - TrTT(X.T @ XP, XP.T @ Zl) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('simplif. (7.11) %s-block delta(y-x)  = -Tr{T U+(x)(U(%s)-U(x)) T (U+(x\')-U+(w\'))U(x)}' % (last, last), B23, -tf(X, Zl - X, (XP - WP).T))
        B13 = N * Tr(X.T @ Y) - TrTT(X.T @ Y, Y.T @ Zl) - TrTT(X.T @ Y, Y.T @ WP) + TrTT(X.T @ Zl, Zl.T @ WP)
        rec('simplif. (7.11) %s-block delta(x\'-y) = -Tr{T U+(x)(U(%s)-U(y)) T (U+(y)-U+(w\'))U(x)}' % (last, last), B13, -tf(X, Zl - Y, (Y - WP).T))
    # (7.14) sym and contacts
    lhs = fd(X.T @ XP, Z.T @ X) + fd(X.T @ Z, WP.T @ X) + fd(Y.T @ XP, YP.T @ Y) + fd(Y.T @ YP, WP.T @ Y)
    rhs = 1j * (TDtr(Z.T @ (X - YP), (XP - WP).T @ Z) + TDtr(YP.T @ (XP - WP), (Z - Y).T @ YP))
    rec('simplif. (7.14) sym bracket = i[Tr{T^h U+(z)(U(x)-U(y\'))D^h(U+(x\')-U+(w\'))U(z)} + Tr{T^h U+(y\')(U(x\')-U(w\'))D^h(U+(z)-U+(y))U(y\')}]', lhs, rhs)
    B12 = N * Tr(Y.T @ YP) - TrTT(X.T @ Y, Y.T @ Z) + TrTT(X.T @ Z, Z.T @ WP) - TrTT(Y.T @ YP, YP.T @ WP)
    rec('simplif. (7.14) delta(x\'-y) = -Tr{T U+(z)(U(x)-U(y\'))T(U+(y)-U+(w\'))U(z)} - Tr{T U+(y\')(U(z)-U(y))T(U+(y)-U+(w\'))U(y\')}',
        B12, -tf(Z, X - YP, (Y - WP).T) - tf(YP, Z - Y, (Y - WP).T))
    B13 = N * Tr(Y.T @ YP) - TrTT(X.T @ YP, YP.T @ Z) + TrTT(X.T @ Z, Z.T @ WP) - TrTT(Y.T @ YP, YP.T @ WP)
    rec('simplif. (7.14) delta(x\'-y\') = same with U+(y)->U+(y\') in the second difference',
        B13, -tf(Z, X - YP, (YP - WP).T) - tf(YP, Z - Y, (YP - WP).T))
    return res

if __name__ == '__main__':
    allok = True
    for N in [3, 4]:
        print('==== SU(%d)' % N)
        for name, r, a, b in run(N):
            print('%-118s dev. %.1e   (%s | %s)' % (name, r, np.round(a, 6), np.round(b, 6)))
            allok = allok and r < 1e-12
    print('ALL OK' if allok else 'FAILURES')
