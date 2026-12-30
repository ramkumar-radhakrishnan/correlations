#!/usr/bin/env python3
"""s7s_colour.py -- colour checks of the simplified Section 7 (../sec7_finite_simplified.tex).

For every colour structure of the section:
 (a) OPERATOR level: the colour operator printed in the simplified section (transcribed below, function new_*) is
     compared with the colour operator of the draft equation it replaces (functions drf_*; the draft transcriptions
     of check_sec7/scripts/gIII_colour.py and gII_colour.py are imported where they exist), as matrix elements
     <u|O|v> between random (non-singlet) states of explicit charge operators on lattice sites, for every
     assignment of the charged points to the sites (coincident points = contact terms included);
 (b) AVERAGE: the colour-singlet average printed in the section is READ FROM THE .tex (s7s_tex.colour_py, i.e. the
     LaTeX between %<COLOUR name> and %</COLOUR>) and compared with the exact <psi|O|psi> of the operator for random
     colour-singlet states psi, with sigma = <d^{efg}{rho rho rho}_sym> and n = <rho^f rho^f> computed from the same
     psi and the lattice delta for delta^{(2)};
 (c) for three charged sites the f^{abc} part of the symmetrised three-point function vanishes identically; with
     four charged sites it does not, and the averaged cubic forms then differ from <psi|O|psi> (assumption, Eq. (s7-avg3)).
Adjoint Wilson lines are random, real orthogonal (fe_colour.SUN).  SU(3) and SU(4).
Run: python3 -I s7s_colour.py  -> s7s_colour.log
"""
import sys, os, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '../../notes/check_sec7/scripts'))
sys.path.insert(0, os.path.join(HERE, '../../../final_explicit/scripts'))
from fe_colour import SUN
import gIII_colour as G3          # Model, T_1a, T_III2, T_A3, T_A2, T_3a, T_3b, T_5, T_6, T_B3, T_B2 (draft transcriptions)
import gII_colour as G2           # terms_quad (draft (7.21)-(7.25) colour)
import s7s_tex as TX
E = lambda sub, *ops: np.einsum(sub, *ops, optimize=True)
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ------------------------------------------------------------------ colour operators of the simplified section
def L(U): return U['xp'] - U['wp']                                   # [U(x')-U(w')]^{a b'}
def Rop(S, U, w, z, x):    # R^{ab}_e(w,z,x) = f^{cbe}[U^{ac}(w)-U^{ac}(z)] - f^{acd}U^{cb}(z)[U^{de}(x)-U^{de}(z)]   (printed second form)
    return E('cbe,ac->abe', S.f, U[w] - U[z]) - E('acd,cb,de->abe', S.f, U[z], U[x] - U[z])
def Rop1(S, U, w, z, x):   # first form f^{cbe}U^{ac}(w) - f^{acd}U^{cb}(z)U^{de}(x)
    return E('cbe,ac->abe', S.f, U[w]) - E('acd,cb,de->abe', S.f, U[z], U[x])
def new_LO(S, U):          # [U^{ab'}(w')-U^{ab'}(x')][U^{ab}(w)-U^{ab}(x)] rho^{b'}(x') rho^b(x)
    return E('ap,aq->pq', U['wp'] - U['xp'], U['w'] - U['x'])
def drf_I2a(S, U):         # (7.4): [U^{ab'}(x')-U^{ab'}(w')][U^{ab}(w)-U^{ab}(x)] rho^{b'}(x') rho^b(x)
    return E('ap,aq->pq', U['xp'] - U['wp'], U['w'] - U['x'])
def new_I2b(S, U):         # rho^{b'}(x') { rho^b(x), rho^c(y) }
    return E('ap,hbc,ah->pbc', L(U), S.f, U['w']) - E('ap,abc,bd,ce->pde', L(U), S.f, U['x'], U['y'])
drf_I2b = new_I2b          # (7.7): same operator
def new_I3(S, U, v):       # f^{abd}[U^{ab'}(x')-U^{ab'}(w')]U^{de}(x)[U^{bc}(v)-U^{bc}(y)] rho^{b'}(x') rho^e(x) rho^c(y)
    return E('abd,ap,de,bc->pec', S.f, L(U), U['x'], U[v] - U['y'])
drf_I3 = new_I3            # (7.10): same operator
def new_I5a(S, U):         # rho^{b'}(x') {rho(y), rho(y')}
    return E('ap,adc,dr,cq->pqr', L(U), S.f, U['x'], U['z']) - E('ap,abc,cq,br->pqr', L(U), S.f, U['y'], U['yp'])
def drf_I5a(S, U):         # (7.13): f^{adc}U^{db}(x)U^{ce}(z){rho^e(y),rho^b(y')} - f^{abc}U^{cd}(y)U^{be}(y'){rho^d(y),rho^e(y')}
    return E('ap,adc,db,ce->peb', L(U), S.f, U['x'], U['z']) - E('ap,abc,cd,be->pde', L(U), S.f, U['y'], U['yp'])
def new_I5b_A(S, U):       # [U(x')-U(w')]^{ab'} f^{adc} f^{fbe} U^{db}(x) [U^{ce}(z)-U^{ce}(x)]   rho^{b'}(x') rho^f(y)
    return E('ap,adc,fbe,db,ce->pf', L(U), S.f, S.f, U['x'], U['z'] - U['x'])
def new_I5b_B(S, U):       # N [U(x')-U(w')]^{ab'} [U^{af}(y)-U^{af}(x)]
    return S.N * E('ap,af->pf', L(U), U['y'] - U['x'])
def drf_I5b_main(S, U):    # (7.15) main line: [U(x')-U(w')]^{ab'} [-f^{adc}f^{fbe}U^{db}(x)U^{ce}(z) + N U^{af}(y)]
    return -E('ap,adc,fbe,db,ce->pf', L(U), S.f, S.f, U['x'], U['z']) + S.N * E('ap,af->pf', L(U), U['y'])
def drf_I5b_116(S, U):     # (7.15) 11/6 line: N [U(x')-U(w')]^{ab'} [U^{af}(y)-U^{af}(x)]
    return S.N * E('ap,af->pf', L(U), U['y'] - U['x'])
def new_II1q(S, U):        # R^{ab}_{d'}(w',z,x') rho^{d'}(x') R^{ab}_d(w,z,x) rho^d(x)
    return E('abp,abq->pq', Rop(S, U, 'wp', 'z', 'xp'), Rop(S, U, 'w', 'z', 'x'))
def new_II4a(S, U):        # [U^{ce'}(y')-U^{ce'}(x')][U^{ce}(y)-U^{ce}(x)] rho^{e'}(x') rho^e(x)
    return E('cp,cq->pq', U['yp'] - U['xp'], U['y'] - U['x'])
def new_II4b(S, U):
    return E('cp,cq->pq', U['z'] - U['xp'], U['z'] - U['x'])
def new_O3b(S, U, v):      # f^{c'd'a}[U^{c'e'}(v)-U^{c'e'}(x')]U^{d'b}(z) rho^{e'}(x') R^{ab}_e(w,z,x) rho^e(x)
    return E('kla,kp,lb,abq->pq', S.f, U[v] - U['xp'], U['z'], Rop(S, U, 'w', 'z', 'x'))
def new_A3(S, U):          # [U^{ab'}(w')-U^{ab'}(x')] {rho^{b'}(x'), rho^b(y)} R^{ab}_e(w,z,x) rho^e(x)
    return E('ap,abq->pbq', U['wp'] - U['xp'], Rop(S, U, 'w', 'z', 'x'))
def new_A2(S, U):          # coefficient of i delta(x'-y): R^{ab}_g(x',z,x') rho^g(x') R^{ab}_e(w,z,x) rho^e(x)
    return E('abg,abq->gq', Rop(S, U, 'xp', 'z', 'xp'), Rop(S, U, 'w', 'z', 'x'))
def new_B3(S, U, v):       # f^{c'd'a}[U^{c'p}(v)-U^{c'p}(x')] rho^p(x') [U^{ac}(w)-U^{ac}(y)][U^{d'b}(z)-U^{d'b}(x)] {rho^c(y),rho^b(x)}
    return E('kla,kp,ac,lb->pcb', S.f, U[v] - U['xp'], U['w'] - U['y'], U['z'] - U['x'])
def new_B2(S, U, v):       # coefficient of i delta(y-x): f^{c'd'a}[U^{c'p}(v)-U^{c'p}(x')] rho^p(x') (f^{deg}[U^{ad}(w)-U^{ad}(x)]U^{d'e}(x) - f^{dbg}U^{ad}(x)[U^{d'b}(z)-U^{d'b}(x)]) rho^g(x)
    return (E('kla,kp,deg,ad,le->pg', S.f, U[v] - U['xp'], S.f, U['w'] - U['x'], U['x'])
            - E('kla,kp,dbg,ad,lb->pg', S.f, U[v] - U['xp'], S.f, U['x'], U['z'] - U['x']))

# ------------------------------------------------------------------ evaluation of the averages read from the .tex
PY = {nm: TX.colour_py(TX.colour_block(nm)) for nm in ('I2b', 'I3', 'I5a', 'I5bA', 'I5bB', 'Q', 'II4a', 'II4b', 'O3b', 'A', 'B')}
def eval_avg(nm, S, U, sig, n, dl, v=None):
    UU = dict(U)
    if v is not None: UU['v'] = U[v]
    T = S.T
    env = dict(N=S.N, SIG=sig, NN=n, DL=dl,
               Uu=lambda a: UU[a], Ud=lambda a: UU[a].T,
               QT=lambda A, B: E('eij,jk,ekl,li->', T, A, T, B), TR=np.trace,
               FD=lambda A, B: E('hmn,hst,ns,tm->', S.f, S.d, A, B),
               QQ=lambda wp, xp, w, x: eval_Q(S, UU, wp, xp, w, x))
    return eval(PY[nm], {'__builtins__': {}}, env)
def eval_Q(S, U, wp, xp, w, x):   # the printed four-trace form of Q(w',x';w,x) with z the gluon point
    tr = {'wp': wp, 'xp': xp, 'w': w, 'x': x}
    expr = PY['Q']
    for k in ('wp', 'xp', 'w', 'x'):
        expr = expr.replace("'%s'" % k, "'@%s'" % k)
    UU = dict(U); UU.update({'@' + k: U[v] for k, v in tr.items()})
    T = S.T
    env = dict(N=S.N, Uu=lambda a: UU[a], Ud=lambda a: UU[a].T, QT=lambda A, B: E('eij,jk,ekl,li->', T, A, T, B), TR=np.trace)
    return eval(expr, {'__builtins__': {}}, env)

# ------------------------------------------------------------------ driver
def run(N, reps, label, nstates=2, nU=2, seed=0, ops=True):
    S = SUN(N); rng = np.random.default_rng(seed); Mo = G3.Model(S, reps)
    if Mo.sing.shape[1] == 0: pr('no singlet for', label); return {}
    ns = Mo.ns; worst = {}; mag = {}
    def upd(k, a, b):
        worst[k] = max(worst.get(k, 0), abs(a - b) / max(1, abs(a))); mag[k] = max(mag.get(k, 0), abs(a))
    for ist in range(nstates):
        Mo.state(rng)
        for iu in range(nU):
            Usite = [S.adj(S.randV(rng)) for _ in range(ns)]
            Ufree = {p: S.adj(S.randV(rng)) for p in ('w', 'wp', 'z', 'yp', 'xfree')}
            # charges at (x', y, x) [and y' for Group I.V cubic, assigned to the site of x in a second pass]
            for asg in itertools.product(range(ns), repeat=3):
                site = {'xp': asg[0], 'y': asg[1], 'x': asg[2]}
                U = dict(Ufree); U.update({p: Usite[site[p]] for p in site})
                st = lambda *ps: [site[p] for p in ps]
                sig = lambda a, b, c: Mo.sig[(site[a], site[b], site[c])]
                n = lambda a, b: Mo.n2[(site[a], site[b])]
                dl = lambda a, b: 1.0 if site[a] == site[b] else 0.0
                uv, vu = 'uv', 'vu'
                if ops:
                    # (a) operator identities
                    # Group I.II: (7.4)+c.c. = -2 x LO operator (up to the constant), as integrands at (w,w',x,x'):
                    #   O(w,w',x,x') + O(w',w,x',x)^dagger  with  O = drf_I2a;  LO is Hermitian in the same sense
                    Usw = dict(U); Usw['w'], Usw['wp'], Usw['x'], Usw['xp'] = U['wp'], U['w'], U['xp'], U['x']
                    sw = {'xp': site['x'], 'x': site['xp']}
                    o1 = Mo.op2(drf_I2a(S, U), st('xp', 'x'), uv)
                    o1h = np.conj(Mo.op2(drf_I2a(S, Usw), [sw['xp'], sw['x']], vu))
                    lo = Mo.op2(new_LO(S, U), st('xp', 'x'), uv); loh = np.conj(Mo.op2(new_LO(S, Usw), [sw['xp'], sw['x']], vu))
                    upd('(a) I.II (7.4): [O + O^dag(relabelled)] = -2 x LO operator', o1 + o1h, -2 * lo)
                    upd('(a) LO operator Eq.(s7-LO) Hermitian: LO = LO^dag(relabelled)', lo, loh)
                    for v in ('z', 'w'):
                        upd('(a) I.III Eq.(s7-I3) = (7.10), U(%s) block' % v, Mo.op3(new_I3(S, U, v), st('xp', 'x', 'y'), uv), Mo.op3(drf_I3(S, U, v), st('xp', 'x', 'y'), uv))
                    upd('(a) I.V quad: -A + B = (7.15) main colour (operator)', Mo.op2(-new_I5b_A(S, U) + new_I5b_B(S, U), st('xp', 'y'), uv), Mo.op2(drf_I5b_main(S, U), st('xp', 'y'), uv))
                    upd('(a) I.V quad: B = (7.15) 11/6-line colour (operator)', Mo.op2(new_I5b_B(S, U), st('xp', 'y'), uv), Mo.op2(drf_I5b_116(S, U), st('xp', 'y'), uv))
                    dq = sum(Mo.op2(C, st(*labs), uv) for C, labs in G2.terms_quad(_ctx(S), U))
                    upd('(a) II.I quad: R R of Eq.(s7-II1q) = (7.21)-(7.25) colour (gII terms_quad)', Mo.op2(new_II1q(S, U), st('xp', 'x'), uv), dq)
                    upd('(a) R: printed two forms of Eq.(s7-Rop) equal (tensor)', 0, np.abs(Rop(S, U, 'w', 'z', 'x') - Rop1(S, U, 'w', 'z', 'x')).max())
                    for v in ('yp', 'z'):
                        upd('(a) III.III quad Eq.(s7-O3b) = (7.38) colour, v=%s' % v, Mo.op2(new_O3b(S, U, v), st('xp', 'x'), uv), Mo.op2(G3.T_3b(S, U, v), st('xp', 'x'), uv))
                    oA = Mo.op3b(new_A3(S, U), st('xp', 'y', 'x'), uv) + 1j * dl('xp', 'y') * Mo.op2(new_A2(S, U), st('xp', 'x'), uv)
                    oA_d = Mo.op3b(G3.T_A3(S, U), st('xp', 'y', 'x'), uv) + 1j * dl('xp', 'y') * Mo.op2(G3.T_A2(S, U), st('xp', 'x'), uv)
                    o1a = Mo.op3b(G3.T_1a(S, U), st('xp', 'y', 'x'), uv); o2 = Mo.op3(G3.T_III2(S, U), st('y', 'xp', 'x'), uv)
                    upd('(a) N^(A) Eq.(s7-NA) = (7.45) (operator)', oA, oA_d)
                    upd('(a) N^(A) Eq.(s7-NA) = (7.17) + 2 x (7.34) (operator)', oA, o1a + 2 * o2)
                    for v in ('yp', 'z'):
                        oB = Mo.op3a(new_B3(S, U, v), st('xp', 'y', 'x'), uv) + 1j * dl('y', 'x') * Mo.op2(new_B2(S, U, v), st('xp', 'x'), uv)
                        oB_d = Mo.op3a(G3.T_B3(S, U, v), st('xp', 'y', 'x'), uv) + 1j * dl('y', 'x') * Mo.op2(G3.T_B2(S, U, v), st('xp', 'x'), uv)
                        o3a = Mo.op3a(G3.T_3a(S, U, v), st('xp', 'y', 'x'), uv); o5 = Mo.op3(G3.T_5(S, U, v), st('xp', 'x', 'y'), uv); o6 = Mo.op3(G3.T_6(S, U, v), st('xp', 'y', 'x'), uv)
                        upd('(a) N^(B) Eq.(s7-OB) = (7.48), v=%s (operator)' % v, oB, oB_d)
                        upd('(a) N^(B) Eq.(s7-OB) = (7.36) + 2(7.40) + 2(7.42), v=%s (operator)' % v, oB, o3a + 2 * o5 + 2 * o6)
                # (b) averages read from the .tex vs <psi|O|psi>
                upd('(b) LO: <psi|LO|psi> = (4.31) colour n Tr{(U^+(w\')-U^+(x\'))(U(w)-U(x))}/(N^2-1)', Mo.op2(new_LO(S, U), st('xp', 'x')),
                    n('xp', 'x') / (N**2 - 1) * np.trace((U['wp'] - U['xp']).T @ (U['w'] - U['x'])))
                upd('(b) Eq.(s7-I2b-avg) = <Eq.(s7-I2b)>', Mo.op3a(new_I2b(S, U), st('xp', 'x', 'y')), eval_avg('I2b', S, U, sig, n, dl))
                for v in ('z', 'w'):
                    upd('(b) Eq.(s7-I3-avg) = <Eq.(s7-I3)>, v=%s' % v, Mo.op3(new_I3(S, U, v), st('xp', 'x', 'y')), eval_avg('I3', S, U, sig, n, dl, v))
                upd('(b) Eq.(s7-I5b-avg) colour A = <A>', Mo.op2(new_I5b_A(S, U), st('xp', 'y')), n('xp', 'y') / (N**2 - 1) * eval_avg('I5bA', S, U, sig, n, dl))
                upd('(b) Eq.(s7-I5b-avg) colour B = <B>', Mo.op2(new_I5b_B(S, U), st('xp', 'y')), n('xp', 'y') / (N**2 - 1) * eval_avg('I5bB', S, U, sig, n, dl))
                upd('(b) Eq.(s7-II1q-avg) n Q/(N^2-1) = <R R>', Mo.op2(new_II1q(S, U), st('xp', 'x')), n('xp', 'x') / (N**2 - 1) * eval_avg('Q', S, U, sig, n, dl))
                upd('(b) Eq.(s7-II4-avg) first colour', Mo.op2(new_II4a(S, U), st('xp', 'x')), n('xp', 'x') / (N**2 - 1) * eval_avg('II4a', S, U, sig, n, dl))
                upd('(b) Eq.(s7-II4-avg) second colour', Mo.op2(new_II4b(S, U), st('xp', 'x')), n('xp', 'x') / (N**2 - 1) * eval_avg('II4b', S, U, sig, n, dl))
                for v in ('yp', 'z'):
                    upd('(b) Eq.(s7-O3b-avg) = <O_(3b)>, v=%s' % v, Mo.op2(new_O3b(S, U, v), st('xp', 'x')), n('xp', 'x') / (N**2 - 1) * eval_avg('O3b', S, U, sig, n, dl, v))
                oA = Mo.op3b(new_A3(S, U), st('xp', 'y', 'x')) + 1j * dl('xp', 'y') * Mo.op2(new_A2(S, U), st('xp', 'x'))
                upd('(b) Eq.(s7-NA-avg) = <Eq.(s7-NA)>', oA, eval_avg('A', S, U, sig, n, dl))
                Pp = G3.Printed(S, U, sig, n, dl)
                upd('(b) Eq.(s7-NA-avg) = draft (7.46) printed', eval_avg('A', S, U, sig, n, dl), Pp.A())
                for v in ('yp', 'z'):
                    oB = Mo.op3a(new_B3(S, U, v), st('xp', 'y', 'x')) + 1j * dl('y', 'x') * Mo.op2(new_B2(S, U, v), st('xp', 'x'))
                    upd('(b) Eq.(s7-OB-avg) = <O_B>, v=%s' % v, oB, eval_avg('B', S, U, sig, n, dl, v))
                    upd('(b) Eq.(s7-OB-avg) = draft (7.49) printed, v=%s' % v, eval_avg('B', S, U, sig, n, dl, v), Pp.B(v))
                    upd('(b) Eq.(s7-O3b-avg) = draft (7.39) printed, v=%s' % v, n('xp', 'x') / (N**2 - 1) * eval_avg('O3b', S, U, sig, n, dl, v), Pp.III3b(v))
            # Group I.V cubic: charges at (x', y, y'), y' takes the role of x in the site assignment
            for asg in itertools.product(range(ns), repeat=3):
                site = {'xp': asg[0], 'y': asg[1], 'yp': asg[2]}
                U = dict(Ufree); U['x'] = Ufree['xfree']   # x carries no charge in I.V cubic: free line
                U.update({p: Usite[site[p]] for p in site})
                st = lambda *ps: [site[p] for p in ps]
                sig = lambda a, b, c: Mo.sig[(site[a], site[b], site[c])]
                n = lambda a, b: Mo.n2[(site[a], site[b])]
                dl = lambda a, b: 1.0 if site[a] == site[b] else 0.0
                if ops:
                    upd('(a) I.V cubic Eq.(s7-I5a) = (7.13) (operator)', Mo.op3a(new_I5a(S, U), st('xp', 'y', 'yp'), 'uv'), Mo.op3a(drf_I5a(S, U), st('xp', 'y', 'yp'), 'uv'))
                upd('(b) Eq.(s7-I5a-avg) = <Eq.(s7-I5a)>', Mo.op3a(new_I5a(S, U), st('xp', 'y', 'yp')), eval_avg('I5a', S, U, sig, n, dl))
    pr('--- SU(%d), sites %s: %d singlet state(s) x %d Wilson-line sets x %d site assignments (x2 passes)' % (N, label, nstates, nU, ns**3))
    for k in sorted(worst): pr('   %-84s max rel dev %.1e   (max |value| %.2e)' % (k, worst[k], mag[k]))
    return worst

_CTX = {}
def _ctx(S):
    if S.N not in _CTX:
        class C: pass
        c = C(); c.f = S.f; c.N = S.N; c.A = S.n; _CTX[S.N] = c
    return _CTX[S.N]

if __name__ == '__main__':
    S3 = SUN(3); S4 = SUN(4)
    F3, F3b, A3 = S3.t, -np.conj(S3.t), -1j * S3.f
    F4, F4b, A4 = S4.t, -np.conj(S4.t), -1j * S4.f
    pr('Averages are read from', os.path.relpath(TX.TEX, HERE))
    for k, v in PY.items(): pr('  %-5s -> %s' % (k, v[:150] + ('...' if len(v) > 150 else '')))
    W = []
    W.append(run(3, (F3, F3, F3), '3 3 3', seed=1))
    W.append(run(3, (F3, F3b, A3), '3 3b 8', seed=2))
    W.append(run(3, (A3, A3, A3), '8 8 8', nstates=2, nU=1, seed=3))
    W.append(run(4, (F4, F4b, A4), '4 4b 15', nstates=1, nU=1, seed=4))
    worst = max(max(w.values()) for w in W if w)
    pr('=== largest deviation over all three-site checks: %.1e  -> %s' % (worst, 'ALL OK' if worst < 1e-10 else 'FAILURES'))
    pr('=== four charged sites (3 3 3b 3b): averages of the cubic terms are NOT expected to agree (f^{abc} part of the')
    pr('    three-point function, assumption of Eq. (s7-avg3)); quadratic averages must still agree:')
    run(3, (F3, F3, F3b, F3b), '3 3 3b 3b', nstates=1, nU=1, seed=5, ops=False)
    open(os.path.join(HERE, 's7s_colour.log'), 'w').write('\n'.join(out) + '\n')
