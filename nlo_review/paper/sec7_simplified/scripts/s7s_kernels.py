#!/usr/bin/env python3
"""s7s_kernels.py -- transverse and longitudinal checks of the kernels of the simplified Section 7.

The kernels of the simplified section are READ FROM THE .tex (s7s_tex.kernels: every \\equiv definition in the
align environments eq:s7-K3, eq:s7-K5a, eq:s7-K5b, eq:s7-KII, eq:s7-P1..P3, eq:s7-K3b, eq:s7-KB, eq:s7-KA) and compared,
prefactors included, with the draft equations they replace:
  * draft transcriptions made by hand for this check from the PDF (functions d_*: (7.10), (7.13), (7.15), (7.38), (7.48)),
    with the p^+ integrals and plus prescriptions of the draft done by quadrature;
  * the hand transcriptions of check_sec7/scripts/gII_kernels.py ((7.17), (7.21)-(7.25)) and gI_kernels.py (Gmain,
    the (7.15) kernel with the plus terms in closed form), made independently in the earlier checks;
  * the verified kernels of jhep_final/rows (converted from their TeX by the same parser).
Points are random (scale 0.3..3); k random; k^+ random.
Run: python3 -I s7s_kernels.py -> s7s_kernels.log
"""
import sys, os, io, ast, contextlib, numpy as np
from scipy import integrate, special
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
CHK = os.path.join(HERE, '../../notes/check_sec7/scripts'); sys.path.insert(0, CHK)
ROWS = os.path.join(HERE, '../../jhep_final/rows')
import s7s_tex as TX
with contextlib.redirect_stdout(io.StringIO()):
    import gII_kernels as G2K           # draft (7.17), (7.21)-(7.25) transcriptions (import runs a small self-test)
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
rng = np.random.default_rng(20261230)
def K(v): return v / (v @ v)
def sq(v): return v @ v if np.ndim(v) else v * v
gE = np.euler_gamma
def EE(s):
    si, ci = special.sici(abs(s)); return ci - gE - np.log(abs(s)) - 1j * np.sign(s) * si
def cquad(f, a, b, **kw):
    kw.setdefault('limit', 400); kw.setdefault('epsabs', 1e-13); kw.setdefault('epsrel', 1e-11)
    return integrate.quad(lambda t: f(t).real, a, b, **kw)[0] + 1j * integrate.quad(lambda t: f(t).imag, a, b, **kw)[0]
INT = lambda f: cquad(f, 0.0, 1.0)
def cross(a, b): return abs(a[0] * b[1] - a[1] * b[0])
def theta(x, z, w):
    X = x - w; Z = z - w; return np.arccos(np.clip(X @ Z / np.sqrt(sq(X) * sq(Z)), -1, 1))
pi = np.pi

# ------------------------------------------------------------- kernels of the simplified section, from the .tex
KER = {}
for lab in ('eq:s7-K3', 'eq:s7-K5a', 'eq:s7-K5b', 'eq:s7-KII', 'eq:s7-P1', 'eq:s7-P2', 'eq:s7-P3', 'eq:s7-K3b', 'eq:s7-KB', 'eq:s7-KA'):
    KER.update(TX.kernels(lab))
def nm(key):   # short names
    m = {r'\mathfrakK^{\rm(I)}_{(3z)}': 'K3z', r'\mathfrakK^{\rm(I)}_{(3w)}': 'K3w', r'\mathfrakK^{\rm(I)}_{(5a)}': 'K5a',
         r'\mathfrakK^{\rm(I)}_{(5b)}': 'K5b', r'\mathfrakK^{\rm(II)}_{(1)}': 'KII', r'\mathcalP_1': 'P1', r'\mathcalP_2': 'P2',
         r'\mathcalP_3': 'P3', r"\mathfrakK^{(\mathbfy')}_{(3b)}": 'K3by', r'\mathfrakK^{(\mathbfz)}_{(3b)}': 'K3bz',
         r"\mathfrakK^{(\mathbfw')}_{(3b)}": 'K3bw', r"\mathfrakK^{(\mathbfy')}_{\rmB}": 'KBy', r'\mathfrakK^{(\mathbfz)}_{\rmB}': 'KBz',
         r'\mathfrakK_{\rmA}': 'KA'}
    return m[key]
PYK = {nm(k): v for k, v in KER.items()}
def ev(name, P, **extra):
    env = dict(K=K, sq=sq, log=np.log, exp=np.exp, EE=EE, INT=INT, cross=cross, sqrt=np.sqrt, arccos=np.arccos)
    env.update(P); env.update(extra)
    if 'theta_w' in PYK[name]: env['theta_w'] = theta(P['x'], P['z'], P['w'])
    if name in ('K5a', 'K5b'): env['s'] = P['k'] @ (P['x'] - P['z'])
    if name == 'KII':
        x, z, w, xp, wp = P['x'], P['z'], P['w'], P['xp'], P['wp']
        env['D'] = sq(xp - wp) * sq(x - z) - sq(x - w) * sq(xp - z)
        for q in ('P1', 'P2', 'P3'): env[q] = ev(q, P)
    env['__builtins__'] = {}
    return eval(PYK[name], env)
def row(fname, P, **extra):
    t = open(os.path.join(ROWS, fname)).read()
    py = TX.kernel_py(t[t.index(r'\equiv') + 6:t.index(r'\end{align}')])
    env = dict(K=K, sq=sq, log=np.log, exp=np.exp, EE=EE, sqrt=np.sqrt, arccos=np.arccos); env.update(P); env.update(extra)
    env['__builtins__'] = {}
    return eval(py, env), py

def pts():
    P = {n: rng.normal(size=2) * rng.choice([0.3, 1.0, 3.0]) for n in ('x', 'y', 'z', 'w', 'xp', 'wp', 'yp')}
    P['k'] = rng.normal(size=2) * rng.choice([0.5, 1.5, 4.0]); return P
worst = {}
def rec(key, a, b):
    r = abs(a - b) / max(abs(a), abs(b), 1e-300); worst[key] = max(worst.get(key, 0), r)

# ------------------------------------------------------------- draft transcriptions (from the PDF, for this check)
def d710_z(P):       # (7.10) first block, kernel in the curly bracket (arccos form)
    x, y, z, w, xp, wp = (P[n] for n in ('x', 'y', 'z', 'w', 'xp', 'wp')); Kp = K(xp - wp)
    t1 = (Kp @ K(y - z) / (2 * sq(z - w)) + Kp @ K(z - w) * (K(y - z) @ K(x - z)) - Kp @ K(x - w) * (K(y - z) @ K(z - w))
          - Kp @ K(x - w) * (K(y - z) @ K(x - z))) * np.log(sq(x - z) / sq(x - w))
    arg = (sq(x - w) - (x - w) @ (x - z)) / np.sqrt(sq(x - w) * sq(z - w))
    t2 = np.arccos(arg) / (np.sqrt(sq(x - w) * sq(x - z) - ((x - w) @ (x - z))**2) * sq(z - w)) * (
        Kp @ (z - w) * (K(y - z) @ (x - w)) - (x - w) @ (x - z) / sq(x - z) * (Kp @ (z - w)) * (K(y - z) @ (x - z))
        + Kp @ (x - z) * (K(y - z) @ (z - w)) - (x - w) @ (x - z) / sq(x - w) * (Kp @ (x - w)) * (K(y - z) @ (z - w)))
    t3 = 1 / (2 * sq(z - w)) * np.log(sq(z - w) / sq(x - w)) * (Kp @ K(x - w) * (K(y - z) @ (z - w)) - Kp @ (z - w) * (K(y - z) @ K(x - z)))
    return t1 + t2 + t3
def d710_w_full(P, kp):   # (7.10) second term: -(1/(2pi)^3)(ig^4/(4pi^4))(1/k^+) int_0^{k^+} dp^+/(2pi) [1/p^+]_+ e^{-ik.(z-w)p^+/k^+} KK  (prefactor w/o (2pi)^-3 g^4 f)
    x, y, z, w, xp, wp, k = (P[n] for n in ('x', 'y', 'z', 'w', 'xp', 'wp', 'k'))
    s = k @ (z - w); f = lambda p: np.exp(-1j * s * p / kp)
    I = cquad(lambda p: (f(p) - f(0.0)) / p, 0, kp)              # int dp^+ [1/p^+]_+ f
    return -1j / (4 * pi**4) / kp * I / (2 * pi) * (K(x - z) @ K(w - z)) * (K(xp - wp) @ K(y - w))
def d713_full(P, kp):     # (7.13): (ig^4/(16pi^4))(1/k^+2) int_0^{k^+} dp^+/(2pi) [...]  (w/o (2pi)^-3 g^4)
    x, y, z, yp, xp, wp, k = (P[n] for n in ('x', 'y', 'z', 'yp', 'xp', 'wp', 'k'))
    s = k @ (x - z); Kp = K(xp - wp)
    A = Kp @ K(z - x) * (K(y - z) @ K(yp - x)); B = Kp @ K(y - z) * (K(z - x) @ K(yp - x)); C = Kp @ K(yp - x) * (K(z - x) @ K(y - z))
    ph = lambda p: np.exp(-1j * s * p / kp); ph3 = lambda p: np.exp(-1j * s) * np.exp(-1j * (-s) * p / kp)
    I1 = cquad(ph, 0, kp); I2 = cquad(lambda p: kp / p * (ph(p) - 1.0), 0, kp); I3 = cquad(lambda p: kp / p * (ph3(p) - ph3(0.0)), 0, kp)
    return 1j / (16 * pi**4) / kp**2 / (2 * pi) * (I1 * A - I2 * B - I3 * C)
def d715_br(P, p, kp):    # (7.15): integrand of the main term (curly bracket, first part), as printed (p = p^+)
    x, y, z, xp, wp, k = (P[n] for n in ('x', 'y', 'z', 'xp', 'wp', 'k'))
    Kp = K(xp - wp); Kzx = K(z - x); Kxz = K(x - z); yx2, yz2, xz2 = sq(y - x), sq(y - z), sq(x - z); Dd = yx2 - yz2
    e = np.exp(-1j * (k @ (x - z)) * p / kp)
    br = (p * (kp - p) / kp**2 * Dd / xz2 * (Kp @ Kzx)
          + (kp - p) / kp * (Kp @ Kzx) * ((y - z) @ Kxz + 0.5 * (y - z) @ K(y - x) - Dd / (2 * xz2))
          + p / kp * (Kp @ Kzx) * ((y - x) @ Kxz - 0.5 * (y - x) @ K(y - z) - Dd / (2 * xz2))
          + yx2 / yz2 * (-((y - z) @ Kp) / xz2 + 0.5 * ((y - z) @ Kp) * (Kzx @ K(y - x)))
          + yz2 / yx2 * (-((y - x) @ Kp) / xz2 - 0.5 * ((y - x) @ Kp) * (Kzx @ K(y - z)))
          - ((y - x) @ Kzx) * (Kxz @ Kp) + 0.5 * ((y - x) @ Kzx) * (K(y - z) @ Kp)
          - ((y - z) @ Kzx) * (Kxz @ Kp) - 0.5 * (K(y - x) @ Kp) * ((y - z) @ Kzx))
    return kp * e / (p * yx2 + (kp - p) * yz2) * br
def d715_full(P, kp):     # (7.15) main term with its two plus terms: (g^4/(8pi^4))(1/k^+2) int_0^{k^+} dp^+/(2pi) {...}
    x, y, z, xp, wp, k = (P[n] for n in ('x', 'y', 'z', 'xp', 'wp', 'k'))
    Kp = K(xp - wp); Kzx = K(z - x); yx2, yz2, xz2 = sq(y - x), sq(y - z), sq(x - z)
    e = lambda p: np.exp(-1j * (k @ (x - z)) * p / kp)
    Bz = -((y - z) @ Kp) / xz2 + 0.5 * ((y - z) @ Kp) * (Kzx @ K(y - x))
    Bx = -((y - x) @ Kp) / xz2 - 0.5 * ((y - x) @ Kp) * (Kzx @ K(y - z))
    I0 = cquad(lambda p: d715_br(P, p, kp), 0, kp)
    Ia = cquad(lambda p: kp / p * (e(p) - e(0.0)), 0, kp)                   # [k^+/p^+]_+
    Ib = cquad(lambda p: kp / (kp - p) * (e(p) - e(kp)), 0, kp)             # [k^+/(k^+-p^+)]_+
    return 1 / (8 * pi**4) / kp**2 / (2 * pi) * (I0 - Ia / yz2 * Bz - Ib / yx2 * Bx)
def d715_116(P, kp):      # (7.15) last term, without N_c: (g^4/(8pi^4))(1/k^+2) int dp^+/(2pi) [2 - p(k-p)/k^2] e^{-ik.(x-z)} KK...
    x, y, z, xp, wp, k = (P[n] for n in ('x', 'y', 'z', 'xp', 'wp', 'k'))
    I = integrate.quad(lambda p: 2 - p * (kp - p) / kp**2, 0, kp)[0]
    return 1 / (8 * pi**4) / kp**2 / (2 * pi) * I * np.exp(-1j * (k @ (x - z))) * (K(xp - wp) @ K(y - x)) * ((y - x) @ K(y - z)) / sq(x - z)
def d738(P, p, kp):       # (7.38): coefficients of O^(y') and O^(z) at fixed p^+ (w/o (2pi)^-3 g^4 and w/o dp^+/(2pi)),
    # regular part and coefficient of the distribution [k^+/(p^+(p^++k^+))]_+ separately
    x, z, w, xp, yp = (P[n] for n in ('x', 'z', 'w', 'xp', 'yp'))
    A, B = sq(x - z), sq(x - w); den = p * A + kp * B; Kyz = K(yp - z); Kxy = K(xp - yp)
    br = (Kyz @ Kxy * (p * (A - B) / (sq(z - w) * (p + kp)**2)
                       + p / (kp * (p + kp)) * ((x - z) @ K(z - w) - 0.5 * (x - z) @ K(x - w) - (A - B) / (2 * sq(z - w)))
                       + 1 / (p + kp) * ((x - w) @ K(z - w) + 0.5 * (x - w) @ K(x - z) - (A - B) / (2 * sq(z - w))))
          + (A - B) / ((p + kp) * B) * ((x - w) @ Kxy * (K(z - w) @ Kyz) + 0.5 * (K(x - z) @ Kyz) * ((x - w) @ Kxy))
          - 1 / kp * ((x - z) @ Kyz * (K(z - w) @ Kxy) - 0.5 * ((x - z) @ Kyz) * (K(x - w) @ Kxy)
                      + (x - w) @ Kyz * (K(z - w) @ Kxy) + 0.5 * (K(x - z) @ Kxy) * ((x - w) @ Kyz)))
    first = 1 / (4 * pi**4) * br / den
    plus = -1 / (4 * pi**4) / kp / B * ((x - w) @ Kxy * (K(z - w) @ Kyz) + 0.5 * (K(x - z) @ Kyz) * ((x - w) @ Kxy))
    a = (x - z) @ Kxy * (K(z - w) @ Kyz) - 0.5 * ((x - z) @ Kxy) * (K(x - w) @ Kyz)
    b = (x - z) @ K(xp - z) * (K(z - w) @ Kyz) - 0.5 * ((x - z) @ K(xp - z)) * (K(x - w) @ Kyz)
    third = -1 / (4 * pi**4) / kp**2 * p / den
    return dict(y_reg=first + third * a, y_plus=plus, z_reg=-third * b)
def d738_log(P, kp):      # (7.38) last term (w/o (2pi)^-3 g^4): (1/(8pi^5))(1/k^+) ...
    x, z, w, xp, wp = (P[n] for n in ('x', 'z', 'w', 'xp', 'wp'))
    A, B = sq(x - z), sq(x - w)
    return 1 / (8 * pi**5) / kp * B / (A - B) * np.log(A / B) * (K(x - z) @ K(xp - z) * (K(z - w) @ K(wp - z)) - 0.5 * (K(x - z) @ K(xp - z)) * (K(x - w) @ K(wp - z)))
def d748(P, p, kp):       # (7.48): (ig^4/(8pi^4))(1/k^+) ... coefficients of the L(y') and L(z) colour operators (w/o (2pi)^-3 g^4 i)
    x, y, z, w, xp, yp = (P[n] for n in ('x', 'y', 'z', 'w', 'xp', 'yp'))
    c = 1 / (8 * pi**4) / kp
    yreg = c * (1 / (p + kp) * (K(yp - z) @ K(xp - yp) * (K(y - w) @ K(x - z)) - K(yp - z) @ K(x - z) * (K(xp - yp) @ K(y - w)))
                - 1 / kp * (K(yp - z) @ K(y - w)) * (K(x - z) @ K(xp - yp)))
    yplus = -c * (K(yp - z) @ K(x - z)) * (K(xp - yp) @ K(y - w))
    zreg = c / kp * (K(yp - z) @ K(y - w)) * (K(x - z) @ K(xp - z))
    return dict(y_reg=yreg, y_plus=yplus, z_reg=zreg)
def d736_40_42(P, p, kp):  # kernels of (7.36), (7.40), (7.42): printed identical; returned for (7.36) normalisation ig^4/(8pi^4)
    return d748(P, p, kp)

# ------------------------------------------------------------- independent transcription gI_kernels.Gmain (by ast)
src = open(os.path.join(CHK, 'gI_kernels.py')).read(); tree = ast.parse(src)
ns_g = dict(np=np, integrate=integrate, special=special, Kv=K, dot=np.dot, gE=gE)
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in ('Gmain', 'Eclosed', 'G116'):
        exec(compile(ast.Module([node], []), 'gI_kernels.py', 'exec'), ns_g)

# ============================================================= checks
pr('Kernels read from', os.path.relpath(TX.TEX, HERE) + ':')
for k_, v in PYK.items(): pr('  %-5s %s' % (k_, v[:140] + ('...' if len(v) > 140 else '')))
pr('')
NPT = 300
for it in range(NPT):
    P = pts(); kp = float(rng.uniform(0.3, 3.0))
    x, y, z, w, xp, wp, yp, k = (P[n] for n in ('x', 'y', 'z', 'w', 'xp', 'wp', 'yp', 'k'))
    # --- Group I.III
    rec('I.III  (s7-K3) K_(3z) [theta_w form] = (7.10) first block [arccos form]', ev('K3z', P), d710_z(P))
    rjz, _ = row('K-z_rm_I_III.tex', P)
    rec('I.III  (s7-K3) K_(3z) = jhep K^(z)_I.III', ev('K3z', P), rjz)
    rjw, _ = row('K-w_rm_I_III.tex', P)
    rec('I.III  (s7-K3) K_(3w) = jhep K^(w)_I.III', ev('K3w', P), rjw)
    if it < 60:
        rec('I.III  i/(8pi^5 k^+) K_(3w) = (7.10) second term (p^+ quadrature, [1/p^+]_+)', 1j / (8 * pi**5) / kp * ev('K3w', P), d710_w_full(P, kp))
    s_ = k @ (z - w); Kc = (K(y - z) @ K(w - z)) * (K(xp - wp) @ K(x - w))
    lhs = 1 / (2 * sq(z - w)) * np.log(sq(z - w) / sq(x - w)) * (K(xp - wp) @ K(x - w)) * (K(y - z) @ (z - w))
    rhs = (-0.5 * np.log(sq(z - w) / sq(x - w)) - EE(s_)) * Kc + EE(s_) * Kc
    rec('I.III  (s7-I3D) split for pair D (identity)', lhs, rhs)
    # --- Group I.V
    if it < 60:
        rec('I.V    i/(32pi^5 k^+) K_(5a) = (7.13) (p^+ quadrature, plus prescriptions)', 1j / (32 * pi**5) / kp * ev('K5a', P), d713_full(P, kp))
    if it < 25:
        k5b = ev('K5b', P)
        rec('I.V    1/(16pi^5 k^+) K_(5b) = (7.15) main+plus terms (p^+ quadrature)', 1 / (16 * pi**5) / kp * k5b, d715_full(P, kp))
        rec('I.V    K_(5b) = gI_kernels.Gmain (independent transcription of (7.15))', k5b, ns_g['Gmain'](x, y, z, xp, wp, k))
        s5 = k @ (x - z)
        mine116 = 1 / (16 * pi**5) / kp * 11 / 6 * np.exp(-1j * s5) * (K(xp - wp) @ K(y - x)) * ((y - x) @ K(y - z)) / sq(x - z)
        rec('I.V    11/6 term of (s7-I5b) = (7.15) last term (p^+ quadrature of 2 - xi(1-xi))', mine116, d715_116(P, kp))
    # --- Group II.I
    c, d, e, f, g = G2K.draft_quad(x, z, w, xp, wp)
    rec('II.I   (s7-KII) K^(II)_(1) = (7.21)+(7.22)+(7.23)+(7.24)+(7.25) (gII transcription)', ev('KII', P), c + d + e + f + g)
    rec('II.I   (s7-P1) P_1 = N_ab of (7.21) (gII)', ev('P1', P), G2K.Nab(x, z, w, xp, wp))
    rec('II.I   (s7-P2) P_2 = bracket of (7.23) (gII)', ev('P2', P), G2K.Nc(x, z, w, xp, wp))
    rec('II.I   (s7-P3) P_3 = bracket of (7.24) (gII)', ev('P3', P), G2K.Nd(x, z, w, xp, wp))
    jq = sum(G2K.ref[q](x, y, z, w, xp, wp) * sg for q, sg in (('a', 1), ('b', -1), ('c', 1), ('d', 1))) - 0.5 / (sq(z - w) * sq(z - wp))
    rec('II.I   (s7-KII) = jhep K^quad,a - K^quad,b + K^quad,c + K^quad,d - 1/(2(z-w)^2(z-w\')^2)', ev('KII', P), jq)
    # --- N^(A)
    rec('N^(A)  (s7-KA) K_A = (7.45) kernel = (7.17) kernel (gII transcription)', ev('KA', P), G2K.draft_K1(x, y, z, w, xp, wp))
    rec('N^(A)  (s7-KA) K_A = -jhep K^(1)', ev('KA', P), -G2K.ref['K1'](x, y, z, w, xp, wp))
    # --- Group III.III quadratic, at random p^+
    for p in (float(rng.uniform(0.01, 0.5)) * kp, float(rng.uniform(0.5, 20)) * kp):
        D = d738(P, p, kp); env = dict(P, kp=kp, pp=p)
        pref = 1 / (4 * pi**4) / kp
        y0 = pref * ev('K3by', env, PL=0); y1 = pref * ev('K3by', env, PL=1); z0 = pref * ev('K3bz', env, PL=0)
        rec('III.III (s7-K3b) regular part of g^4/(4pi^4 k^+) K^(y\')_(3b) = (7.38)', y0, D['y_reg'])
        rec('III.III (s7-K3b) coefficient of [k^+/(p^+(p^++k^+))]_+ in K^(y\')_(3b) = (7.38)', (y1 - y0) / (kp / (p * (p + kp))), D['y_plus'])
        rec('III.III (s7-K3b) g^4/(4pi^4 k^+) K^(z)_(3b) = (7.38)', z0, D['z_reg'])
        # --- N^(B)
        B = d748(P, p, kp); pb = 1 / (8 * pi**4) / kp
        b0 = pb * ev('KBy', env, PL=0); b1 = pb * ev('KBy', env, PL=1); bz = pb * ev('KBz', env)
        rec('N^(B)  (s7-KB) regular part of K^(y\')_B = (7.48)', b0, B['y_reg'])
        rec('N^(B)  (s7-KB) coefficient of the plus distribution in K^(y\')_B = (7.48)', (b1 - b0) / (kp / (p * (p + kp))), B['y_plus'])
        rec('N^(B)  (s7-KB) K^(z)_B = (7.48)', bz, B['z_reg'])
        xi = p / kp
        ry0, _ = row('K-y_rm_III.tex', P, xi=xi, PL=0); ry1, _ = row('K-y_rm_III.tex', P, xi=xi, PL=1); rz, _ = row('K-z_rm_III.tex', P)
        rec('N^(B)  (s7-KB) k^+ x regular part of K^(y\')_B = jhep K^(y\')_III (xi = p^+/k^+)', kp * ev('KBy', env, PL=0), ry0)
        rec('N^(B)  (s7-KB) plus coefficient = jhep coefficient of [1/(xi(1+xi))]_+', (ev('KBy', env, PL=1) - ev('KBy', env, PL=0)) / (kp / (p * (p + kp))),
            (ry1 - ry0) / (1 / (xi * (1 + xi))))
        rec('N^(B)  (s7-KB) k^+ K^(z)_B = jhep K^(z)_III', kp * ev('KBz', env), rz)
    rec('III.III (s7-K3b) g^4/(8pi^5 k^+) K^(w\')_(3b) = (7.38) log term', 1 / (8 * pi**5) / kp * ev('K3bw', P), d738_log(P, kp))
    # S2 split identity
    p = float(rng.uniform(0.01, 10)) * kp; A_, B_ = sq(x - z), sq(x - w)
    rec('III.III split p^+/(p^+A+k^+B) = 1/A - k^+B/(A(p^+A+k^+B)) (identity)', p / (p * A_ + kp * B_), 1 / A_ - kp * B_ / (A_ * (p * A_ + kp * B_)))
for k_ in sorted(worst): pr('%-100s max rel dev %.1e' % (k_, worst[k_]))
# ------------------------------------------------------------- Group II.I: behaviour on D = 0, alternative grouping (groupII S2)
from scipy.optimize import brentq
mxd = 0; nsurf = 0; alt = 0
for _ in range(400):
    P = pts(); x, z, w, xp = P['x'], P['z'], P['w'], P['xp']
    dirn = rng.normal(size=2); dirn /= np.linalg.norm(dirn); wp0 = P['wp']
    Df = lambda t: sq(xp - (wp0 + t * dirn)) * sq(x - z) - sq(x - w) * sq(xp - z)
    ts = np.linspace(-4, 4, 801); vals = [Df(t) for t in ts]
    idx = [i for i in range(800) if vals[i] * vals[i + 1] < 0]
    if not idx: continue
    t0 = brentq(Df, ts[idx[0]], ts[idx[0] + 1], xtol=1e-15)
    Q = dict(P); Q['wp'] = wp0 + t0 * dirn
    a, b = ev('P2', Q), ev('P3', Q); mxd = max(mxd, abs(a + b) / max(abs(a), abs(b))); nsurf += 1
    # alternative (groupII S2): (1/D){log(AB'/(A'B)) (P1 - P3) + log(A/B) (P2 + P3)} - 1/(2(z-w)^2(z-w')^2)
    R = pts(); x, z, w, xp, wp = R['x'], R['z'], R['w'], R['xp'], R['wp']
    A_, B_, Ap, Bp = sq(x - z), sq(x - w), sq(xp - z), sq(xp - wp); Dd = Bp * A_ - B_ * Ap
    altK = (np.log(A_ * Bp / (Ap * B_)) * (ev('P1', R) - ev('P3', R)) + np.log(A_ / B_) * (ev('P2', R) + ev('P3', R))) / Dd - 0.5 / (sq(z - w) * sq(z - wp))
    alt = max(alt, abs(altK - ev('KII', R)) / abs(ev('KII', R)))
pr('II.I   P_2 + P_3 on the surface D = 0 (%d random points): max |P_2+P_3|/max(|P_2|,|P_3|) = %.1e' % (nsurf, mxd))
pr('II.I   alternative grouping (1/D){log[..](P_1-P_3) + log[(x-z)^2/(x-w)^2](P_2+P_3)} = K^(II)_(1): max rel dev %.1e' % alt)
# ------------------------------------------------------------- R^i of Eq. (s7-R) vs (7.8) (gI_kernels.R, independent transcription)
tR = TX._strip(TX.align_by_label('eq:s7-R')); tR = tR[tR.index('=') + 1:]
for a_, b_ in ((r'\mathbf p^2', r'(\mathbf p)^2'), (r'\mathbf q^2', r'(\mathbf q)^2'), ('q^i', r'\mathbf q'), ('p^i', r'\mathbf p'),
               (r'\mathbf q', r'\mathbf x'), (r'\mathbf p', r'\mathbf y')):
    tR = tR.replace(a_, b_)
pyR = TX.kernel_py(tR)
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name == 'R':
        exec(compile(ast.Module([node], []), 'gI_kernels.py', 'exec'), ns_g)
wR = 0
for _ in range(500):
    q_, p_ = rng.normal(size=(2, 2))
    a_ = eval(pyR, dict(__builtins__={}, x=q_, y=p_, K=K, sq=sq, log=np.log)); b_ = ns_g['R'](q_, p_)
    wR = max(wR, np.abs(a_ - b_).max() / np.abs(b_).max())
pr('I.II   (s7-R) R^i(q,p) read from the .tex = (7.8) (gI_kernels.R): max rel dev %.1e   [%s]' % (wR, pyR))
# ------------------------------------------------------------- controls (must be O(1): the comparisons are sensitive)
P = pts(); kp = 1.7; p = 0.9
env = dict(P, kp=kp, pp=p); D = d738(P, p, kp)
pr('control: plus coefficient of K^(y\')_(3b) with an extra 1/k^+ (an error found and corrected in the first draft of the section): rel dev %.2f'
   % (abs((ev('K3by', env, PL=1) - ev('K3by', env, PL=0)) / (kp / (p * (p + kp))) / (4 * pi**4) / kp / kp - D['y_plus']) / abs(D['y_plus'])))
x, y, z, w, xp, wp = (P[n] for n in ('x', 'y', 'z', 'w', 'xp', 'wp'))
pr('control: K_(3w) with E(-s) instead of E(s): rel dev %.2f' % (abs(EE(-(P['k'] @ (z - w))) - EE(P['k'] @ (z - w))) / abs(EE(P['k'] @ (z - w)))))
W1 = max(list(worst.values()) + [mxd, alt, wR])


# ------------------------------------------------------------- longitudinal closed forms and numbers
pr('\nClosed forms (Eq. (s7-E)) against quadrature:')
wl = 0
for s in (-7.3, -0.4, 0.05, 1.0, 3.7, 25.0):
    Eq = cquad(lambda u: (np.exp(-1j * s * u) - 1) / u, 0, 1)
    Fq = cquad(lambda u: (np.exp(-1j * s * u) - np.exp(-1j * s)) / (1 - u), 0, 1)
    Gq = cquad(lambda u: np.exp(-1j * s * u), 0, 1)
    d1, d2, d3 = abs(Eq - EE(s)), abs(Fq - np.exp(-1j * s) * EE(-s)), abs(Gq - (1 - np.exp(-1j * s)) / (1j * s))
    wl = max(wl, d1, d2, d3)
    pr('  s=%6.2f  |E_quad-E|=%.1e  |[1/(1-xi)]_+ - e^{-is}E(-s)|=%.1e  |int e^{-is xi} - (1-e^{-is})/(is)|=%.1e' % (s, d1, d2, d3))
pr('  int_0^1 dxi [2 - xi(1-xi)] = %.15f  (11/6 = %.15f)' % (integrate.quad(lambda u: 2 - u * (1 - u), 0, 1)[0], 11 / 6))
# Group II.IV: change of variables xi = k^+/(p^++k^+) with a damped test function of the phase
pr('Group II.IV: int_0^inf dp^+/(2pi) p^+/(p^++k^+)^2 e^{-i s (1+p^+/k^+)} h(p^+)  vs  (1/(2pi)) int_0^1 dxi (1-xi)/xi e^{-i s/xi} h(p^+(xi)):')
for kp, s in ((0.7, 1.3), (2.0, -0.6)):
    h = lambda p: np.exp(-p / 5.0)
    lhs = cquad(lambda p: p / (p + kp)**2 * np.exp(-1j * s * (1 + p / kp)) * h(p), 0, 400) / (2 * pi)
    rhs = cquad(lambda u: (1 - u) / u * np.exp(-1j * s / u) * h(kp * (1 - u) / u), 1e-12, 1) / (2 * pi)
    wl = max(wl, abs(lhs - rhs) / abs(lhs))
    pr('  k^+=%.1f s=%.1f: %.12f%+.12fi  %.12f%+.12fi  rel dev %.1e' % (kp, s, lhs.real, lhs.imag, rhs.real, rhs.imag, abs(lhs - rhs) / abs(lhs)))
pr('  prefactor: (g^4 N_c/(4 pi^3)) (1/(2 pi)) = g^4 N_c/(8 pi^4): %.1e' % abs(1 / (4 * pi**3) / (2 * pi) - 1 / (8 * pi**4)))
# instantaneous distribution (s7-inst), with a smooth test function in s
a_, b_ = 0.7, 0.4; phi = lambda s: np.exp(-(s - a_)**2) * (1 + b_ * s)
pv = integrate.quad(lambda s: (phi(s) - phi(-s)) / s, 0, 30, limit=400)[0]
for T in (80, 320):
    re_ = integrate.quad(lambda s: phi(s) * T * np.sinc(s * T / pi), -30, 30, limit=4000)[0]
    im_ = integrate.quad(lambda s: -phi(s) * np.sin(s * T / 2) * T * np.sinc(s * T / (2 * pi)), -30, 30, limit=4000)[0]
    pr('  (s7-inst): int ds phi(s) int_0^T dxi e^{-is xi} = %.8f%+.8fi ; pi phi(0) - i P int phi/s = %.8f%+.8fi  (T=%d)' % (re_, im_, pi * phi(0), -pv, T))
# prefactor conversions (exact rational checks in floating point)
pr('Prefactors (draft -> simplified, xi = p^+/k^+, dp^+ = k^+ dxi):')
for txt, a, b in (('(7.10) 2nd: (1/(4pi^4))(1/k^+)(1/(2pi)) [1/p^+]_+dp^+ -> 1/(8pi^5)(1/k^+)[1/xi]_+dxi', 1 / (4 * pi**4) / (2 * pi), 1 / (8 * pi**5)),
                  ('(7.13): (1/(16pi^4))(1/k^+2)(k^+/(2pi)) -> 1/(32pi^5)(1/k^+)', 1 / (16 * pi**4) / (2 * pi), 1 / (32 * pi**5)),
                  ('(7.15): (1/(8pi^4))(1/k^+2)(k^+/(2pi)) -> 1/(16pi^5)(1/k^+)', 1 / (8 * pi**4) / (2 * pi), 1 / (16 * pi**5)),
                  ('(7.4)+c.c. vs LO: 2 (g^4Nc/(32pi^4)) / (g^2/(2pi^2)) = g^2Nc/(8pi^2)', 2 / (32 * pi**4) / (1 / (2 * pi**2)), 1 / (8 * pi**2)),
                  ('LO (s7-LO) average vs (4.31): (1/(2pi)^3)(g^2/(2pi^2)) = alpha_s/(4pi^4), alpha_s = g^2/(4pi)', 1 / (2 * pi)**3 / (2 * pi**2), 1 / (4 * pi) / (4 * pi**4))):
    pr('  %-100s dev %.1e' % (txt, abs(a - b) / b)); wl = max(wl, abs(a - b) / b)
pr('\n=== transverse kernels: largest deviation %.1e ; longitudinal: %.1e  -> %s' % (W1, wl, 'ALL OK' if max(W1, wl) < 1e-8 else 'FAILURES'))
open(os.path.join(HERE, 's7s_kernels.log'), 'w').write('\n'.join(out) + '\n')
