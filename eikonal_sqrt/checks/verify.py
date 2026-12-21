"""
Symbolic verification of every algebraic claim in eikonal_sqrt/.

Covers:
  [P1]  'Problem of Identity ...' (1+1 and 3+1 sections)
  [P2]  'On the square root of eikonal equation'
  [P3]  handwritten 'Solving the 2nd eikonal equation by separation of variables'
  [N]   the new results of the draft paper (rank theorem, determinant vs Clifford roots,
        massive case, spinor square of a null gradient, geometric optics/transport,
        equivalence with standard Dirac/Weyl, comparison with Maxwell/KG)

Run:  python3 verify.py      (needs sympy)
"""
import sympy as sp

I = sp.I
results = []


def check(label, cond):
    ok = bool(cond)
    results.append((label, ok))
    print(("PASS " if ok else "FAIL ") + label)


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def mzero(M):
    return sp.simplify(sp.expand(M)) == sp.zeros(*M.shape)


def nzero(M, symbols, trials=5, tol=1e-10):
    """numerical check of an identity at random points (for trig-heavy expressions)"""
    import random
    random.seed(1)
    M = sp.Matrix(M)
    for _ in range(trials):
        vals = {s_: sp.Float(random.uniform(0.2, 1.3)) for s_ in symbols}
        if any(abs(complex(sp.N(q.subs(vals)))) > tol for q in M):
            return False
    return True


# Pauli matrices and helpers
s0 = sp.eye(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -I], [I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
Z2 = sp.zeros(2)


def blk(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


def acomm(a, b):
    return a * b + b * a


c, m, hbar = sp.symbols('c m hbar', positive=True)
x, y, z, t = sp.symbols('x y z t', real=True)
px, py, pz, pt, p0 = sp.symbols('p_x p_y p_z p_t p_0')

# ---------------------------------------------------------------- [P1] 1+1
print("\n=== [P1] Problem of Identity, 1+1 ===")
X = sp.symbols('X')
check("P1: x^2-4 == (x-2)(x+2) identically (A and B are the same proposition)",
      zero(X**2 - 4 - (X - 2) * (X + 2)))

Sf = sp.Function('S')(z, t)
Sz, St = sp.diff(Sf, z), sp.diff(Sf, t)
A_eq = Sz**2 - St**2 / c**2
B_eq = (Sz + St / c) * (Sz - St / c)
check("P1 (8),(9): A and B are pointwise identical", zero(A_eq - B_eq))

# B+ : -Sz + St/c = 0  and B- : Sz + St/c = 0
f, g = sp.Function('f'), sp.Function('g')
Splus = f(z + c * t)
Sminus = g(z - c * t)
check("P1 (10): S+ = f(z+ct) solves B+",
      zero(-sp.diff(Splus, z) + sp.diff(Splus, t) / c))
check("P1 (11): S- = g(z-ct) solves B-",
      zero(sp.diff(Sminus, z) + sp.diff(Sminus, t) / c))
# B+ AND B- simultaneously: only constant S, and then A is TRUE (0 = 0),
# contradicting row 4 of the truth table (A = F).
a_, b_ = sp.symbols('a b')
sol = sp.solve([-a_ + b_ / c, a_ + b_ / c], [a_, b_], dict=True)
check("P1: B+ AND B- forces dS/dz = dS/dt = 0 (S const)", sol == [{a_: 0, b_: 0}])
check("P1: ... and for S const, A holds (0 = 0): truth-table row (T,T)->A=F is wrong",
      A_eq.subs(Sf, 7).doit() == 0)
# superposition fails: f(z+ct)+g(z-ct) gives 4 f' g'
Ssum = Splus + Sminus
res = sp.diff(Ssum, z)**2 - sp.diff(Ssum, t)**2 / c**2
check("P1: f(z+ct)+g(z-ct) gives A-residual = 4 f' g' (no superposition)",
      zero(res - 4 * sp.diff(Splus, z) * sp.diff(Sminus, z)))

# (21) diagonal operator  -sigma_z d_z + I d_t /c  on (S+, S-)
pz_, pt_ = sp.symbols('k_z k_t')  # symbols standing for d_z, d_t
Ddiag = -s3 * pz_ + s0 * pt_ / c
check("P1 (21): det(-sigma_z k_z + k_t/c) = k_t^2/c^2 - k_z^2  (a DETERMINANT root)",
      zero(Ddiag.det() - (pt_**2 / c**2 - pz_**2)))
check("P1 (21): but its square is NOT proportional to identity (not a Clifford root)",
      not mzero(Ddiag**2 - (pt_**2 / c**2 - pz_**2) * s0)
      and not mzero(Ddiag**2 + (pt_**2 / c**2 - pz_**2) * s0))

# (34)/(35) diagonal-block 4x4 choice vs (36)/(37) off-diagonal choice
gbar = blk(-s3, Z2, Z2, s3)
bbar = sp.eye(4)
gz = blk(Z2, -s3, s3, Z2)
b4 = blk(Z2, s0, s0, Z2)
Op_bar = gbar * pz_ + bbar * pt_ / c
Op = gz * pz_ + b4 * pt_ / c
check("P1 (35): diagonal choice squares to k_z^2 + k_t^2/c^2 + cross term (not wave op.)",
      not mzero(Op_bar**2 - (pt_**2 / c**2 - pz_**2) * sp.eye(4)))
check("P1 (37): gamma_z^2 = -1, beta_4^2 = +1, {gamma_z, beta_4} = 0  (Cl(1,1))",
      mzero(gz**2 + sp.eye(4)) and mzero(b4**2 - sp.eye(4)) and mzero(acomm(gz, b4)))
check("P1 (36): (gamma_z k_z + beta_4 k_t/c)^2 = (k_t^2/c^2 - k_z^2) * 1  -> 1+1 massless Dirac",
      mzero(Op**2 - (pt_**2 / c**2 - pz_**2) * sp.eye(4)))

# (55): explicit 4x4 on (S-n, S+n, S+p, S-p) equals block form [[0, -s3 dz + dt/c],[s3 dz + dt/c, 0]]
Dz, Dt = sp.symbols('Dz Dt')
M55_explicit = sp.Matrix([
    [0, 0, -Dz + Dt / c, 0],
    [0, 0, 0, Dz + Dt / c],
    [Dz + Dt / c, 0, 0, 0],
    [0, -Dz + Dt / c, 0, 0]])
M55_block = blk(Z2, -s3 * Dz + s0 * Dt / c, s3 * Dz + s0 * Dt / c, Z2)
check("P1 (55): explicit 4x4 matches the stated block form (with 1/c restored in row 4)",
      mzero(M55_explicit - M55_block))

# ---------------------------------------------------------------- [P1] 3+1
print("\n=== [P1] Problem of Identity, 3+1 (Sec. 3) ===")
A1 = blk(Z2, s1, -s1, Z2)
B1 = blk(Z2, s2, -s2, Z2)
C1 = blk(Z2, s3, -s3, Z2)
D1 = blk(s0, Z2, Z2, -s0)
check("P1 Sec.3: printed 4x4 A equals [[0,s1],[-s1,0]]",
      A1 == sp.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]]))
check("P1 Sec.3: printed 4x4 B equals [[0,s2],[-s2,0]]",
      B1 == sp.Matrix([[0, 0, 0, -I], [0, 0, I, 0], [0, I, 0, 0], [-I, 0, 0, 0]]))
check("P1 Sec.3 ERROR: A^2 = B^2 = C^2 = -1 (paper claims +1)",
      mzero(A1**2 + sp.eye(4)) and mzero(B1**2 + sp.eye(4)) and mzero(C1**2 + sp.eye(4)))
M1 = A1 * px + B1 * py + C1 * pz + (I / c) * D1 * pt
check("P1 Sec.3 ERROR: with these matrices the (i/c)D form squares to -(p^2 + p_t^2/c^2): not the eikonal",
      mzero(M1**2 + (px**2 + py**2 + pz**2 + pt**2 / c**2) * sp.eye(4)))
M1fix = A1 * px + B1 * py + C1 * pz + D1 * pt / c
check("P1 Sec.3 FIX: drop the i:  (A px + B py + C pz + D pt/c)^2 = (pt^2/c^2 - p^2) * 1",
      mzero(M1fix**2 - (pt**2 / c**2 - px**2 - py**2 - pz**2) * sp.eye(4)))
# eq (65): the 4-component equation is two 2-spinor equations, not their sum
SL = sp.Matrix(sp.symbols('L1 L2'))
SR = sp.Matrix(sp.symbols('R1 R2'))
v = sp.Matrix.vstack(SL, SR)
top = (A1 * v)[0:2, 0]
bot = (A1 * v)[2:4, 0]
check("P1 (65): A acting on (S^L,S^R) gives rows sigma1 S^R and -sigma1 S^L separately",
      mzero(top - s1 * SR) and mzero(bot + s1 * SL))

# ---------------------------------------------------------------- [P2]
print("\n=== [P2] On the square root of eikonal equation ===")
A = blk(Z2, s1, s1, Z2)
B = blk(Z2, s2, s2, Z2)
C = blk(Z2, s3, s3, Z2)
D = blk(s0, Z2, Z2, -s0)
check("P2: printed A,B,C (4x4) agree with [[0,s_k],[s_k,0]]",
      A == sp.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]) and
      B == sp.Matrix([[0, 0, 0, -I], [0, 0, I, 0], [0, -I, 0, 0], [I, 0, 0, 0]]) and
      C == sp.Matrix([[0, 0, 1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, -1, 0, 0]]))
G = [A, B, C, D]
ok = all(mzero(Gi**2 - sp.eye(4)) for Gi in G) and \
    all(mzero(acomm(G[i], G[j])) for i in range(4) for j in range(i + 1, 4))
check("P2: A,B,C,D = alpha_1,alpha_2,alpha_3,beta (Dirac rep.): square to 1, anticommute", ok)
M = A * px + B * py + C * pz + (I / c) * D * pt
Q = px**2 + py**2 + pz**2 - pt**2 / c**2
check("P2 (34): M^2 = (p^2 - p_t^2/c^2) * 1", mzero(M**2 - Q * sp.eye(4)))
check("P2 (33) ERROR: det M = (p^2 - p_t^2/c^2)^2 (squared, not first power)",
      zero(M.det() - Q**2))
# 2x2 Cartan statements (19), (29)
r2 = s1 * x + s2 * y + s3 * z
check("P2 (19): det(sigma.x) = -(x^2+y^2+z^2)", zero(r2.det() + x**2 + y**2 + z**2))
check("P2 (29): (sigma.x)^2 = (x^2+y^2+z^2) 1", mzero(r2**2 - (x**2 + y**2 + z**2) * s0))
# scalar S: A Sx + B Sy + C Sz + (i/c) D St = 0 forces grad S = 0
a1, a2, a3, a4 = sp.symbols('a1:5')
eqs = list(A * a1 + B * a2 + C * a3 + (I / c) * D * a4)
sol = sp.solve(eqs, [a1, a2, a3, a4], dict=True)
check("P2 (31) with SCALAR S forces all derivatives = 0 (matrices lin. independent)",
      sol == [{a1: 0, a2: 0, a3: 0, a4: 0}])

# (36)-(42) components
S1A, S1B, S2A, S2B = [sp.Function(n)(x, y, z, t) for n in ('S1A', 'S1B', 'S2A', 'S2B')]
Psi = sp.Matrix([S1A, S1B, S2A, S2B])


def L_op(P, mass_term=0):
    return (A * P.diff(x) + B * P.diff(y) + C * P.diff(z) + (I / c) * D * P.diff(t)) - mass_term * P


Lpsi = L_op(Psi)
e39 = (I / c) * S1A.diff(t) + S2A.diff(z) + S2B.diff(x) - I * S2B.diff(y)
e40 = (I / c) * S1B.diff(t) + S2A.diff(x) + I * S2A.diff(y) - S2B.diff(z)
e41 = S1A.diff(z) + S1B.diff(x) - I * S1B.diff(y) - (I / c) * S2A.diff(t)
e42 = S1A.diff(x) + I * S1A.diff(y) - S1B.diff(z) - (I / c) * S2B.diff(t)
check("P2 (39)-(42): component equations are correct",
      mzero(Lpsi - sp.Matrix([e39, e40, e41, e42])))
# Decoupling into two Weyl equations: phi = S1 + i S2, chi = S1 - i S2
S1 = sp.Matrix([S1A, S1B])
S2 = sp.Matrix([S2A, S2B])


def sdot(P):
    return s1 * P.diff(x) + s2 * P.diff(y) + s3 * P.diff(z)


E36 = (I / c) * S1.diff(t) + sdot(S2)
E37 = -(I / c) * S2.diff(t) + sdot(S1)
check("P2 (36),(37) are the upper/lower halves of (35)",
      mzero(Lpsi[0:2, 0] - E36) and mzero(Lpsi[2:4, 0] - E37))
phi = S1 + I * S2
chi = S1 - I * S2
weylL = phi.diff(t) / c - sdot(phi)  # sigma-bar^mu d_mu phi
weylR = chi.diff(t) / c + sdot(chi)  # sigma^mu d_mu chi
# express as combinations of E36, E37
check("NEW: phi = S1 + i S2:  (1/c)d_t phi - sigma.grad phi = -i(36) - (37)  (left-handed Weyl)",
      mzero(weylL - (-I * E36 - E37)))
check("NEW: chi = S1 - i S2:  (1/c)d_t chi + sigma.grad chi = -i(36) + (37)  (right-handed Weyl)",
      mzero(weylR - (-I * E36 + E37)))

# Equivalence with the standard Hamiltonian form of the massless Dirac equation
beta = D
alph = [A, B, C]
alphp = [-I * beta * a for a in alph]
ok = all(mzero(ap.H - ap) for ap in alphp) and \
    all(mzero(acomm(alphp[i], alphp[j]) - 2 * sp.eye(4) * (1 if i == j else 0))
        for i in range(3) for j in range(3)) and \
    all(mzero(acomm(ap, beta)) for ap in alphp)
check("NEW: alpha'_k = -i beta alpha_k are hermitian Dirac alphas, anticommuting with beta", ok)
lhs = (-I * beta) * Lpsi
rhs = Psi.diff(t) / c + sum((alphp[k] * Psi.diff(v_)
                             for k, v_ in enumerate((x, y, z))), sp.zeros(4, 1))
check("NEW: (-i beta) x [P2 eq.(31)] == (1/c) d_t Psi + alpha'.grad Psi  (i hbar d_t Psi = c alpha'.p Psi)",
      mzero(lhs - rhs))
# alpha'_k = sigma_2 (x) sigma_k ; Dirac rep alpha_k = sigma_1 (x) sigma_k ; unitary U = diag(1, -i)(x)1
U = blk(s0, Z2, Z2, -I * s0)
check("NEW: U alpha'_k U^dagger = alpha_k(Dirac) and U beta U^dagger = beta, U = diag(1,1,-i,-i)",
      all(mzero(U * alphp[k] * U.H - alph[k]) for k in range(3)) and mzero(U * beta * U.H - beta))
# Massive extension: L Psi = (m c/hbar) Psi  <=>  i hbar d_t Psi = (c alpha'.p + beta m c^2) Psi
kap = m * c / hbar
Lm = L_op(Psi, kap)
dirac_ham = Psi.diff(t) / c + sum((alphp[k] * Psi.diff(v_)
                                   for k, v_ in enumerate((x, y, z))), sp.zeros(4, 1)) \
    + I * kap * beta * Psi
check("NEW: massive version  L Psi = (mc/hbar) Psi  is  i hbar dPsi/dt = (c alpha'.p + beta mc^2) Psi",
      mzero((-I * beta) * Lm - dirac_ham))
# L^2 = Laplacian - d_t^2/c^2  -> Klein-Gordon
Fs = sp.Function('F')(x, y, z, t)
Fv = sp.Matrix([Fs, 0, 0, 0])
L2 = L_op(L_op(Fv))
check("NEW: L^2 = (nabla^2 - d_t^2/c^2) 1  (so L Psi = kappa Psi => Klein-Gordon)",
      mzero(L2 - (Fv.diff(x, 2) + Fv.diff(y, 2) + Fv.diff(z, 2) - Fv.diff(t, 2) / c**2)))
# massive symbol: M u = -i m c u solvable iff relativistic Hamilton-Jacobi
lam = sp.symbols('lam')
check("NEW: det(M + i m c) = (p^2 - p_t^2/c^2 + m^2 c^2)^2  -> relativistic Hamilton-Jacobi",
      zero((M + I * m * c * sp.eye(4)).det() - (Q + m**2 * c**2)**2))

# ---------------------------------------------------------------- [P3]
print("\n=== [P3] handwritten separation of variables ===")
kx, ky, kz, w = sp.symbols('k_x k_y k_z omega', positive=True)
ok = True
for sx in (1, -1):
    for sy in (1, -1):
        for sz_ in (1, -1):
            S = sp.exp(I * (sx * kx * x + sy * ky * y + sz_ * kz * z) - I * w * t)
            e = S.diff(x)**2 + S.diff(y)**2 + S.diff(z)**2 - S.diff(t)**2 / c**2
            e = sp.simplify(e / S**2)  # = -(k^2) + w^2/c^2
            ok &= zero(e - (w**2 / c**2 - kx**2 - ky**2 - kz**2))
check("P3: all 8 sign choices solve the eikonal iff w^2/c^2 = kx^2+ky^2+kz^2", ok)
W = sp.Function('W')(x, y, z, t)
eik = lambda S: S.diff(x)**2 + S.diff(y)**2 + S.diff(z)**2 - S.diff(t)**2 / c**2
check("NEW: eik(e^W) = e^{2W} eik(W): multiplicative separation of S = additive separation of ln S",
      zero(eik(sp.exp(W)) - sp.exp(2 * W) * eik(W)))
Fg = sp.Function('F')
nx, ny, nz = sp.symbols('n_x n_y n_z')
phase = kx * x + ky * y + kz * z - c * sp.sqrt(kx**2 + ky**2 + kz**2) * t
check("NEW: S = F(k.r - c|k| t) solves the eikonal for ANY function F",
      zero(eik(Fg(phase))))
r = sp.sqrt(x**2 + y**2 + z**2)
check("NEW: S = c t - |r| (light cone / spherical wavefront) solves the eikonal",
      zero(eik(c * t - r)))
# superposition of two plane-wave solutions
k1 = sp.symbols('q1:4', real=True)
k2 = sp.symbols('u1:4', real=True)
w1 = c * sp.sqrt(sum(q**2 for q in k1))
w2 = c * sp.sqrt(sum(q**2 for q in k2))
Sa = sp.exp(I * (k1[0] * x + k1[1] * y + k1[2] * z - w1 * t))
Sb = sp.exp(I * (k2[0] * x + k2[1] * y + k2[2] * z - w2 * t))
cross = sp.simplify(eik(Sa + Sb) / (Sa * Sb))
check("NEW: eik(S_a + S_b) = -2 S_a S_b (k1.k2 - w1 w2/c^2)",
      zero(cross + 2 * (sum(p * q for p, q in zip(k1, k2)) - w1 * w2 / c**2)))
# zero iff parallel: check numerically for parallel and non-parallel
par = cross.subs({k1[0]: 1, k1[1]: 2, k1[2]: 2, k2[0]: 3, k2[1]: 6, k2[2]: 6})
npar = cross.subs({k1[0]: 1, k1[1]: 0, k1[2]: 0, k2[0]: 0, k2[1]: 1, k2[2]: 0})
check("NEW: ... vanishes for parallel k1 || k2, not otherwise", zero(par) and not zero(npar))

# ---------------------------------------------------------------- [N] new results
print("\n=== [N] new results ===")
# Rank theorem: quadratic form factors into two linear forms iff rank <= 2
a, b, d, e = sp.symbols('a b d e')
check("N1: a^2 - b^2 factors over Q", len(sp.factor_list(a**2 - b**2)[1]) == 2)
check("N1: a^2 - b^2 - d^2 irreducible over C (1+1 massive / 2+1 massless)",
      len(sp.factor_list(a**2 - b**2 - d**2, extension=I)[1]) == 1)
check("N1: a^2 - b^2 - d^2 - e^2 irreducible over C (3+1 massless)",
      len(sp.factor_list(a**2 - b**2 - d**2 - e**2, extension=I)[1]) == 1)
check("N1: a^2 - b^2 - m^2 (m const) irreducible over C",
      len(sp.factor_list(a**2 - b**2 - m**2, extension=I)[1]) == 1)
# 1+1 massive: 2x2 determinant root
M11 = sp.Matrix([[a + b, m], [m, a - b]])
check("N2: 1+1 massive: det [[p0+p1, m],[m, p0-p1]] = p0^2 - p1^2 - m^2 (2 components suffice)",
      zero(M11.det() - (a**2 - b**2 - m**2)))
# 1+1 massive Clifford root with 2x2: sigma_z a + i sigma_x b + i sigma_y m
Mc = s3 * a + I * s1 * b + I * s2 * m
check("N2: 1+1 massive Clifford root: (s3 p0 + i s1 p1 + i s2 m)^2 = (p0^2 - p1^2 - m^2) 1",
      mzero(Mc**2 - (a**2 - b**2 - m**2) * s0))
# 3+1 massless determinant root (Weyl): det(p0 + sigma.p) = p0^2 - p^2
P = p0 * s0 + s1 * px + s2 * py + s3 * pz
Pbar = p0 * s0 - s1 * px - s2 * py - s3 * pz
check("N3: det(p0 + sigma.p) = p0^2 - |p|^2 (Cartan/Weyl determinant root)",
      zero(P.det() - (p0**2 - px**2 - py**2 - pz**2)))
check("N3: (p0 - sigma.p)(p0 + sigma.p) = (p0^2 - |p|^2) 1",
      mzero(Pbar * P - (p0**2 - px**2 - py**2 - pz**2) * s0))
# Null gradient = square of a spinor
E_, th, ph = sp.symbols('E theta phi', positive=True)
pvec = E_ * sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
Pn = E_ * s0 + s1 * pvec[0] + s2 * pvec[1] + s3 * pvec[2]
lam_ = sp.sqrt(2 * E_) * sp.Matrix([sp.cos(th / 2), sp.exp(I * ph) * sp.sin(th / 2)])
check("N4: null p:  p0 + sigma.p = lambda lambda^dagger  (gradient of eikonal is a spinor squared)",
      mzero((Pn - lam_ * lam_.H).applyfunc(lambda q: sp.simplify(q.rewrite(sp.exp)))))
Pnbar = E_ * s0 - (s1 * pvec[0] + s2 * pvec[1] + s3 * pvec[2])
check("N4: (p0 - sigma.p) lambda = 0  (Weyl equation in momentum space)",
      nzero(Pnbar * lam_, [E_, th, ph]))
# current of the spinor is along the ray: lambda^dag sigma^mu lambda = 2 p^mu
cur = [sp.simplify((lam_.H * s * lam_)[0]) for s in (s0, s1, s2, s3)]
check("N4: lambda^dag (1, sigma) lambda = 2 (p0, p): the conserved current points along the null ray",
      zero(cur[0] - 2 * E_) and all(zero(sp.simplify(cur[k + 1] - 2 * pvec[k])) for k in range(3)))
# plane wave Psi = lambda e^{i S}, S = p.r - c p0 t solves sigma^mu d_mu Psi = 0
S_pw = pvec[0] * x + pvec[1] * y + pvec[2] * z - c * E_ * t
Psi_pw = lam_ * sp.exp(I * S_pw)
weyl_pw = Psi_pw.diff(t) / c + s1 * Psi_pw.diff(x) + s2 * Psi_pw.diff(y) + s3 * Psi_pw.diff(z)
check("N4: Psi = lambda exp(iS) solves (1/c)d_t Psi + sigma.grad Psi = 0 when S solves the eikonal",
      nzero(weyl_pw, [E_, th, ph, x, y, z, t, c]))
# 3+1 massive cannot be a 2x2 determinant (rank argument): det on M_2 has rank 4 < 5
ent = sp.symbols('m11 m12 m21 m22')
detform = ent[0] * ent[3] - ent[1] * ent[2]
H = sp.hessian(detform, ent)
check("N5: det on 2x2 matrices is a quadratic form of rank 4 (< 5 needed for massive 3+1)",
      H.rank() == 4)
# Dirac (Weyl rep.): det( [[ -m, p.sigma],[p.sigmabar, -m]] ) = (p^2 - m^2)^2
Dm = blk(-m * s0, P, Pbar, -m * s0)
check("N5: 3+1 massive: 4x4 Weyl-rep. Dirac symbol has det = (p0^2 - |p|^2 - m^2)^2",
      zero(Dm.det() - (p0**2 - px**2 - py**2 - pz**2 - m**2)**2))

# Geometric optics: Psi = a(x) exp(iS/eps) with S = |r| - c t (outgoing spherical wave).
# (1/c d_t + sigma.grad)(a e^{iS/eps}) = e^{iS/eps} [ (i/eps)(d_tS/c + sigma.grad S) a + sigma.grad a ]
thx = sp.acos(z / r)
phx = sp.atan2(y, x)
lamx = sp.Matrix([sp.cos(thx / 2), sp.exp(I * phx) * sp.sin(thx / 2)])
Sphase = r - c * t
symb = (Sphase.diff(t) / c) * s0 + s1 * Sphase.diff(x) + s2 * Sphase.diff(y) + s3 * Sphase.diff(z)
pts = [{x: sp.Rational(3, 10), y: sp.Rational(-7, 10), z: sp.Rational(1, 2)},
       {x: sp.Rational(-11, 10), y: sp.Rational(2, 5), z: sp.Rational(-3, 10)}]


def numval(expr, pt):
    return complex(sp.N(expr.subs(pt)))


check("N6: O(1/eps): (d_tS/c + sigma.grad S) lambda(rhat) = 0  <=> S obeys the eikonal",
      all(abs(numval(q, pt)) < 1e-12 for q in symb * lamx for pt in pts))


def transport(n):
    a = r**n * lamx
    o0 = s1 * a.diff(x) + s2 * a.diff(y) + s3 * a.diff(z)
    return (lamx.H * o0)[0]


check("N6: transport law lambda^dag sigma.grad(f lambda) = 0 holds for f = 1/r (intensity ~ 1/r^2)",
      all(abs(numval(transport(-1), pt)) < 1e-12 for pt in pts))
check("N6: ... and fails for f = 1 (non-trivial transport law)",
      all(abs(numval(transport(0), pt)) > 1e-6 for pt in pts))

# Maxwell (Riemann-Silberstein) comparison: spin-1 matrices
Sx = sp.Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]])
Sy = sp.Matrix([[0, 0, I], [0, 0, 0], [-I, 0, 0]])
Sz_ = sp.Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]])
Sk = Sx * px + Sy * py + Sz_ * pz
pp = px**2 + py**2 + pz**2
check("N7: Maxwell: det(omega - S.p) = omega (omega^2 - |p|^2): light cone + omega=0 (removed by div F = 0)",
      zero((p0 * sp.eye(3) - Sk).det() - p0 * (p0**2 - pp)))
check("N7: spin-1: (S.p)^3 = |p|^2 (S.p) -- cubic, not Clifford (non-uniqueness of the 'root')",
      mzero(Sk**3 - pp * Sk))
Fv3 = sp.Matrix([sp.Function(n)(x, y, z, t) for n in ('F1', 'F2', 'F3')])
curl = sp.Matrix([Fv3[2].diff(y) - Fv3[1].diff(z),
                  Fv3[0].diff(z) - Fv3[2].diff(x),
                  Fv3[1].diff(x) - Fv3[0].diff(y)])
SpF = -I * (Sx * Fv3.diff(x) + Sy * Fv3.diff(y) + Sz_ * Fv3.diff(z))
check("N7: (S.p) F = curl F with p = -i grad  (i dF/dt = c curl F is Maxwell's 'Dirac form')",
      mzero(SpF - curl))
eps = sp.symbols("epsilon", positive=True)
# Klein-Gordon/wave equation: WKB gives the eikonal at leading order
aW = sp.Function('a')(x, y, z, t)
Sx_ = sp.Function('S')(x, y, z, t)
u = aW * sp.exp(I * Sx_ / eps)
box = (u.diff(x, 2) + u.diff(y, 2) + u.diff(z, 2) - u.diff(t, 2) / c**2) * sp.exp(-I * Sx_ / eps)
box = sp.expand(sp.simplify(box))
check("N8: wave equation, WKB: coefficient of 1/eps^2 is -a * eik(S) (the 'first' -> 'second' eikonal)",
      zero(box.coeff(eps, -2) + aW * eik(Sx_)))

# ---------------------------------------------------------------- matrix factorizations
print("\n=== [N9] matrix factorizations (Eisenbud) ===")
kz_, kt_ = sp.symbols('k_z k_t')
M1 = -s3 * kz_ + s0 * kt_ / c     # B_up   of Problem-of-Identity eq.(21)
M2 = s3 * kz_ + s0 * kt_ / c      # B_down of eq.(26)
Q11 = kt_**2 / c**2 - kz_**2
check("N9: P1 (21)x(26): (-s3 kz + kt/c)(s3 kz + kt/c) = (kt^2/c^2 - kz^2) 1 : a 2x2 matrix factorization",
      mzero(M1 * M2 - Q11 * s0) and mzero(M2 * M1 - Q11 * s0))
blk11 = blk(Z2, M1, M2, Z2)
check("N9: P1 (36): the off-diagonal block [[0,M1],[M2,0]] is the Clifford root built from it",
      mzero(blk11**2 - Q11 * sp.eye(4)) and mzero(blk11 - (gz * kz_ + b4 * kt_ / c)))
gW = blk(Z2, P, Pbar, Z2)
Q31 = p0**2 - px**2 - py**2 - pz**2
check("N9: 3+1: [[0, p0+s.p],[p0-s.p, 0]]^2 = (p0^2-|p|^2) 1  (Dirac gamma.p in the Weyl rep.)",
      mzero(gW**2 - Q31 * sp.eye(4)))
DmP = blk(m * s0, P, Pbar, m * s0)
check("N9: 3+1 massive: (gamma.p - m)(gamma.p + m) = (p^2 - m^2) 1 with 4x4 blocks",
      mzero(Dm * DmP - (Q31 - m**2) * sp.eye(4)))
Mm1 = sp.Matrix([[a + b, m], [m, a - b]])
Mm2 = sp.Matrix([[a - b, -m], [-m, a + b]])
check("N9: 1+1 massive: 2x2 factorization [[p0+p1,m],[m,p0-p1]] [[p0-p1,-m],[-m,p0+p1]] = (p0^2-p1^2-m^2) 1",
      mzero(Mm1 * Mm2 - (a**2 - b**2 - m**2) * s0))

print("\n%d / %d checks passed" % (sum(ok for _, ok in results), len(results)))
if not all(ok for _, ok in results):
    raise SystemExit(1)
