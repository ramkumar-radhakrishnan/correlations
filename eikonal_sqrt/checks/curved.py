"""
Curved spacetime + external fields: symbolic verification for Sec. 'Curved spacetime' of the paper.

  C1  Clifford root of the curved Hamilton-Jacobi form via a tetrad
  C2  Spin connection: covariant constancy of gamma^mu, bar-antihermiticity,
      and UNIQUENESS up to a multiple of the identity (Weyl / Fock-Ivanenko 1929)
  C3  Current conservation  <=>  zero-order couplings Y are bar-self-adjoint
      (16 real fields: S, P, V_a, A_a, T_ab)
  C4  Leading-order (eikonal) criterion: which couplings keep det = (HJ form)^2
  C5  Gordon-type identity: leading WKB current is along pi^mu
  C6  Exact checks in FRW (conformal massless solution; massive HJ)

Signature (+,-,-,-).  bar(M) = gamma^0 M^dagger gamma^0.
Run:  python3 curved.py
"""
import itertools
import sympy as sp

I = sp.I
results = []


def check(label, cond):
    ok = bool(cond)
    results.append((label, ok))
    print(("PASS " if ok else "FAIL ") + label)


def mzero(M):
    return sp.simplify(M) == sp.zeros(*M.shape)


# ---------- flat Dirac matrices
s0 = sp.eye(2)
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
Z2 = sp.zeros(2)


def blk(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


g0 = blk(s0, Z2, Z2, -s0)
gam = [g0] + [blk(Z2, s, -s, Z2) for s in sig]        # gamma^a (upper index)
eta = sp.diag(1, -1, -1, -1)
gam_low = [eta[a, a] * gam[a] for a in range(4)]      # gamma_a
g5 = I * gam[0] * gam[1] * gam[2] * gam[3]
E4 = sp.eye(4)


def bar(M):
    return g0 * M.H * g0


def sigma(a, b):  # sigma^{ab} = (i/2)[gamma^a, gamma^b]
    return I / 2 * (gam[a] * gam[b] - gam[b] * gam[a])


check("flat: {gamma^a,gamma^b} = 2 eta^ab",
      all(mzero(gam[a] * gam[b] + gam[b] * gam[a] - 2 * eta[a, b] * E4)
          for a in range(4) for b in range(4)))

# ---------- generic machinery for a diagonal or general tetrad
def christoffel(g, X):
    gi = g.inv()
    n = len(X)
    return [[[sp.simplify(sum(gi[l, s] * (sp.diff(g[s, m], X[n_]) + sp.diff(g[s, n_], X[m])
                                          - sp.diff(g[m, n_], X[s])) for s in range(n)) / 2)
              for n_ in range(n)] for m in range(n)] for l in range(n)]   # Gam[l][m][n]


def curved_gammas(e_up):
    """e_up[a][mu] = e_a^mu ;  gamma^mu = e_a^mu gamma^a"""
    return [sp.simplify(sum((e_up[a][mu] * gam[a] for a in range(4)), sp.zeros(4))) for mu in range(4)]


def spin_connection(e_up, g, X, Gam):
    """Gamma_mu = (1/8) omega_mu^{ab} [gamma_a, gamma_b],
       omega_mu^a_b = e^a_nu (d_mu e_b^nu + Gam^nu_{mu lam} e_b^lam)"""
    E = sp.Matrix(4, 4, lambda a, mu: e_up[a][mu])
    e_dn = (E.inv()).T          # e_dn[a, nu] = e^a_nu  (inverse tetrad)
    out = []
    for mu in range(4):
        G = sp.zeros(4)
        for a in range(4):
            for b in range(4):
                om = sum(e_dn[a, nu] * (sp.diff(e_up[b][nu], X[mu])
                                        + sum(Gam[nu][mu][l] * e_up[b][l] for l in range(4)))
                         for nu in range(4))          # omega_mu^a_b
                om_up = om * eta[b, b]                # omega_mu^{ab}
                G += sp.Rational(1, 8) * om_up * (gam_low[a] * gam_low[b] - gam_low[b] * gam_low[a])
        out.append(sp.simplify(G))
    return out


def nabla_gamma(gm, Gs, Gam, X):
    """d_mu gamma^nu + Gam^nu_{mu lam} gamma^lam + [Gamma_mu, gamma^nu]"""
    return [[sp.simplify(sp.diff(gm[nu], X[mu]) + sum((Gam[nu][mu][l] * gm[l] for l in range(4)), sp.zeros(4))
                         + Gs[mu] * gm[nu] - gm[nu] * Gs[mu]) for nu in range(4)] for mu in range(4)]


# ================================================================ Schwarzschild
print("\n=== Schwarzschild ===")
t, r, th, ph = sp.symbols('t r theta phi', positive=True)
M = sp.symbols('M', positive=True)
X = [t, r, th, ph]
f = 1 - 2 * M / r
g = sp.diag(f, -1 / f, -r**2, -r**2 * sp.sin(th)**2)
e_up = [[1 / sp.sqrt(f), 0, 0, 0], [0, sp.sqrt(f), 0, 0], [0, 0, 1 / r, 0], [0, 0, 0, 1 / (r * sp.sin(th))]]
Gam = christoffel(g, X)
gm = curved_gammas(e_up)
gi = g.inv()
check("C1 Schw: {gamma^mu, gamma^nu} = 2 g^{mu nu}",
      all(mzero(gm[m] * gm[n] + gm[n] * gm[m] - 2 * gi[m, n] * E4) for m in range(4) for n in range(4)))
pi = sp.symbols('pi0:4')
Mpi = sum((gm[m] * pi[m] for m in range(4)), sp.zeros(4))
HJ = sum(gi[m, n] * pi[m] * pi[n] for m in range(4) for n in range(4))
mm = sp.symbols('m', positive=True)
check("C1 Schw: (gamma^mu pi_mu)^2 = g^{mu nu} pi_mu pi_nu  (Clifford root of curved HJ form)",
      mzero(Mpi**2 - HJ * E4))
# determinant with the tetrad entries as free symbols (fast; holds for any diagonal tetrad)
ee = sp.symbols('e0:4', positive=True)
Mpi_s = sum((gam[A] * ee[A] * pi[A] for A in range(4)), sp.zeros(4))
HJ_s = sum(eta[A, A] * ee[A]**2 * pi[A]**2 for A in range(4))
check("C1: det(gamma^mu pi_mu + m) = (g^{mu nu} pi pi - m^2)^2 for any diagonal tetrad",
      sp.expand((Mpi_s + mm * E4).det(method='berkowitz') - (HJ_s - mm**2)**2) == 0)

Gs = spin_connection(e_up, g, X, Gam)
NG = nabla_gamma(gm, Gs, Gam, X)
check("C2 Schw: nabla_mu gamma^nu = 0 with the Fock-Ivanenko spin connection",
      all(mzero(NG[m][n]) for m in range(4) for n in range(4)))
# complex conjugation needs r > 2M (real sqrt(f)): evaluate these at sample points outside the horizon
outside = [{t: 0, r: 3, th: sp.Rational(9, 10), ph: sp.Rational(1, 3), M: 1},
           {t: 1, r: sp.Rational(17, 2), th: sp.Rational(2, 5), ph: 2, M: sp.Rational(3, 2)}]


def nmax(Mx, p_):
    return max(abs(complex(sp.N(q.subs(p_)))) for q in Mx)


check("C2 Schw: bar(Gamma_mu) = -Gamma_mu (Lorentz generator), r > 2M",
      all(nmax(bar(G.subs(p_)) + G.subs(p_), {}) < 1e-12 for G in Gs for p_ in outside))
sqrtg = sp.sqrt(-g.det())
divg = sum((sp.diff(sqrtg * gm[m], X[m]) for m in range(4)), sp.zeros(4)) / sqrtg
check("C2 Schw: gamma^mu Gamma_mu + bar(Gamma_mu) gamma^mu = (1/sqrt g) d_mu (sqrt g gamma^mu)  "
      "[=> nabla_mu (psibar gamma^mu psi) = 2 Re psibar gamma^mu D_mu psi]",
      all(nmax(sum((gm[m].subs(p_) * Gs[m].subs(p_) + bar(Gs[m].subs(p_)) * gm[m].subs(p_)
                    for m in range(4)), sp.zeros(4)) - divg.subs(p_), {}) < 1e-12 for p_ in outside))

# Uniqueness: solve nabla gamma = 0 for unknown Gamma_mu at a numerical point
pt = {t: 0, r: 3, th: sp.Rational(9, 10), ph: sp.Rational(1, 3), M: 1}
unk = [sp.Matrix(4, 4, lambda i, j: sp.Symbol(f'G{mu}_{i}{j}')) for mu in range(4)]
eqs = []
for mu in range(4):
    for nu in range(4):
        expr = sp.diff(gm[nu], X[mu]) + sum((Gam[nu][mu][l] * gm[l] for l in range(4)), sp.zeros(4))
        expr = expr.subs(pt)
        gnu = gm[nu].subs(pt)
        eqs += list(sp.N(expr) + unk[mu] * gnu - gnu * unk[mu])
allunk = [x for U in unk for x in U]
A_, b_ = sp.linear_eq_to_matrix(eqs, allunk)
import numpy as np
Anp = np.array(A_.evalf(), dtype=complex)
sv = np.linalg.svd(Anp, compute_uv=False)
rankA = int((sv > 1e-9 * sv[0]).sum())
# the Fock-Ivanenko connection solves the inhomogeneous system
Gs_pt = [G.subs(pt) for G in Gs]
solvec = np.array([complex(sp.N(x)) for G in Gs_pt for x in G])
bnp = np.array(b_.evalf(), dtype=complex).ravel()
check("C2 Schw: Fock-Ivanenko Gamma_mu solves the linear system at a sample point",
      np.abs(Anp @ solvec - bnp).max() < 1e-9)
check("C2 Schw: solution space of nabla gamma = 0 for Gamma_mu has dimension 4 "
      "(= Fock-Ivanenko + c_mu * 1: the U(1) gauge potential; Weyl 1929)",
      len(allunk) - rankA == 4)
# and the identity directions are indeed in the kernel
check("C2: Gamma_mu -> Gamma_mu + c_mu * 1 leaves nabla gamma = 0 invariant (commutes with all gamma)",
      all(mzero(E4 * gm[n] - gm[n] * E4) for n in range(4)))

# ================================================================ C3 couplings
print("\n=== C3: current conservation <=> Y bar-self-adjoint ===")
# basis of 4x4 matrices and the bar-self-adjoint real subspace
basis = {'1': E4, 'i g5': I * g5}
for a in range(4):
    basis[f'g^{a}'] = gam[a]
    basis[f'g^{a} g5'] = gam[a] * g5
for a, b in itertools.combinations(range(4), 2):
    basis[f'sigma^{a}{b}'] = sigma(a, b)
check("C3: S,P,V,A,T basis (1, i g5, g^a, g^a g5, sigma^ab) has 16 elements, all bar-self-adjoint",
      len(basis) == 16 and all(mzero(bar(B) - B) for B in basis.values()))
vecs = sp.Matrix([[*B] for B in basis.values()])
check("C3: ... and they are linearly independent (real span = all bar-self-adjoint matrices)",
      vecs.rank() == 16)
# divergence of current for D psi = (i gamma.nabla - m + Y) psi = 0 : nabla j = i psibar (Y - bar Y) psi
# (pointwise algebra, using gamma.nabla psi = -i (m - Y) psi and its bar)
Ys = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f'y{i}{j}'))
psi = sp.Matrix(sp.symbols('q0:4'))
psib = (psi.H * g0)
gn_psi = -I * (mm * E4 - Ys) * psi           # gamma^mu nabla_mu psi on shell
gn_psib = (gn_psi.H * g0)                     # nabla_mu psibar gamma^mu
div = (psib * gn_psi + gn_psib * psi)[0]
check("C3: on shell, nabla_mu(psibar gamma^mu psi) = i psibar (Y - bar Y) psi",
      sp.simplify(sp.expand(div - (I * psib * (Ys - bar(Ys)) * psi)[0])) == 0)

# ================================================================ C4 leading-order criterion
print("\n=== C4: leading-order (eikonal) criterion ===")
p = sp.symbols('p0:4', real=True)   # contravariant components p^a
pslash = sum((gam[a] * eta[a, a] * p[a] for a in range(4)), sp.zeros(4))   # gamma^a p_a = gamma^a eta_ab p^b
p2 = sum(eta[a, a] * p[a]**2 for a in range(4))


def is_perfect_square(P, gens):
    _, facs = sp.factor_list(sp.expand(P), *gens, extension=I)
    return all(mult % 2 == 0 for _, mult in facs)


sS, sP = sp.symbols('s_S s_P', real=True)
V = sp.symbols('V0:4', real=True)
Ax = sp.symbols('b0:4', real=True)
Pdet = lambda Y: sp.expand((pslash + mm * E4 + Y).det())
Vsl = sum((gam[a] * eta[a, a] * V[a] for a in range(4)), sp.zeros(4))
pV2 = sum(eta[a, a] * (p[a] + V[a])**2 for a in range(4))
check("C4: vector V (minimal coupling, V = -eA): det = ((p+V)^2 - m^2)^2  -> HJ with p -> p - eA",
      sp.simplify(Pdet(Vsl) - (pV2 - mm**2)**2) == 0)
check("C4: scalar S: det = (p^2 - (m+S)^2)^2  -> HJ with mass m+S",
      sp.simplify(Pdet(sS * E4) - (p2 - (mm + sS)**2)**2) == 0)
check("C4: pseudoscalar P: det = (p^2 - m^2 - P^2)^2  -> HJ with mass sqrt(m^2+P^2)",
      sp.simplify(Pdet(I * sS * g5) - (p2 - mm**2 - sS**2)**2) == 0)
Asl = sum((gam[a] * g5 * eta[a, a] * Ax[a] for a in range(4)), sp.zeros(4))
PA = Pdet(Asl)
b2 = sum(eta[a, a] * Ax[a]**2 for a in range(4))
bp = sum(eta[a, a] * Ax[a] * p[a] for a in range(4))
check("C4: axial A: det = (p^2 - m^2 - b^2)^2 - 4[(b.p)^2 - b^2 p^2]  (birefringent, cf. Kostelecky-Lehnert)",
      sp.simplify(PA - ((p2 - mm**2 - b2)**2 - 4 * (bp**2 - b2 * p2))) == 0)
PA_num = PA.subs({Ax[0]: 0, Ax[1]: 0, Ax[2]: 0, Ax[3]: sp.Rational(1, 2), mm: 1})
check("C4: axial A: det is NOT a perfect square (two spin-split characteristic surfaces)",
      not is_perfect_square(PA_num, p))
Tsl = sp.Rational(1, 2) * sigma(0, 3)   # 'electric' tensor background
PT = Pdet(Tsl).subs(mm, 1)
check("C4: tensor T (e.g. Pauli term) at leading order: det is NOT a perfect square",
      not is_perfect_square(PT, p))
Tsl2 = sp.Rational(1, 2) * sigma(1, 2)
check("C4: tensor T (magnetic-type sigma^12) at leading order: det is NOT a perfect square",
      not is_perfect_square(Pdet(Tsl2).subs(mm, 1), p))

import random
random.seed(7)
Trand = sum((sp.Rational(random.randint(-5, 5), 4) * sigma(a_, b_)
             for a_, b_ in itertools.combinations(range(4), 2)), sp.zeros(4))
check("C4: tensor T (random sigma^ab background) at leading order: det is NOT a perfect square",
      not is_perfect_square(Pdet(Trand).subs(mm, 1), p))
cr, ci = sp.symbols('c_r c_i', real=True)
cc = cr + I * ci
check("C3: Gamma -> Gamma + c_mu 1 changes nabla_mu j^mu by 2 Re(c_mu) j^mu: conservation forces c = i e A "
      "(U(1) phase, not Weyl's 1918 scale factor)",
      all(mzero(G_ * (cc * E4) + bar(cc * E4) * G_ - 2 * cr * G_) for G_ in gam))

# ================================================================ C5 Gordon identity
print("\n=== C5: leading current along pi ===")
# massive: pick on-shell pi, kernel of (gamma.pi + m)
pin = {p[0]: sp.Rational(13, 5), p[1]: sp.Rational(1, 2), p[2]: -sp.Rational(3, 5), p[3]: 2}
mval = sp.sqrt((pin[p[0]]**2 - pin[p[1]]**2 - pin[p[2]]**2 - pin[p[3]]**2))
K = (pslash + mval * E4).subs(pin)
ker = K.nullspace()
ok = len(ker) == 2
for v in ker:
    for w in ker:
        vbar = v.H * g0
        jj = [complex(sp.N((vbar * gam[a] * w)[0])) for a in range(4)]
        s_ = complex(sp.N((vbar * w)[0]))
        # p[a] are contravariant components p^a (pslash = gamma^a eta_ab p^b)
        ok &= all(abs(jj[a] + float(pin[p[a]] / mval) * s_) < 1e-12 for a in range(4))
check("C5: (gamma.pi + m) a = 0  =>  abar gamma^mu a = -(pi^mu/m) abar a  (current along the ray, any spin state)",
      ok)

# ================================================================ C6 FRW
print("\n=== C6: FRW exact checks ===")
eta_c, x, y, z = sp.symbols('eta x y z', real=True)
a = sp.Function('a', positive=True)(eta_c)
Xf = [eta_c, x, y, z]
gf = sp.diag(a**2, -a**2, -a**2, -a**2)
e_f = [[1 / a if mu == A else 0 for mu in range(4)] for A in range(4)]
Gamf = christoffel(gf, Xf)
gmf = curved_gammas(e_f)
Gsf = spin_connection(e_f, gf, Xf, Gamf)
NGf = nabla_gamma(gmf, Gsf, Gamf, Xf)
check("C6 FRW: nabla gamma = 0", all(mzero(NGf[m][n]) for m in range(4) for n in range(4)))
k = sp.symbols('k', positive=True)
# flat massless plane wave along z: kernel of gamma^a k_a with k_a = (k, 0, 0, -k)  (phase k z - k eta)
kl = [k, 0, 0, -k]
u = (sum((gam[A] * kl[A] for A in range(4)), sp.zeros(4))).nullspace()[0]
chi = u * sp.exp(I * (k * z - k * eta_c))


def dirac(psi_, gms, Gss, X_, m_=0):
    return sum((I * gms[mu] * (psi_.diff(X_[mu]) + Gss[mu] * psi_) for mu in range(4)), sp.zeros(4, 1)) - m_ * psi_


check("C6 FRW: psi = a^{-3/2} chi solves the curved massless Dirac equation (conformal invariance)",
      mzero(dirac(a**sp.Rational(-3, 2) * chi, gmf, Gsf, Xf)))
check("C6 FRW: ... but NOT without the spin connection (non-trivial test of Gamma_mu)",
      not mzero(dirac(a**sp.Rational(-3, 2) * chi, gmf, [sp.zeros(4)] * 4, Xf)))
check("C6 FRW: ... and NOT with amplitude a^{-1} (transport law fixes the a^{-3/2})",
      not mzero(dirac(a**(-1) * chi, gmf, Gsf, Xf)))
psi_f = a**sp.Rational(-3, 2) * chi
jf = [sp.simplify((psi_f.H * g0 * gmf[mu] * psi_f)[0]) for mu in range(4)]
sgf = a**4
divj = sp.simplify(sum(sp.diff(sgf * jf[mu], Xf[mu]) for mu in range(4)) / sgf)
check("C6 FRW: current j^mu = psibar gamma^mu psi is covariantly conserved and null (along the ray)",
      divj == 0 and sp.simplify(sum(gf[m, n] * jf[m] * jf[n] for m in range(4) for n in range(4))) == 0)
# massive HJ in FRW: S = k z - int omega, omega = sqrt(k^2 + m^2 a^2)
w = sp.sqrt(k**2 + mm**2 * a**2)
Sd = [-w, 0, 0, k]   # d_eta S, d_x S, d_y S, d_z S
gfi = gf.inv()
check("C6 FRW: S = k z - int sqrt(k^2 + m^2 a^2) d eta solves g^{mu nu} dS dS = m^2 (massive HJ)",
      sp.simplify(sum(gfi[m, n] * Sd[m] * Sd[n] for m in range(4) for n in range(4)) - mm**2) == 0)

print("\n%d / %d checks passed" % (sum(o for _, o in results), len(results)))
if not all(o for _, o in results):
    raise SystemExit(1)
