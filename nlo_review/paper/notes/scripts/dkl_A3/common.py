# common.py -- shared definitions for the DKL (arXiv:2412.05085, Sec. 4.1) cross-check of A^(3)_rho rho.
# Conventions are those of the paper (jhep_final): matrix elements Eqs. (m1)-(m5) of app_states.tex,
# energies E_g(p) = p^2/(2p^+), states normalised to delta^(3) without 2pi, third-order series Eq. (pt3).
# g = 1 throughout (every two-rho term is proportional to g^3).
#
# "Integrand" f_n(p^+, p) := coefficient of  T = i f^{abc} {rho^b(-p), rho^c(p-k)}  in the one-gluon component
#   psi^a_i(k) of |Psi_0> = ... + \int d^3k psi^a_i(k) |g^a_i(k)> ,  per  d^2p dp^+  (two-rho part, i.e. the
#   anticommutator half of Eq. (decomp)).  psi = A_2/(2pi)^{3/2}  (Eq. Omegavac).
import numpy as np

PI = np.pi


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def E(p, pp):                       # light-cone energy, p transverse 2-vector, pp = p^+
    return dot(p, p) / (2 * pp)


def e(p, pp):                       # <g_i(p)|H_g|0> = e^i(p) rho(-p),  Eq. (m1)
    return p / (4 * PI ** 1.5 * pp ** 1.5)


def Gamma(K, Kp, P, Pp, Q, Qp):
    """Three-gluon vertex bracket of Eq. (m3): <g^c_l(Q) g^b_j(P)|H_ggg|g^a_i(K)> =
    i f^{abc} delta /(8 pi^{3/2} sqrt(K+P+Q+)) * Gamma[i, j, l]."""
    G = np.zeros((2, 2, 2))
    v1 = P - Q + (Qp - Pp) / Kp * K               # * delta_{jl}
    v2 = K + Q - (Kp + Qp) / Pp * P               # * delta_{il}  (index j)
    v3 = (Kp + Pp) / Qp * Q - P - K               # * delta_{ij}  (index l)
    for i in range(2):
        for j in range(2):
            for l in range(2):
                G[i, j, l] = v1[i] * (j == l) + v2[j] * (i == l) + v3[l] * (i == j)
    return G


# ---------------- the diagrams (two-rho parts), our conventions -----------------------------------------
def f_inst(k, kp, p, pp):
    """(i) instantaneous scattering of an emitted gluon (p^+,p) into (k^+,k): + V_inst V_g /(E_k E_p);  LM psi_g^3."""
    return -0.5 * (pp + kp) * e(p, pp) / (2 * (2 * PI) ** 3 * np.sqrt(pp * kp) * (pp - kp) ** 2 * E(k, kp) * E(p, pp))


def f_pair(k, kp, p, pp):
    """(ii) instantaneous pair emission (k, -p), absorption of (p^+,-p): + V_g V_inst /(E_k (E_k+E_p)); LM psi_g^4.
    The transverse label p is minus the momentum of the absorbed gluon (relabelled p -> -p)."""
    return 0.5 * e(p, pp) * (kp - pp) / (2 * (2 * PI) ** 3 * np.sqrt(pp * kp) * (pp + kp) ** 2 * E(k, kp) * (E(k, kp) + E(p, pp)))


def f_split(k, kp, P, Pp):
    """(iii) emission of (P^+,P), splitting P -> k + r, absorption of r = P-k:  - V_g V_ggg V_g /(E_k E_gg E_P);
    LM psi_g^5 (the H_ggg part).  P^+ > k^+."""
    r, rp = P - k, Pp - kp
    G = Gamma(P, Pp, r, rp, k, kp)                # parent P (index m), slot p = r (index j), slot q = k (index i)
    er, eP = e(r, rp), e(P, Pp)
    amp = np.einsum('mji,j,m->i', G, er, eP)
    return -0.5 * amp / (8 * PI ** 1.5 * np.sqrt(Pp * rp * kp) * E(k, kp) * (E(k, kp) + E(r, rp)) * E(P, Pp))


def f_merge(k, kp, p, pp):
    """(iv) emission of (p^+,p) first, then of (k^+-p^+, k-p), merging into k: - V_ggg V_g V_g /(E_k E_gg E_p);
    LM psi_g^6.  p^+ < k^+."""
    w, wp = k - p, kp - pp
    G = Gamma(k, kp, w, wp, p, pp)                # parent k (index i), slot p = w (index j), slot q = p (index m)
    amp = np.einsum('ijm,j,m->i', G, e(w, wp), e(p, pp))
    return -0.5 * amp / (8 * PI ** 1.5 * np.sqrt(kp * wp * pp) * E(k, kp) * (E(p, pp) + E(w, wp)) * E(p, pp))


def D_b(k, kp, p, pp):
    return 1 / (E(k, kp) * (E(k, kp) + E(p, pp)) * E(p, pp))


def f_reord(k, kp, p, pp):
    """(v) two-rho remainder R = -D_b rho^b(p)[rho^a(-k), rho^b(-p)] of the three-H_g diagram in which the
    virtual gluon p is emitted before k (LM psi_g^7 two-rho part; DKL psi^7)."""
    return -0.5 * D_b(k, kp, p, pp) * e(k, kp) * dot(e(p, pp), e(p, pp))


# ---------------- DKL, Eq. (4.5), and Appendix A ---------------------------------------------------------
def braces(k, kp, p, pp):
    kk, pp2, kmp = dot(k, k), dot(p, p), k - p
    d2 = dot(kmp, kmp)
    return ((-(kp + pp) / (kp - pp) ** 2 * d2 + (kk - pp2) / (kp - pp) - 2 * pp2 / pp) * p
            + 2 * (pp2 / pp - dot(p, kmp) / kp) * k)


def dkl_psi3(k, kp, p, pp):
    return (kp + pp) / (kp - pp) ** 2 / pp * p / (dot(k, k) * dot(p, p))


def dkl_psi4(k, kp, p, pp):
    return -(kp - pp) / (kp + pp) ** 2 * kp / pp * p / (dot(k, k) * (kp * dot(p, p) + pp * dot(k, k)))


def dkl_psi5(k, kp, p, pp):          # without theta(p^+ - k^+)
    kmp = k - p
    return 1 / (dot(k, k) * dot(p, p)) * kp / pp / (kp * dot(kmp, kmp) + (pp - kp) * dot(k, k)) * braces(k, kp, p, pp)


def dkl_psi6(k, kp, p, pp):          # without theta(k^+ - p^+)
    kmp = k - p
    return 1 / (dot(k, k) * dot(p, p)) / (pp * dot(kmp, kmp) + (kp - pp) * dot(p, p)) * braces(k, kp, p, pp)


def dkl_psi7(k, kp, p, pp):
    return 2 / dot(k, k) / pp * k / (kp * dot(p, p) + pp * dot(k, k))


# dictionary: f_n = DICT(k^+) * psi^n,  DICT = - g^3 sqrt(k^+) / (32 pi^{9/2})   (derived in the note, Sec. 2)
def DICT(kp):
    return -np.sqrt(kp) / (32 * PI ** 4.5)


# ---------------- our integrated bracket, Eq. (A3tworho) -------------------------------------------------
def bracket(k, kp, p, Lam, Vee):
    kk, pp2, kdp = dot(k, k), dot(p, p), dot(k, p)
    dd = kk - 2 * kdp + pp2
    return (np.log(Lam / kp) * (kk * p - kdp * k) / dd - 2 * k * np.log(Vee / Lam)
            - 2 * k * np.log(kp * pp2 / (Vee * kk + kp * pp2))
            - (pp2 * k + kk * p) / dd * np.log((Vee - kp) / Lam) - k * np.log(Vee / kp)
            + ((2 * pp2 - 2 * kdp + kk) * k + kk * p) / dd * np.log(1 + (Vee / kp - 1) * kk / dd))


def K_ours(k, kp, p, Lam, Vee):
    """coefficient of T per d^2p in psi(k) = A_2^(3)rhorho/(2pi)^{3/2}:  g^3 [bracket]/(32 pi^{9/2} p^2 k^2 sqrt(k^+))"""
    return bracket(k, kp, p, Lam, Vee) / (32 * PI ** 4.5 * dot(p, p) * dot(k, k) * np.sqrt(kp))


def asym(fun, k, *a):
    """antisymmetrised transverse kernel 1/2 [f(p) - f(k-p)]; fun(k, p) -> vector"""
    return lambda p: 0.5 * (fun(k, p, *a) - fun(k, k - p, *a))
