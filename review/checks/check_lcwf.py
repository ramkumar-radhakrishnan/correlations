"""Numerical checks of the single-gluon LCWFs of Sec. 3.2.2 and of the vacuum NLO
one-gluon LCWF (3.30)->(3.31).

Each check evaluates the paper's p+-form and xi-form integrands at random
kinematics (p+ = xi k+, dp+ = k+ dxi) and compares them component by component.
All common factors (i g^2 f^{abc} rho^c(k-p)) are stripped.
Run:  python3 check_lcwf.py
"""
import numpy as np
from scipy import integrate
import mpmath as mp

rng = np.random.default_rng(1)
d = np.eye(2)


def T(xi, i, j, l, m):
    """delta_il delta_jm - (1/xi) delta_jl delta_im - 1/(1-xi) delta_ij delta_lm"""
    return d[i, l] * d[j, m] - d[j, l] * d[i, m] / xi - d[i, j] * d[l, m] / (1 - xi)


def eq347(kp, xi, k, p, i, j):
    """(3.47) integrand times dp+/dxi = k+, prefactor 1/(8 pi^3) kept."""
    pp = xi * kp
    pk = p - k
    pre = 1 / (8 * np.pi**3) / (np.sqrt(pp * (pp - kp) * kp) * (pp - kp) ** 1.5)
    den = (k @ k / kp - p @ p / pp) * ((k - p) @ (k - p) / (kp - pp))
    tot = 0.0
    for l in range(2):
        br = ((2 * k[j] - p[j] + (pp - 2 * kp) / pp * p[j]) * d[i, l]
              + (2 * p[i] - k[i] - (2 * pp - kp) / kp * k[i]) * d[j, l]
              + ((pp + kp) / (pp - kp) * pk[l] - k[l] - p[l]) * d[i, j])
        tot += pk[l] * br
    return kp * pre * tot / den


def eq348(kp, xi, k, p, i, j):
    s = 0.0
    for l in range(2):
        for m in range(2):
            s += (p - k)[m] * (p - xi * k)[l] * T(xi, i, j, l, m)
    return -1 / (4 * np.pi**3) * np.sqrt(xi) / (1 - xi) * s / ((p - k) @ (p - k) * (p @ p - xi * k @ k))


def eq351(kp, xi, k, p, i, j):
    pp = xi * kp
    km = k - p
    pre = 1 / (8 * np.pi**3) / (np.sqrt(kp * (kp - pp) * pp) * (kp - pp) ** 1.5)
    den = (k @ k / kp - km @ km / (kp - pp) - p @ p / pp) * (k @ k / kp - p @ p / pp)
    tot = 0.0
    for l in range(2):
        br = ((2 * p[i] - k[i] + (kp - 2 * pp) / kp * k[i]) * d[j, l]
              + (2 * k[j] - p[j] - (2 * kp - pp) / pp * p[j]) * d[i, l]
              + ((kp + pp) / (kp - pp) * km[l] - p[l] - k[l]) * d[i, j])
        tot += km[l] * br
    return kp * pre * tot / den


def eq352(kp, xi, k, p, i, j, sign=+1):
    """(3.52) as printed has prefactor +i g^2 f/(4 pi^3); sign=-1 tests the opposite sign."""
    s = 0.0
    for l in range(2):
        for m in range(2):
            s += (k - p)[m] * (p - xi * k)[l] * T(xi, i, j, l, m)
    return sign / (4 * np.pi**3) * xi**1.5 / (1 - xi) * s / ((p @ p - xi * k @ k) * (p - xi * k) @ (p - xi * k))


def eq368(kp, xi, k, p, i, j, l):
    """(3.68) coefficient (without i g f/(8 pi^{3/2})) times k+ from dp+."""
    pp, qp = xi * kp, (1 - xi) * kp
    q = k - p
    den = np.sqrt(kp * pp * qp) * (k @ k / kp - p @ p / pp - q @ q / qp)
    br = ((p[i] - q[i] + (qp - pp) / kp * k[i]) * d[j, l]
          + (k[j] + q[j] - (kp + qp) / pp * p[j]) * d[i, l]
          + ((kp + pp) / qp * q[l] - p[l] - k[l]) * d[i, j])
    return kp * br / (8 * np.pi**1.5) / den


def eq369(kp, xi, k, p, i, j, l):
    s = sum((p - xi * k)[m] * (d[i, m] * d[j, l] - d[j, m] * d[i, l] / xi - d[l, m] * d[i, j] / (1 - xi))
            for m in range(2))
    return -np.sqrt(kp) / (4 * np.pi**1.5) * np.sqrt(xi * (1 - xi)) * s / ((p - xi * k) @ (p - xi * k))


def run_lcwf():
    out = []
    worst = {"3.48": 0, "3.52(as printed, +)": 0, "3.52(opposite sign, -)": 0, "3.69": 0}
    for _ in range(200):
        kp = rng.uniform(0.5, 3)
        k, p = rng.normal(size=2), rng.normal(size=2)
        xi_gt = rng.uniform(1.05, 4)   # p+ > k+  (3.47)
        xi_lt = rng.uniform(0.05, 0.95)  # p+ < k+ (3.51), (3.68)
        for i in range(2):
            for j in range(2):
                a, b = eq347(kp, xi_gt, k, p, i, j), eq348(kp, xi_gt, k, p, i, j)
                worst["3.48"] = max(worst["3.48"], abs(a - b) / (abs(a) + 1e-12))
                a = eq351(kp, xi_lt, k, p, i, j)
                b1 = eq352(kp, xi_lt, k, p, i, j, -1)
                b2 = eq352(kp, xi_lt, k, p, i, j, +1)
                worst["3.52(opposite sign, -)"] = max(worst["3.52(opposite sign, -)"], abs(a - b1) / (abs(a) + 1e-12))
                worst["3.52(as printed, +)"] = max(worst["3.52(as printed, +)"], abs(a - b2) / (abs(a) + 1e-12))
                for l in range(2):
                    a, b = eq368(kp, xi_lt, k, p, i, j, l), eq369(kp, xi_lt, k, p, i, j, l)
                    worst["3.69"] = max(worst["3.69"], abs(a - b) / (abs(a) + 1e-12))
    for key, v in worst.items():
        out.append(f"  max rel. deviation {key:22s}: {v:.2e}")
    return out


def run_331():
    """(3.30)->(3.31): change variables K = xi k+ in the second term of (3.30).
    Finite (non-UV) part must give  pi^2/3 - 67/9 + ln^2(1-K/vee) + ln(1-K/vee) ln(vee/K)
    after adding the first term's  pi^2/3-67/9 + ln^2(Lam/K) - ln^2(vee/K)."""
    out = []
    for (K, Lam, vee) in [(1.0, 1e-6, 50.0), (1.0, 1e-8, 3.0), (2.0, 1e-7, 7.0)]:
        lo, hi = K / vee, K / (K + Lam)
        f = lambda x: ((x - 2) * np.log(x) + (x + 1) * np.log1p(-x)) / (x * (1 - x))
        # split near 1 for accuracy
        # 40-digit quadrature; near x -> 1 substitute x = 1 - exp(-t) to remove the endpoint log
        mp.mp.dps = 40
        Km, Lm, Vm = mp.mpf(K), mp.mpf(repr(Lam)), mp.mpf(vee)
        fm = lambda x: ((x - 2) * mp.log(x) + (x + 1) * mp.log1p(-x)) / (x * (1 - x))
        gm = lambda t: fm(1 - mp.exp(-t)) * mp.exp(-t)
        t0, t1 = -mp.log(mp.mpf("0.5")), -mp.log(1 - Km / (Km + Lm))
        Im = mp.quad(fm, [Km / Vm, mp.mpf("0.25"), mp.mpf("0.5")]) + mp.quad(gm, mp.linspace(t0, t1, 12))
        tot_m = mp.pi**2 / 3 - mp.mpf(67) / 9 + mp.log(Lm / Km)**2 - mp.log(Vm / Km)**2 + Im
        pap_m = mp.pi**2 / 3 - mp.mpf(67) / 9 + mp.log(1 - Km / Vm)**2 + mp.log(1 - Km / Vm) * mp.log(Vm / Km)
        I = float(Im)
        total = np.pi**2 / 3 - 67 / 9 + np.log(Lam / K) ** 2 - np.log(vee / K) ** 2 + I
        paper = np.pi**2 / 3 - 67 / 9 + np.log(1 - K / vee) ** 2 + np.log(1 - K / vee) * np.log(vee / K)
        # UV-pole coefficient
        g = lambda x: (2 - x) / (x * (1 - x))
        J = integrate.quad(g, lo, 0.5, limit=400)[0] + integrate.quad(g, 0.5, hi, limit=400)[0]
        uv = 11 / 3 + np.log(Lam / K) - 2 * np.log(vee / Lam) + J
        uv_paper = 11 / 3 + 2 * np.log(Lam / K) + np.log(1 - K / vee)
        out.append(f"  K={K}, Lam={Lam:g}, vee={vee}: finite: derived={total:.8f} paper={paper:.8f} "
                   f"(diff {float(tot_m - pap_m):+.6e}; power correction (Lam/K)ln(Lam/K) = {Lam / K * np.log(Lam / K):+.6e}) | "
                   f"UV coeff: derived={uv:.8f} paper={uv_paper:.8f}")
    return out


if __name__ == "__main__":
    print("(3.47)->(3.48), (3.51)->(3.52), (3.68)->(3.69) [200 random points, all i,j,l]:")
    print("\n".join(run_lcwf()))
    print("(3.30)->(3.31) finite part and UV-pole coefficient after K = xi k+:")
    print("\n".join(run_331()))
