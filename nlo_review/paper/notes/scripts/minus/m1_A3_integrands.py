#!/usr/bin/env python3
"""minus / m1: commutator (one-rho, N_c) part of A^(3) for a point source, from the unintegrated expressions of
Lublinsky-Mulian 1610.03453v2: psi_g^{4+5} one-rho (G.27), psi_g^6 (3.68) with the decomposition (3.27), psi_g^7 (3.73).
Written as c(K) = ratio to the LO emission amplitude of the gluon (K+, K), K+ = 1 (projected on K):
   c_d(K) = u * int ds/s int d^2r F_d(s, r; K),     u = g^2 N_c/(16 pi^3)   (g = 1),
s = plus-momentum fraction (relative to K+) of the SOFT line of the diagram, r = its transverse momentum:
   45 : soft line = gluon absorbed by the source, r = k_parent - K, s = (1-xi)/xi    [xi = K+/k+_parent]
   6a : soft line = gluon p emitted by the source that merges with K - p, s = xi, r = p
   6b : soft line = K - p (the other end of psi^6),                         s = 1 - xi, r = K - p
   7  : soft line = gluon emitted and re-absorbed by the source,           s = xi, r = p
Integrated, LM (3.64) [with the sign of (G.33)/(3.97)], (3.70), (3.75) give, in units alpha_s N_c/(4 pi) = u pi:
   c_7 = -2(V+L)(2/eps - ln K^2) + V^2 - L^2,  c_6 = 3L(2/eps - ln K^2) + 2L^2 + pi^2/3,
   c_45 = (2V+L)(2/eps - ln K^2) + L^2 - V^2 + finite,   sum = 2L(2/eps - ln K^2) + 2L^2 + ... = c - c_SE."""
import numpy as np

def F45(s, r, K):
    k = K + r; K2 = K @ K; k2 = k @ k; r2 = r @ r
    kK = k @ K; kr = k @ r
    NK = (2 * (1 + s) * kr - k2 + 2 * kK) * K2 - (K2 + (2 + s) / s * r2) * kK
    return NK / ((1 + s) * K2 * k2 * (r2 + s * K2))

def F6_xi(xi, p, K):
    """psi^6 one-rho integrand per d xi d^2p (ratio to LO, projected on K), in units u."""
    K2 = K @ K; n = K - p; n2 = n @ n; p2 = p @ p; Kp = K @ p
    D6 = (1 - xi) * p2 + xi * n2
    a = -2 * (1 - xi) * Kp + 2 * (1 - xi ** 2) / xi * p2          # coefficient of K^l
    b = K2 - (1 + xi) / (1 - xi) * n2 + (xi - 2) / xi * p2         # coefficient of p^l
    MK = a * K2 + b * Kp
    return -MK / (K2 * xi * n2 * D6)

def F6a(s, r, K):      # soft p = r, xi = s, per ds/s
    return s * F6_xi(s, r, K)

def F6b(s, r, K):      # soft K - p = r, xi = 1 - s, per ds/s
    return s * F6_xi(1 - s, K - r, K)

def F7(s, r, K):
    return -2.0 / (s * (K @ K) + r @ r)

def angavg(f, s, rr, K, n=256):
    th = (np.arange(n) + 0.5) * 2 * np.pi / n
    return np.mean([f(s, rr * np.array([np.cos(t), np.sin(t)]), K) for t in th])

if __name__ == '__main__':
    K = np.array([1.0, 0.0])
    print("angular averages at fixed |r|, times s (to expose 1/s pieces) and the O(1) remainder")
    for rr in (0.1, 0.5, 0.9, 1.1, 2.0, 10.0, 100.0):
        out = []
        for s in (1e-4, 1e-6):
            a45 = angavg(F45, s, rr, K); a6a = angavg(F6a, s, rr, K); a6b = angavg(F6b, s, rr, K); a7 = angavg(F7, s, rr, K)
            out.append((a45, a6a, a6b, a7))
        (b45, b6a, b6b, b7) = out[1]
        print(f"|r|={rr:7.2f}: s*F45={1e-6*b45: .5f} s*F6a={1e-6*b6a: .5f} s*F6b={1e-6*b6b: .5f} | r^2 x [45 {rr**2*b45: .5f} 6a {rr**2*b6a: .5f} 6b {rr**2*b6b: .5f} 7 {rr**2*b7: .5f}] sum {rr**2*(b45+b6a+b6b+b7): .6f}"
              f"  (s=1e-4: {rr**2*sum(out[0]): .6f})")
