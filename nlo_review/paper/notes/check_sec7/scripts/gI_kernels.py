#!/usr/bin/env python3
"""Group I of Sec. 7 of the author's draft: numerical checks of kernels and longitudinal integrals.
 K1  N_2b kernel (7.7)-(7.8): behaviour at p->0 and p->q, each part alone and antisymmetrised.
 K2  I.III arccos term (7.10): arccos(..)/sqrt(..) = theta_w/|(x-w)x(z-w)| and boundedness of the
     arccos term (with its bracket) on the collinear line theta_w -> pi ("principal value: poles cancelled").
 K3  closed form of the plus-prescription integrals with only a recoil phase:
     E(s) = int_0^1 dxi [1/xi]_+ e^{-i s xi} = Ci(|s|) - gamma_E - log|s| - i Si(s);
     int_0^1 dxi [1/(1-xi)]_+ e^{-i s xi} = e^{-is} E(-s);  int_0^1 dxi e^{-i s xi} = (1-e^{-is})/(is).
 K4  collinear point z->x of the quadratic part of I.V, (7.15): angular average of r^2 x kernel
     with and without the 11/6 line (conditional convergence, sign of the 11/6 line).
 K5  large-z tail of the third term of (7.10) (isotropic -log|z|/z^2) and of l - E (no log growth).
 K6  longitudinal numbers: int_0^1 [2 - xi(1-xi)] = 11/6 ; (6.15) ; 11/3 <-> 11/6 prefactors.
"""
import numpy as np
from scipy import integrate, special
np.set_printoptions(precision=6)
rng = np.random.default_rng(3)
Kv = lambda v: v / np.dot(v, v)
dot = np.dot
gE = np.euler_gamma

print('=== K1: N_2b kernel  R^i(q,p) of (7.8)')
def R(q, p):
    q2 = dot(q, q); p2 = dot(p, p); qp = q - p; qp2 = dot(qp, qp)
    return -2 * q * np.log(p2 / q2) + ((2 * p2 - 2 * dot(q, p) + q2) * q + q2 * p) / qp2 * np.log(q2 / qp2)
q = np.array([0.7, -0.4])
for where, base in [('p->q', q), ('p->0', np.zeros(2))]:
    print(' ', where)
    for r in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:   # below 1e-6 double-precision cancellation dominates
        A1 = []; A2 = []; Aa = []
        for phi in np.linspace(0, 2 * np.pi, 64, endpoint=False):
            p = base + r * np.array([np.cos(phi), np.sin(phi)])
            t1 = R(q, p) / dot(p, p); t2 = R(q, q - p) / dot(q - p, q - p)
            A1.append(np.linalg.norm(t1)); A2.append(np.linalg.norm(t2)); Aa.append(np.linalg.norm(0.5 * (t1 - t2)))
        print('    r=%.0e  r^2 max|R(q,p)/p^2| = %.4f   r^2 max|R(q,q-p)/(q-p)^2| = %.4f   r max|antisym| = %.4f   (log(1/r) = %.2f)'
              % (r, r * r * max(A1), r * r * max(A2), r * max(Aa), np.log(1 / r)))

print('\n=== K2: arccos term of (7.10)')
def arcterm(x, z, w, xp, wp, y):
    X = x - w; Z = z - w; XZ = x - z
    num = (dot(X, X) - dot(X, XZ)) / np.sqrt(dot(X, X) * dot(Z, Z))
    num = np.clip(num, -1, 1)
    den = np.sqrt(max(dot(X, X) * dot(XZ, XZ) - dot(X, XZ) ** 2, 0.0)) * dot(Z, Z)
    Kp = Kv(xp - wp); Ky = Kv(y - z)
    br = (dot(Kp, Z) * dot(Ky, X) - dot(X, XZ) / dot(XZ, XZ) * dot(Kp, Z) * dot(Ky, XZ)
          + dot(Kp, XZ) * dot(Ky, Z) - dot(X, XZ) / dot(X, X) * dot(Kp, X) * dot(Ky, Z))
    return np.arccos(num), den, br
dev = 0
for _ in range(1000):
    x, z, w = rng.normal(size=(3, 2))
    X = x - w; Z = z - w
    th = np.arccos(dot(X, Z) / np.sqrt(dot(X, X) * dot(Z, Z)))
    cross = abs(X[0] * Z[1] - X[1] * Z[0])
    a, den, _ = arcterm(x, z, w, *rng.normal(size=(3, 2)))
    dev = max(dev, abs(a / den - th / (cross * dot(Z, Z))) / (th / (cross * dot(Z, Z))))
print('  arccos(..)/[sqrt(..)(z-w)^2] = theta_w/(|(x-w)x(z-w)| (z-w)^2): max rel. dev over 1000 points %.1e' % dev)
x = np.array([1.0, 0.2]); w = np.array([0.0, 0.0]); xp, wp, y = np.array([0.3, 1.1]), np.array([-0.5, 0.4]), np.array([0.8, -1.3])
e = (x - w) / np.linalg.norm(x - w); n = np.array([-e[1], e[0]])
for h in [1e-2, 1e-4, 1e-6]:   # below 1e-7 the Gram determinant underflows in double precision
    z = w - 0.7 * e + h * n              # w between x and z: theta_w -> pi
    a, den, br = arcterm(x, z, w, xp, wp, y)
    print('  distance from collinear line %.0e: theta=%.10f  1/den=%.3e  bracket=%.3e  arccos-term=%.8f' % (h, a, 1 / den, br, a * br / den))

print('\n=== K3: plus-prescription integrals with a recoil phase only')
def Enum(s):
    re = integrate.quad(lambda u: (np.cos(s * u) - 1) / u, 0, 1, limit=400)[0]
    im = integrate.quad(lambda u: -np.sin(s * u) / u, 0, 1, limit=400)[0]
    return re + 1j * im
def Eclosed(s):
    si, ci = special.sici(abs(s))
    return ci - gE - np.log(abs(s)) - 1j * np.sign(s) * si
for s in [-7.3, -0.4, 0.05, 1.0, 3.7, 25.0]:
    E1 = Enum(s); E2 = Eclosed(s)
    oneminus = integrate.quad(lambda u: (np.cos(s * u) - np.cos(s)) / (1 - u), 0, 1, limit=400)[0] + \
        1j * integrate.quad(lambda u: (-np.sin(s * u) + np.sin(s)) / (1 - u), 0, 1, limit=400)[0]
    print('  s=%6.2f  E num=%s closed=%s |dev|=%.1e ;  [1/(1-xi)]_+ : num=%s  e^{-is}E(-s)=%s |dev|=%.1e'
          % (s, np.round(E1, 8), np.round(E2, 8), abs(E1 - E2), np.round(oneminus, 8),
             np.round(np.exp(-1j * s) * Eclosed(-s), 8), abs(oneminus - np.exp(-1j * s) * Eclosed(-s))))

print('\n=== K4: collinear point z->x of the quadratic part of I.V, Eq. (7.15)')
def Gmain(x, y, z, xp, wp, k):
    Kp = Kv(xp - wp); s = dot(k, x - z)
    yx2 = dot(y - x, y - x); yz2 = dot(y - z, y - z); xz2 = dot(x - z, x - z)
    Kzx = Kv(z - x); Kxz = Kv(x - z)
    D = yx2 - yz2
    c0 = (dot(Kp, Kzx) * (dot(y - z, Kxz) + 0.5 * dot(y - z, Kv(y - x)) - D / (2 * xz2)))   # (1-xi)
    c1 = (dot(Kp, Kzx) * (dot(y - x, Kxz) - 0.5 * dot(y - x, Kv(y - z)) - D / (2 * xz2)))   # xi
    cA = D / xz2 * dot(Kp, Kzx)                                                              # xi(1-xi)
    Bz = (-dot(y - z, Kp) / xz2 + 0.5 * dot(y - z, Kp) * dot(Kzx, Kv(y - x)))
    Bx = (-dot(y - x, Kp) / xz2 - 0.5 * dot(y - x, Kp) * dot(Kzx, Kv(y - z)))
    rest = (yx2 / yz2 * Bz + yz2 / yx2 * Bx
            - dot(y - x, Kzx) * dot(Kxz, Kp) + 0.5 * dot(y - x, Kzx) * dot(Kv(y - z), Kp)
            - dot(y - z, Kzx) * dot(Kxz, Kp) - 0.5 * dot(Kv(y - x), Kp) * dot(y - z, Kzx))
    def integrand(xi, part):
        v = np.exp(-1j * s * xi) / (xi * yx2 + (1 - xi) * yz2) * (xi * (1 - xi) * cA + (1 - xi) * c0 + xi * c1 + rest)
        return v.real if part == 0 else v.imag
    m = integrate.quad(integrand, 0, 1, args=(0,), epsabs=1e-13, epsrel=1e-12)[0] + \
        1j * integrate.quad(integrand, 0, 1, args=(1,), epsabs=1e-13, epsrel=1e-12)[0]
    plus = -Eclosed(s) / yz2 * Bz - np.exp(-1j * s) * Eclosed(-s) / yx2 * Bx if abs(s) > 0 else 0
    return m + plus
def G116(x, y, z, xp, wp, k):
    return np.exp(-1j * dot(k, x - z)) * 11 / 6 * dot(Kv(xp - wp), Kv(y - x)) * dot(y - x, Kv(y - z)) / dot(x - z, x - z)
for cfg in range(2):
    x, y, xp, wp = rng.normal(size=(4, 2)); k = rng.normal(size=2) * 2
    ref = 11 / 6 * dot(Kv(xp - wp), Kv(y - x))
    print('  configuration %d:  (11/6) K(x\'-w\').K(y-x) = %.6f' % (cfg, ref))
    for r in [1e-2, 1e-3, 1e-4]:
        phis = np.linspace(0, 2 * np.pi, 48, endpoint=False)
        gm = np.array([Gmain(x, y, x + r * np.array([np.cos(p), np.sin(p)]), xp, wp, k) for p in phis]) * r * r
        g6 = np.array([G116(x, y, x + r * np.array([np.cos(p), np.sin(p)]), xp, wp, k) for p in phis]) * r * r
        tot = gm + g6
        c2 = np.mean(tot * np.exp(-2j * phis)); c1 = np.mean(tot * np.exp(-1j * phis))
        print('    r=%.0e: <r^2 G_main>_phi = %s,  <r^2 (G_main+G_11/6)>_phi = %.2e,  |1st harm.| = %.2e,  |2nd harm.| of sum = %.4f'
              % (r, np.round(np.mean(gm), 6), abs(np.mean(tot)), abs(c1), abs(c2)))

print('\n=== K5: large-z tail of the third term of (7.10)')
x, y, w, xp, wp = rng.normal(size=(5, 2)); k = np.array([1.3, -0.6])
Kp = Kv(xp - wp)
def third(z):
    Z = z - w
    return 1 / (2 * dot(Z, Z)) * np.log(dot(Z, Z) / dot(x - w, x - w)) * (dot(Kp, Kv(x - w)) * dot(Kv(y - z), Z) - dot(Kp, Z) * dot(Kv(y - z), Kv(x - z)))
for R_ in [1e2, 1e4, 1e6]:
    phis = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    vals = [third(w + R_ * np.array([np.cos(p), np.sin(p)])) * R_ * R_ / np.log(R_) for p in phis]
    print('  |z-w|=%.0e: <z^2 term/log|z|>_phi = %.6f   (-K(x\'-w\').K(x-w) = %.6f)' % (R_, np.mean(vals), -dot(Kp, Kv(x - w))))
print('  l - E with l = -1/2 log((z-w)^2/(x-w)^2), E = E(k.(z-w)):')
for R_ in [1e2, 1e4, 1e6]:
    phis = np.linspace(0.05, 2 * np.pi, 64, endpoint=False)
    vals = [(-0.5 * np.log(R_ ** 2 / dot(x - w, x - w)) - Eclosed(dot(k, R_ * np.array([np.cos(p), np.sin(p)])))) for p in phis]
    print('  |z-w|=%.0e: max|l - E| over directions = %.4f,  |l| = %.4f' % (R_, max(abs(np.array(vals))), 0.5 * np.log(R_ ** 2 / dot(x - w, x - w))))

print('\n=== K6: longitudinal numbers')
print('  int_0^1 [2 - xi(1-xi)] dxi = %.12f  (11/6 = %.12f)' % (integrate.quad(lambda u: 2 - u * (1 - u), 0, 1)[0], 11 / 6))
for lam in [1e-3, 1e-5]:
    v = integrate.quad(lambda u: (u * u + (1 - u) ** 2 + u * u * (1 - u) ** 2) / (u * (1 - u)), lam, 1 - lam, limit=200)[0]
    print('  (6.15): lam=%.0e  int = %.8f   2 log(1/lam) - 11/6 = %.8f' % (lam, v, 2 * np.log(1 / lam) - 11 / 6))
print('  (6.13) vs (6.16): g^4 Nc/(32 pi^4) * 11/3 - g^4 Nc/(16 pi^4) * 11/6 = %.1e (in units g^4 Nc)' % (11 / 3 / (32 * np.pi ** 4) - 11 / 6 / (16 * np.pi ** 4)))
print('  (7.15) last line: (1/(8 pi^4)) (1/k^+^2) (k^+/(2 pi)) (11/6) = (11/6)/(16 pi^5 k^+): %.1e' % (1 / (8 * np.pi ** 4) / (2 * np.pi) - 1 / (16 * np.pi ** 5)))
print('  (7.6): ratio (7.4)+c.c. : LO = 2 (g^4Nc/32pi^4)/(g^2/2pi^2) = g^2 Nc/(8 pi^2): %.1e' % (2 * (1 / (32 * np.pi ** 4)) / (1 / (2 * np.pi ** 2)) - 1 / (8 * np.pi ** 2)))

print('\n=== K7: R^i of (7.8) as the finite part of the f-bracket of A^(3), Eq. (3.86) (k^+=1)')
def bracket386(k, p, Lam, V):
    k2 = dot(k, k); p2 = dot(p, p); kp = k - p; kp2 = dot(kp, kp)
    A_ = (k2 * p - dot(k, p) * k) / kp2
    B_ = ((2 * p2 - 2 * dot(k, p) + k2) * k + k2 * p) / kp2
    C_ = (p2 * k + k2 * p) / kp2
    full = (np.log(Lam) * A_ - 2 * k * np.log(V / Lam) - 2 * k * np.log((Lam * k2 + p2) / (V * k2 + p2))
            + B_ * np.log(1 + (V - 1) * k2 / kp2) - C_ * np.log((V - 1) / Lam) - k * np.log(V))
    jimwlk = -A_ - 2 * k - C_          # coefficient of log(k^+/Lambda)
    bfkl = B_ - C_ - k                  # coefficient of log(vee/k^+)  (identically zero)
    return full, jimwlk, bfkl
for _ in range(4):
    k, p = rng.normal(size=(2, 2))
    for Lam, V in [(1e-6, 1e6), (1e-10, 1e10)]:
        full, jw, bf = bracket386(k, p, Lam, V)
        fin = full - jw * np.log(1 / Lam) - bf * np.log(V)
        print('  Lam=%.0e vee=%.0e: |BFKL coeff| = %.1e   |finite - R(k,p)| = %.1e   (|R| = %.3f)'
              % (Lam, V, np.linalg.norm(bf), np.linalg.norm(fin - R(k, p)), np.linalg.norm(R(k, p))))
