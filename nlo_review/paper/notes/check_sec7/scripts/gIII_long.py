# gIII_long.py -- longitudinal limits of the Group III instantaneous terms (draft Eqs. (7.36)-(7.39), (7.42)).
# (1) int_0^T dxi e^{-i s xi}  ->  pi delta(s) - i P(1/s)  as T -> infinity (tested against a smooth test function).
# (2) Why the L(y') and L(z) pieces must be kept under one y' integral: with s = k.(z-y') and q = k(1+p^+/k^+), the
#     y' integral of K(y'-z) h(y') e^{i q.y'} (L(y') piece) falls off like 1/|q| (so that the p^+ integral diverges
#     like log vee), the L(z) piece -h(z) int K(y'-z) e^{i q.y'} = -h(z) 2 pi i q/q^2 cancels this 1/|q| tail, and the
#     sum falls off like 1/q^2 (convergent p^+ integral).  This applies also to the third term of (7.38), whose
#     p^+ coefficient p^+/(p^+(x-z)^2+k^+(x-w)^2) tends to 1/(x-z)^2 (not to zero) at large p^+.
import numpy as np, os
from scipy import integrate
HERE = os.path.dirname(os.path.abspath(__file__)); out = []
def pr(*a): s = ' '.join(str(x) for x in a); print(s); out.append(s)

# (1) phi(s) = exp(-(s-a)^2) (1 + b s);  int ds phi(s) int_0^T dxi e^{-i s xi} = int ds phi(s) (1 - e^{-i s T})/(i s)
a, b = 0.7, 0.4
phi = lambda s: np.exp(-(s - a)**2) * (1 + b * s)
pv = integrate.quad(lambda s: (phi(s) - phi(-s)) / s, 0, 30, limit=400)[0]          # P int phi/s
target = np.pi * phi(0) - 1j * pv
pr('(1) target pi phi(0) - i P int phi/s =', '%.10f %+.10fi' % (target.real, target.imag))
for T in (5, 20, 80, 320):
    re = integrate.quad(lambda s: phi(s) * T * np.sinc(s * T / np.pi), -30, 30, limit=4000)[0]
    im = integrate.quad(lambda s: -phi(s) * np.sin(s * T / 2) * T * np.sinc(s * T / (2 * np.pi)), -30, 30, limit=4000)[0]
    pr('    T=%4d  int_0^T: %.10f %+.10fi   |dev| %.2e' % (T, re, im, abs(re + 1j * im - target)))

# (2) 2D Fourier transforms in polar coordinates around z = 0;  K(u).e1 = cos(theta)/r
c = np.array([0.35, -0.2]); h = lambda X, Y: np.exp(-((X - c[0])**2 + (Y - c[1])**2)); h0 = h(0.0, 0.0)
r = np.linspace(0, 9, 9001)[1:]; th = np.linspace(0, 2 * np.pi, 721)[:-1]
R, TH = np.meshgrid(r, th, indexing='ij'); X, Y = R * np.cos(TH), R * np.sin(TH)
w_r = np.full(r.size, r[1] - r[0]); w_r[0] *= 0.5; w_r[-1] *= 0.5; w_t = 2 * np.pi / th.size
g = np.cos(TH) * (h(X, Y) - h0 * np.exp(-R**2))           # r * (u_1/u^2) * [h(u) - h(0) e^{-u^2}]
pr('(2) q along (cos 0.3, sin 0.3):   I_Ly\'(q) = int K_1(u) h(u) e^{iq.u},  I_Lz(q) = -h(0) int K_1(u) e^{iq.u}')
for qq in (2, 4, 8, 16, 32, 64):
    q = qq * np.array([np.cos(0.3), np.sin(0.3)])
    num = np.einsum('ij,i->', g * np.exp(1j * (q[0] * X + q[1] * Y)), w_r) * w_t
    ft = 2j * np.pi * q[0] / (q @ q)
    ILy = num + h0 * ft * (1 - np.exp(-(q @ q) / 4)); ILz = -h0 * ft
    pr('    |q|=%3d  |I_Ly\'| |q| = %.4f   |I_Lz| |q| = %.4f   |I_Ly\' + I_Lz| q^2 = %.4f' % (qq, abs(ILy) * qq, abs(ILz) * qq, abs(ILy + ILz) * qq**2))
open(os.path.join(HERE, 'gIII_long.log'), 'w').write('\n'.join(out) + '\n')
