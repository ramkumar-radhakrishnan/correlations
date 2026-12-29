#!/usr/bin/env python3
# gII_long.py -- checks for Group II term IV of the draft (Eqs. (7.31), (7.32); Sec. 6 Eqs. (6.5)-(6.10), (6.22), (6.25))
import sympy as sp, numpy as np
from scipy import integrate, special
xi, pp, kp, eps, V = sp.symbols('xi p k epsilon vee', positive=True)
print('[1] Jacobian: xi = k/(p+k)')
p_of_xi = kp * (1 - xi) / xi
jac = sp.simplify(p_of_xi / (p_of_xi + kp) ** 2 * (-sp.diff(p_of_xi, xi)))
print('    p^+/(p^++k^+)^2 dp^+ = (%s) dxi ;  1 + p^+/k^+ = %s' % (jac, sp.simplify(1 + p_of_xi / kp)))
print('    p^+ in (0, vee-k^+)  <->  xi in (k^+/vee, 1):', sp.simplify(kp / (V - kp + kp)))
print('[2] end point: int_{k/vee}^1 dxi (1-xi)/xi =', sp.simplify(sp.integrate((1 - xi) / xi, (xi, kp / V, 1))))
print('    -> log(vee/k^+) [BFKL]  - 1 [second term of (7.31)]  + k^+/vee [-> 0]')
# (6.10): the plus prescription over (0,1) vs the cut off subtraction over (k/vee,1): difference int_0^{k/vee} (1-xi)/xi (f-f(0))
f = lambda x: np.cos(3 * x) + x ** 2          # any f with f - f(0) = O(xi)
for c in (1e-1, 1e-2, 1e-3):
    d = integrate.quad(lambda x: (1 - x) / x * (f(x) - f(0)), 0, c)[0]
    print('    cut off c=%.0e: int_0^c (1-xi)/xi (f-f(0)) = %.2e  (-> 0; here f-f(0)=O(xi^2))' % (c, d))
print('[3] tensor term: no plus prescription needed')
# int d^2u e^{-i q.u} (delta^{ij} - 2 u^i u^j/u^2) = 2 (q^i q^j/q^2 - delta/2) * 4 pi / q^2 ;  radial integral int_0^inf x J2(x) dx = 2
for a in (1e-1, 1e-2, 1e-3):
    val = integrate.quad(lambda x: x * special.jv(2, x) * np.exp(-a * x), 0, np.inf, limit=4000)[0] if False else integrate.quad(lambda x: x * special.jv(2, x) * np.exp(-a * x), 0, 60 / a, limit=20000)[0]
    print('    int_0^inf x J_2(x) e^{-a x} dx, a=%.0e: %.6f (-> 2)' % (a, val))
print('    q = k/xi  ->  the u integral is 4 pi xi^2/k^2 x (2 k^ik^j/k^2 - delta^{ij}): the xi integrand is (1-xi)/xi * xi^2 = xi(1-xi) -> 0 at xi->0')
print('    at fixed coordinates: int_0^1 dxi (1-xi)/xi e^{-i s/xi} = int_1^inf dt (t-1)/t^2 e^{-i s t}: conditionally convergent; check s=1:')
s = 1.0
for T in (1e2, 1e3, 1e4):
    re = integrate.quad(lambda t: (t - 1) / t ** 2 * np.cos(s * t), 1, T, limit=20000)[0]
    print('      int_1^%.0e (t-1)/t^2 cos(t) dt = %.6f' % (T, re))
ci1 = float(sp.Ci(1)); si1 = float(sp.Si(1))
# int_1^inf cos t/t dt = -Ci(1);  int_1^inf cos t/t^2 dt = cos1 - (pi/2 - Si(1))
print('      exact: -Ci(1) - [cos 1 - (pi/2 - Si 1)] = %.6f' % (-ci1 - (np.cos(1) - (np.pi / 2 - si1))))
print('[4] large-distance tails of term IV, units u = 2 N_c C (4pi/k^2) int d^2Y/Y^2 G_inf')
t_tensor = sp.integrate(xi * (1 - xi), (xi, 0, 1))
print('    tensor: int_0^1 xi(1-xi) dxi = %s  ->  (%s) cos 2phi u' % (t_tensor, t_tensor))
print('    remnant: -(g^4 N_c/2pi^3)/(2pi)^3/k^2/k^+ = -1 x [2 N_c C 4pi/k^2] ->', sp.simplify(-(1 / (2 * sp.pi ** 3)) / ((1 / (8 * sp.pi ** 4)) * 4 * sp.pi)), 'u')
Nc = sp.symbols('N_c', positive=True); b0 = sp.Rational(11, 3) * Nc
# plus distributions of (6.9)/(6.10) on the constant test function
m_reg = sp.integrate(xi * (1 - xi), (xi, 0, 1))
m_p1 = sp.integrate((xi * 1 - 1) / (1 - xi), (xi, 0, 1))
m_p0 = sp.integrate((1 - xi) / xi * (1 - 1), (xi, 0, 1))
dglap = 2 * Nc * (m_reg + m_p1 + m_p0) + b0 / 2
print('    DGLAP: 2N_c[%s %s + %s] + beta0/2 = %s -> %s u' % (m_reg, m_p1, m_p0, sp.simplify(dglap), sp.simplify(dglap / (2 * Nc))))
print('    RC: -beta0/2 -> %s u' % sp.simplify(-b0 / 2 / (2 * Nc)))
tot = sp.simplify(dglap / (2 * Nc) - b0 / 2 / (2 * Nc) - 1)
print('    term IV total: %s + (1/6) cos 2phi  (jhep tail table: -11/6 + cos2phi/6)' % tot)
print('    with II.I (2nd part) [-11/6 + cos2phi/6] and III.III (2nd part, with c.c.) [11/3 - cos2phi/3]: sum =',
      sp.simplify(tot - sp.Rational(11, 6) + sp.Rational(11, 3)), '+ cos2phi x', sp.Rational(1, 6) + sp.Rational(1, 6) - sp.Rational(1, 3))
