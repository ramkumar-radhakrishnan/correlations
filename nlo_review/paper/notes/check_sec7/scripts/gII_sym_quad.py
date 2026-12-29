#!/usr/bin/env python3
# gII_sym_quad.py -- symbolic analysis of the brackets N_c (7.23) and N_d (7.24) of Group II term I (second part):
# is N_c + N_d proportional to D = (x'-w')^2 (x-z)^2 - (x-w)^2 (x'-z)^2 ?  (z = 0 by translation invariance)
import sympy as sp, sys
X = sp.symbols('x1 x2 w1 w2 p1 p2 q1 q2')   # x, w, x'(p), w'(q); z = 0
x = sp.Matrix(X[0:2]); w = sp.Matrix(X[2:4]); xp = sp.Matrix(X[4:6]); wp = sp.Matrix(X[6:8]); z = sp.zeros(2, 1)
dot = lambda a, b: (a.T * b)[0]
sq = lambda a: dot(a, a)
K = lambda a: a / sq(a)
A = sq(x - z); B = sq(x - w); Ap = sq(xp - z); Bp = sq(xp - wp); zw = sq(z - w); zwp = sq(z - wp)
Nc = (-(A / B) * (dot(xp - wp, x - w) * dot(z - w, z - wp) / (zw * zwp) + dot(xp - wp, x - w) * dot(xp - z, z - w) / (2 * zw * Ap)
                  + dot(x - w, xp - wp) * dot(x - z, z - wp) / (2 * A * zwp) + dot(x - z, xp - z) * dot(xp - wp, x - w) / (4 * A * Ap))
      - (B / A) * (dot(xp - z, x - z) * dot(z - w, z - wp) / (zw * zwp) - dot(xp - z, x - z) * dot(xp - wp, z - w) / (2 * zw * Bp)
                   - dot(x - w, z - wp) * dot(x - z, xp - z) / (2 * B * zwp) + dot(x - z, xp - z) * dot(xp - wp, x - w) / (4 * B * Bp))
      + 1 / (A - B) * (A * (dot(x - w, z - w) * (Ap - Bp) / (2 * zw * zwp) + dot(x - z, x - w) * (Ap - Bp) / (4 * A * zwp)
                            + dot(xp - wp, z - wp) * (A - B) / (2 * zw * zwp) + dot(xp - z, xp - wp) * (A - B) / (4 * zw * Ap))
                       - B * (dot(x - z, z - w) * (Ap - Bp) / (2 * zw * zwp) - dot(x - z, x - w) * (Ap - Bp) / (4 * B * zwp)
                              + dot(xp - z, z - wp) * (A - B) / (2 * zw * zwp) - dot(xp - z, xp - wp) * (A - B) / (4 * zw * Bp)))
      - sp.Rational(1, 2) * A * B * (Ap - Bp) / (zw * zwp * (A - B)))
Nd = ((Ap / Bp) * (dot(xp - wp, x - w) * dot(K(z - w), K(z - wp)) + sp.Rational(1, 2) * dot(xp - wp, x - w) * dot(K(xp - z), K(z - w))
                   + sp.Rational(1, 2) * dot(x - w, xp - wp) * dot(K(x - z), K(z - wp)) + sp.Rational(1, 4) * dot(K(x - z), K(xp - z)) * dot(xp - wp, x - w))
      + (Bp / Ap) * (dot(xp - z, x - z) * dot(K(z - w), K(z - wp)) - sp.Rational(1, 2) * dot(xp - z, x - z) * dot(K(xp - wp), K(z - w))
                     - sp.Rational(1, 2) * dot(K(x - w), K(z - wp)) * dot(x - z, xp - z) + sp.Rational(1, 4) * dot(x - z, xp - z) * dot(K(xp - wp), K(x - w)))
      + 1 / (Bp - Ap) * (Ap * (dot(x - w, K(z - w)) * (Ap - Bp) / (2 * zwp) + dot(x - w, K(x - z)) * (Ap - Bp) / (4 * zwp)
                               + dot(xp - wp, K(z - wp)) * (A - B) / (2 * zw) + dot(xp - wp, K(xp - z)) * (A - B) / (4 * zw))
                         - Bp * (dot(x - z, K(z - w)) * (Ap - Bp) / (2 * zwp) - dot(x - z, K(x - w)) * (Ap - Bp) / (4 * zwp)
                                 + dot(xp - z, K(z - wp)) * (A - B) / (2 * zw) - dot(xp - z, K(xp - wp)) * (A - B) / (4 * zw)))
      + sp.Rational(1, 2) * Bp * Ap * (A - B) / (zw * zwp * (Ap - Bp)))
D = Bp * A - B * Ap
S = sp.together(sp.expand(Nc + Nd))
num, den = sp.fraction(S)
num = sp.expand(num)
q, r = sp.div(sp.Poly(num, *X), sp.Poly(sp.expand(D), *X))
print('N_c + N_d = D * Q / den with remainder zero:', r.is_zero)
if r.is_zero:
    Q = sp.factor(q.as_expr() / den)
    print('(N_c+N_d)/D =', Q)
# also: are N_c and N_d themselves free of the poles at A=B and A'=B'?
for nm, N_, P in (('N_c', Nc, A - B), ('N_d', Nd, Ap - Bp)):
    nn, dd = sp.fraction(sp.together(N_))
    print(nm, ': denominator divisible by', P, '->', sp.div(sp.Poly(sp.expand(dd), *X), sp.Poly(sp.expand(P), *X))[1].is_zero,
          '; numerator divisible ->', sp.div(sp.Poly(sp.expand(nn), *X), sp.Poly(sp.expand(P), *X))[1].is_zero)
