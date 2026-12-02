#!/usr/bin/env python3
"""minus / m2: N_c dependence of the dilute Group I constant C (point quark).
Colour projections (ratio to LO) of all rows, for SU(N): Rows I.II (commutator part), I.III, I.V and the parts w1,x1,x2,d1 of
Row I.IV are proportional to N; only the anticommutator parts of Row I.IV with the target on the observed gluon (w2) and on the
source (d2) are not:  P_w2 = N/4 + delta,  P_d2 = -delta,  delta = (N^2-4)/(4N)   (d-symbol part; 5/12 at N=3, 0 at N=2).
Hence  C_N = (N/3) C_3^planar + delta(N) Q,   Q = C_IV[w2]/P_w2 - C_IV[d2]/P_d2  (kinematic integrals per unit colour),
and the non-planar part of C at N=3 is (5/12) Q.  This script computes C_IV[w2], C_IV[d2] (same s-grid, DR in p, and
assembly as ref3_dilute/run4b + dilute2/e3) at the six corners.  usage: m2_nonplanar.py corner [nr nth]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nc_patch            # N from env NC (default 3)
sys.path.insert(0, '/home/user/correlations/nlo_review/paper/notes/scripts/dilute2')
import v4_rowIV as v4, v3c_fast
from e0_points import PTS
from scipy.interpolate import CubicSpline

def G_keys(s, k, l, keys, lam=1.0, mu=1.0, nr=16, nth=48):
    F = lambda p: v4.Rdens(s, p, k, l, keys=keys)
    th0 = np.linspace(0, 2 * np.pi, 33)[:-1]
    cir = np.mean([F(1e-7 * np.array([np.cos(t), np.sin(t)])) * 1e-14 for t in th0])
    cuv = np.mean([F(1e7 * np.array([np.cos(t), np.sin(t)])) * 1e14 for t in th0])
    sp = [np.arctan2(-l[1], -l[0]), np.arctan2(-(k + l)[1], -(k + l)[0]), np.arctan2(-k[1], -k[0])]
    th, wth = v3c_fast.angular_nodes(sp, max(4, nth // 6))
    xr, wr = np.polynomial.legendre.leggauss(nr)
    base = [np.linalg.norm(k), np.linalg.norm(l), np.linalg.norm(k + l)]
    sc = sorted(set(base + [lam] + [np.sqrt(s) * b for b in base] + [np.sqrt(s) * b * f_ for b in base for f_ in (0.3, 3.0)]))
    edges = [1e-6 * sc[0]] + sc + [1e6 * sc[-1]]
    tot = 0.0
    for r0, r1 in zip(edges[:-1], edges[1:]):
        u0, u1 = np.log(r0), np.log(r1)
        for x, w in zip(xr, wr):
            u = 0.5 * (u1 - u0) * x + 0.5 * (u1 + u0); r = np.exp(u)
            sub = (cir if r < lam else cuv) / (r * r)
            acc = sum(wt * (F(np.array([r * np.cos(t), r * np.sin(t)])) - sub) for t, wt in zip(th, wth))
            tot += acc * w * 0.5 * (u1 - u0) * r * r
    fin = tot / (2 * np.pi) ** 2 - (cuv - cir) / (4 * np.pi) * np.log(lam ** 2 / mu ** 2)
    return fin, (cuv - cir) / (4 * np.pi), cir, cuv

def C_IV(name, keys, nr=16, nth=48):
    k = np.array([1.0, 0.0]); l = PTS[name]['l']
    x, w = np.polynomial.legendre.leggauss(20)
    us = list(12 * x) + [-20.0, 20.0]
    sG, pl = [], []
    for u in us:
        s = np.exp(u); fin, pole, cir, cuv = G_keys(s, k, l, keys, nr=nr, nth=nth)
        sG.append(s * fin); pl.append(s * pole)
    sG = np.array(sG); g0, gi = sG[20], sG[21]
    cs = CubicSpline(us[:20], sG[:20])
    C = cs.integrate(-12, 0) - 12 * g0 + cs.integrate(0, 12) - 12 * gi
    return C, g0, gi, pl[0], pl[21]

if __name__ == '__main__':
    name = sys.argv[1]; nr = int(sys.argv[2]) if len(sys.argv) > 2 else 16; nth = int(sys.argv[3]) if len(sys.argv) > 3 else 48
    for keys in (['w2'], ['d2']):
        C, g0, gi, p0, pi_ = C_IV(name, keys, nr, nth)
        print(f"{name} NC={nc_patch.NC} nr={nr} nth={nth} keys={keys[0]} P={v4.P[keys[0]].real:.6f}: C={C:.8f} L-coeff={g0:.8f} V-coeff={gi:.8f} poles(L,V)={p0:.6e},{pi_:.6e}", flush=True)
