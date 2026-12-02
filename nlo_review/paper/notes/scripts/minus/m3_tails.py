#!/usr/bin/env python3
"""minus / m3: large- and small-|p| behaviour, at fixed s, of the target-side integrand of Rows I.III+I.IV+I.V (resolved)
(e7d/e8 functions: tau(p) = lim_{s->0} s F(s,p), per d^2p/(2pi)^2, ratio to LO), and of Row I.IV alone for SU(2), SU(3).
Row I.I for a point quark: {N_2, L} = 2 N_2 L,  N_2 = -(g^2 C_F/8pi^3) ln(vee/Lambda) int d^2p/p^2  ->  contribution to
Group I/LO per ds/s per d^2p/(2pi)^2:  -(2 C_F/pi)/p^2  for all s and p (scaleless, zero in DR)."""
import sys, os, io, contextlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nc_patch
sys.path.insert(0, '/home/user/correlations/nlo_review/paper/notes/scripts/dilute2')
import v4_rowIV as v4
N = nc_patch.NC; CF = (N * N - 1) / (2 * N)
k = np.array([1.0, 0.0]); th = np.linspace(0, 2 * np.pi, 33)[:-1]
print(f"SU({N}): Row I.IV, s*p^2*F_IV averaged over directions; 2C_F/pi = {2*CF/np.pi:.6f}")
for name, l in (('l1', np.array([0.3, 0.7])), ('l2', np.array([-0.5, 0.4]))):
    for s in (1e-3, 0.3, 30.0):
        uv = np.mean([s * 1e14 * v4.Rdens(s, 1e7 * np.array([np.cos(t), np.sin(t)]), k, l) for t in th])
        ir = np.mean([s * 1e-14 * v4.Rdens(s, 1e-7 * np.array([np.cos(t), np.sin(t)]), k, l) for t in th])
        print(f"   {name} s={s:g}: UV {uv:.6f}   IR {ir:.6f}")
if N == 3:
    with contextlib.redirect_stdout(io.StringIO()):
        import e8_omega as e8
    from e0_points import PTS
    print("SU(3): tau of Rows III+IV+V (s = 1e-12..1e-9), p^2 tau at |p| = 1e-3 (IR) and 1e4 (UV), six corners:")
    for n in ('a1b1', 'a1b2', 'a2b1', 'a2b2', 'a3b1', 'a3b2'):
        l = PTS[n]['l']
        ir = np.mean([1e-6 * e8.tau3(1e-3 * np.array([np.cos(t), np.sin(t)]), k, l, 1e-12) for t in th[::4]])
        uv = np.mean([1e8 * e8.tau3(1e4 * np.array([np.cos(t), np.sin(t)]), k, l, 1e-9) for t in th[::4]])
        print(f"   {n}: IR {ir:.5f}  UV {uv:.5f}   (+ Row I.I: IR {ir - 2*CF/np.pi:.5f}  UV {uv - 2*CF/np.pi:.5f})")
