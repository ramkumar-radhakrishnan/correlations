"""Checks behind Appendix app:rho3.  For each cancellation block of Evolution_three_rho.tex:
 value with symmetric (classical) charges, (a) for adjoint Wilson lines, (b) for generic real matrices
 in place of U (tests whether only relabelling is used, or also properties of U)."""
import numpy as np, sys
import texeval as te, usertex as ut
from lattice import Lattice
UP = '/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
lat = Lattice(L=3, N=3, seed=3); rng = np.random.default_rng(4)
S, NA = lat.S, lat.NA
INT = ['x', 'y', 'z', "x'", 'w', "w'"]
v = rng.normal(size=(S, NA))
P3 = np.einsum('ua,vb,sc->uavbsc', v, v, v)          # classical (symmetric) charges
blocks = [(l, b) for l, b in ut.live_blocks(UP + 'b89c4477-Evolution_three_rho.tex') if l >= 253]
Uadj = lat.U.copy(); Ugen = rng.normal(size=Uadj.shape)
for name, U in (('adjoint U', Uadj), ('generic matrices', Ugen)):
    lat.U = U
    ev = te.Evaluator(lat, P3=P3)
    out = []
    for l, b in blocks:
        val, mons = ut.evaluate(ev, b, INT)
        scale = max(abs(ev.monomial(c, f, INT, ut.phase_of(b))) for c, f in mons)
        out.append(f'L{l}:{abs(val)/scale:.0e}')
    print(name, ' |block|/max|term| :', ' '.join(out))
