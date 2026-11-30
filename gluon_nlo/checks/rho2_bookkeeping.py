"""rho^2 bookkeeping of the ln(k+/Lambda) terms (Evolution_JIMWLK__terms.tex):
   ordered rho^3 terms (Evolution_three_rho.tex)  ==  'From three rho's' rho^2 blocks ?
   genuine + from 3 rho's + from 4 rho's          ==  JIMWLK contribution  ==  -H O_LO ?"""
import sys, numpy as np
import texeval as te, usertex as ut
from lattice import Lattice
src = open('rho3_user_cancel.py').read()
exec(src[src.index('UP = '):src.index('for name, (rho, sing) in cases.items():')])
INT3 = ['x', 'y', 'z', "x'", 'w', "w'"]; INT2 = ['x', "x'", 'z', 'w', "w'"]
B3 = [(l, b) for l, b in ut.live_blocks(UP + 'b89c4477-Evolution_three_rho.tex') if 178 <= l < 253]
BJ = ut.live_blocks(UP + '7f57826b-Evolution_JIMWLK__terms.tex')
gen = [(l, b) for l, b in BJ if l < 228]
from4 = [(l, b) for l, b in BJ if 228 <= l < 285]
from3 = [(l, b) for l, b in BJ if 285 <= l < 655]
final = [(l, b) for l, b in BJ if l in (656, 687)]
fsum = [(l, b) for l, b in BJ if l == 708]
_cj = open('check_jimwlk.py').read()
exec(_cj[_cj.index('def lo_G'):_cj.index('for N in (2, 3):')])
cases = {'dipole (singlet)': (charges([1, 4], ['q','qb']), True), 'q qb q qb (singlet)': (charges([0, 2, 5, 7], ['q','qb','q','qb']), True), 'baryon (singlet)': (charges([1, 4, 6], 'qqq'), True)}
PH2 = [("w'", 1), ('w', -1)]
def val(ev, blks, integ):
    out = 0
    for l, b in blks:
        v, m = ut.evaluate(ev, b, integ); out += v
    return out
for name, (rho, sing) in cases.items():
    if rho is None: continue
    psi = state(rho, sing)
    P2, P3 = correlators(rho, psi)
    ev = te.Evaluator(lat, P2=P2, P3=P3)
    r3 = val(ev, B3, INT3)
    v_gen, v_f4, v_f3 = val(ev, gen, INT2), val(ev, from4, INT2), val(ev, from3, INT2)
    v_fin, v_sum = val(ev, final, INT2), val(ev, fsum, INT2)
    # -H O_LO in both phase conventions (P2 as is: amplitude at w; swapped: amplitude at w')
    mh1 = minus_H_on_LO(lat, P2)
    P2s = np.einsum('uavb->vbua', P2)
    lat.ph = lat.ph.conj(); mh2 = minus_H_on_LO(lat, P2s); lat.ph = lat.ph.conj()
    print('====', name)
    print(f'  ordered rho^3 terms (3rho file)  : {r3:+.8e}')
    print(f'  From three rho\'s (rho^2)         : {v_f3:+.8e}')
    print(f'  From 4 rho\'s (rho^2)             : {v_f4:+.8e}')
    print(f'  genuine (rho^2)                  : {v_gen:+.8e}')
    print(f'  genuine + from4 + from3          : {v_gen+v_f4+v_f3:+.8e}')
    print(f'  JIMWLK contribution N1+N2 / sum  : {v_fin:+.8e} / {v_sum:+.8e}')
    print(f'  -H O_LO  (conv. A / conv. B)     : {mh1:+.8e} / {mh2:+.8e}')
