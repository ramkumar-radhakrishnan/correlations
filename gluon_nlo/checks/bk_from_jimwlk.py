"""eq:JIMWLKsinglet == sum over the four adjoint dipoles of O_LO of the BK form of H_JIMWLK.
O_LO(x,y;w,w') = Tr[U^dag(x)U(y)] - Tr[U^dag(x)U(w')] - Tr[U^dag(w)U(y)] + Tr[U^dag(w)U(w')]
-H Tr[U^dag(a)U(b)] = (alpha_s/pi^2) int_z K_D(a,b,z) [c^{ef}(z) Tr(U^dag(a) T^e U(b) T^f) - Nc Tr(U^dag(a) U(b))]"""
import re, numpy as np
import texeval as te
from lattice import Lattice
exec(open('jimwlk_singlet_file_check.py').read().split('INT = ')[0])
lat = Lattice(L=3, N=3, seed=5)
U, T, KK, KV, ph, Nc = lat.U, lat.T, lat.KK, lat.KV, lat.ph, lat.N
c = np.einsum('zba,ebc,zcd,fda->zef', U, T, U, T).real / Nc          # U^T T^e U = c^{ef} T^f
Kd = np.einsum('aaz->az', KK); KD = Kd[:, None, :] + Kd[None, :, :] - 2 * KK
tr = np.einsum('aki,bki->ab', U, U)                                  # Tr[U^dag(a) U(b)]  (adjoint, real)
trT = np.einsum('aki,ekl,blm,fmi->abef', U, T, U, T)                 # Tr[U^dag(a) T^e U(b) T^f]
BK = 2 * (np.einsum('abz,zef,abef->ab', KD, c, trT) - Nc * np.einsum('abz,ab->ab', KD, tr))  # 2*K_D[...] (alpha_s/2pi^2 stripped)
E = np.einsum('w,v->wv', ph, ph.conj()); KP = np.einsum('xwi,yvi->xywv', KV, KV)
S = lat.S
def OLO_of(A):
    """A evaluated on O_LO(x,y;w,w') = A(x,y) - A(x,w') - A(w,y) + A(w,w'), as an array [x,y,w,w']."""
    return (A[:, :, None, None] - A[:, None, None, :] - A.T[None, :, :, None] + A[None, None, :, :])
code = open('rho3_user_cancel.py').read(); ns = {}
exec(code[code.index('def charges'):code.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': lat.NA, 'rng': np.random.default_rng(2)}, ns)
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('baryon', [1, 4, 6], 'qqq')):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    n = np.einsum('xfyf->xy', P2)
    bk = np.einsum('wv,xywv,xy,xywv->', E, KP, n, OLO_of(BK))
    paper = te.Evaluator(lat, P2=P2).total(mine, ['x', 'y', 'z', 'w', "w'"], [('w', 1), ("w'", -1)])
    print(f'{kind}: BK applied to the four dipoles = {bk.real:+.10e}   eq:JIMWLKsinglet = {paper.real:+.10e}')
