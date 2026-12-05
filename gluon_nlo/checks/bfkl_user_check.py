"""Checks of the author's BFKL subsection (eq:BFKLrho, eq:BFKLsinglet, eq:BFKLrhorho, eq:BFKLasLO).
All quantities with g = k+ = 1 and the common factor 1/(2pi)^3 g^4/(16 pi^5) (times 1/(Nc^2-1) for singlet forms)
stripped where stated."""
import numpy as np, re
import texeval as te, usertex as ut
from lattice import Lattice
lat = Lattice(L=3, N=3, seed=3); S, NA, Nc = lat.S, lat.NA, lat.N
src = open('rho3_user_cancel.py').read(); ns = {}
exec(src[src.index('def charges'):src.index('def symmetrise')], {**globals(), 'lat': lat, 'S': S, 'NA': NA, 'rng': np.random.default_rng(5)}, ns)
KV, KK, U, ph = lat.KV, lat.KK, lat.U, lat.ph           # KV[a,b]=K(a-b) vector, KK[a,b,c]=K(a-c).K(b-c)
E = np.einsum('w,v->wv', ph, ph.conj())                 # e^{-ik(w-w')}
D = U[:, None] - U[None, :]                              # D[w,x] = U(w)-U(x)
O = np.einsum('wxab,vyab->xywv', D, D)                   # O_LO(x,y;w,w') = [U(w)-U(x)]^{ab}[U(w')-U(y)]^{ab}
KP = np.einsum('xwi,yvi->xywv', KV, KV)                  # K(x-w).K(y-w')
def LO_singlet(n):     # sum e^{-ik(w-w')} K(x-w).K(y-w') n(x,y) O(x,y;w,w')   (prefactor stripped)
    return np.einsum('wv,xywv,xy,xywv->', E, KP, n, O)
def dndY(n):           # author's eq:BFKLrhorho without the factor -alpha_s Nc/(2pi^2)
    Kd = np.einsum('xxz->xz', KK)
    KD = Kd[:, None, :] + Kd[None, :, :] - 2 * KK         # K_D(x,y,z)
    t1 = np.einsum('xyz,xy->xy', KD, n)
    t2 = -2 * np.diag(np.einsum('zux,zu->x', KK, n)) * 1.0
    A = 2 * np.einsum('yzx->xyz', KK) - np.einsum('zzx->xz', KK)[:, None, :]   # 2K(y,z,x)-K(z,z,x), index [x,y,z]
    t3 = np.einsum('xyz,yz->xy', A, n)
    B = 2 * np.einsum('xzy->xyz', KK) - np.einsum('zzy->yz', KK)[None, :, :]   # 2K(x,z,y)-K(z,z,y)
    t4 = np.einsum('xyz,xz->xy', B, n)
    return t1 + t2 + t3 + t4
def BFKL_singlet(n):   # author's eq:BFKLsinglet, bracket only (prefactor 1/(2pi)^3 g^4/16pi^5 /(Nc^2-1) stripped)
    Kzw = KV.transpose(1, 0, 2)                           # [w,z] -> K(w-z)? KV[a,b]=K(a-b); K(w-z)=KV[w,z]
    t = 0
    t += np.einsum('wv,xywv,xyz,xy,xywv->', E, KP, 2 * Nc * KK, n, O)
    t += np.einsum('wv,xywv,xz,xy,xywv->', E, KP, -Nc * np.einsum('xxz->xz', KK), n, O)
    t += np.einsum('wv,xywv,yz,xy,xywv->', E, KP, -Nc * np.einsum('xxz->xz', KK), n, O)
    t += np.einsum('wv,wvz,xyz,xy,zzwv->', E, KK, 2 * Nc * KK, n, O)
    # K(x-w').K(w-z) K(x,y,z) 2Nc O(z,x;w,w') ;  K(x-w').K(w-z) K(y,y,z) (-Nc) O(z,x;w,w')
    Q1 = np.einsum('xvi,wzi->xvwz', KV, KV)               # K(x-w').K(w-z)
    t += np.einsum('wv,xvwz,xyz,xy,zxwv->', E, Q1, 2 * Nc * KK, n, O)
    t += np.einsum('wv,xvwz,yz,xy,zxwv->', E, Q1, -Nc * np.einsum('xxz->xz', KK), n, O)
    Q2 = np.einsum('xwi,vzi->xwvz', KV, KV)               # K(x-w).K(w'-z)
    t += np.einsum('wv,xwvz,xyz,xy,xzwv->', E, Q2, 2 * Nc * KK, n, O)
    t += np.einsum('wv,xwvz,yz,xy,xzwv->', E, Q2, -Nc * np.einsum('xxz->xz', KK), n, O)
    return t
def my_BFKL(n):        # eq:BFKLresult bracket, without alpha_s/(4pi^4 (Nc^2-1)) * alpha_s Nc/(2pi^2)
    F = np.einsum('wv,xywv,xywv->xy', E, KP, O)           # F_k(x,y)
    M = np.einsum('xxz->xz', KK)[:, None, :] + np.einsum('yyz->yz', KK)[None, :, :] - 2 * KK
    Kd = np.einsum('xxz->xz', KK); Fd = np.diag(F)
    t = -np.einsum('xyz,xy->', M * F[:, :, None], n)
    t += 2 * np.einsum('xyz,z,xy->', KK, Fd, n)
    t -= np.einsum('xyz,xz,xy->', KK, F + F.T, n) + np.einsum('xyz,yz,xy->', KK, F + F.T, n)
    t += 0.5 * np.einsum('xz,yz,xy->', Kd, F + F.T, n) + 0.5 * np.einsum('yz,xz,xy->', Kd, F + F.T, n)
    return t
# the author's rho-form eq:BFKLrho, parsed verbatim (block given in the message, saved to file)
tex = open('/tmp/claude-0/-home-user-correlations/138228ef-c8e1-57db-863f-e807c2602912/scratchpad/bfklrho.tex').read()
body = tex[tex.index(r'\Bigg[') + 6: tex.rindex(r'\Bigg]')]
body = re.sub(r'\\notag|\\\\|&|\\quad', ' ', body)
mons = te.parse('[' + body + ']')
for kind, sites, reps in (('dipole', [1, 4], ['q', 'qb']), ('baryon', [1, 4, 6], 'qqq'), ('qqbqqb', [0, 2, 5, 7], ['q', 'qb', 'q', 'qb'])):
    rho = ns['charges'](sites, reps); psi = ns['state'](rho, True); P2, _ = ns['correlators'](rho, psi)
    n = np.einsum('xfyf->xy', P2).real
    rf = te.Evaluator(lat, P2=P2).total(mons, ['x', "x'", 'z', 'w', "w'"], [('w', 1), ("w'", -1)])
    sg = BFKL_singlet(n) / (Nc**2 - 1)
    lo = -Nc * LO_singlet(dndY(n)) / (Nc**2 - 1)          # LO with n -> dn/dY, times -alpha_s Nc/2pi^2 (g^2 Nc/8pi^3 absorbed)
    mine = Nc * my_BFKL(n) / (Nc**2 - 1)
    print(f'{kind:7s} rho-form {rf.real:+.8e}{rf.imag:+.0e}i | singlet form {sg.real:+.8e} | LO(n->dn/dY) {lo.real:+.8e} | eq:BFKLresult {mine.real:+.8e}')
