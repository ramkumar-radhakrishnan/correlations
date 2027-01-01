"""All six loop graphs of nlo.py, pointwise, against the verified amplitudes: a 'dipole' with one fixed momentum kick undoes the Gauss trick."""
import sys; sys.path.insert(0,'../checks')
from nlo import *; import check_formulas as cf
vec=lambda a:np.array([a.real,a.imag]); rng=np.random.default_rng(5); dev=0
class Kick:
    Q=1.
    def __init__(s,k0): s.k0=k0
    def C(s,b): u=b+s.k0; return u/ab2(u)
for n in range(40):
    z=rng.uniform(.2,.7); y=1-z; xi=rng.uniform(0,y) if n%2 else rng.uniform(y,1); w=1-xi; k,q,k0,lam,lp=rng.normal(size=5)+1j*rng.normal(size=5); l=k+q; kv,qv,lv=vec(k),vec(q),vec(l)
    b,v=cf.lo(z,kv,qv,1); L0=np.conj(b+v); o,i=V2(z,xi,k,q,Kick(k0),probe=True); X=lambda la,kick,*a: cf.virt(z,xi,kv,qv,vec(la),vec(kick),1,*a)
    if xi<y: f=X(lam,l+k0); f=f['GEA_2']+f['EGA_2']-X(lam,xi/y*l)['GEA_2']; 
    else: f=cf.virt(z,xi,kv,qv,vec(lam),0*lv,1,lv,vec(k0))['PAIR_2']
    la=lp-l+k0; g=X(la,lp-la); g=g['EAG_1']+g['EGA_1' if xi<y else 'PAIR_1']-X(lp-xi*l,xi*l)['EAG_1']
    for mine,ref in((o(np.array([lam]))[0],(L0@f).real),(i(np.array([lp]))[0],(L0@g).real)): dev=max(dev,abs(mine-ref)/abs(ref))
print('max relative deviation, 40 random points, both xi ranges: %.0e'%dev)
