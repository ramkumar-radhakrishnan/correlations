"""V2 of nlo.py against a brute-force 4-dimensional Monte Carlo of the verified amplitudes check_formulas.virt (no Gauss trick)."""
import sys; sys.path.insert(0,'../checks')
from nlo import *; import check_formulas as cf
from multiprocessing import Pool
vec=lambda a:np.array([a.real,a.imag]); z=.4; k=2.1+.4j; q=-1.3+1.1j; D=GBW(2.); y=1-z; l=k+q; P=k-z*l
def job(a):
    xi,which,seed=a; r=np.random.default_rng(seed); w=1-xi; lo=xi<y; n=45000; kv,qv,lv=vec(k),vec(q),vec(l); b,v=cf.lo(z,kv,qv,1); L0=np.conj(b+v); rho2=xi*w*abs(P)**2/(z*y); out=np.empty(n)
    N=['GEA_2','EGA_2'] if lo else ['PAIR_2']; M=['EAG_1']+(['EGA_1'] if lo else ['PAIR_1'])
    c2=-xi/y*kv if lo else -w/z*kv
    f=lambda kick: np.exp(-(lv-kick)@(lv-kick)/2)/(2*np.pi)
    def rad(R0): # log-type radial sampling about a centre: density R0^2/(pi (r^2+R0^2)^2)... with an extra 1/r
        u=r.random(); s=R0*u/(1-u); t=2*np.pi*r.random(); return s*np.array([np.cos(t),np.sin(t)]), R0/(2*np.pi*s*(s+R0)**2)
    den=lambda p,R0: R0/(2*np.pi*np.sqrt(p@p)*(np.sqrt(p@p)+R0)**2)
    for i in range(n):
        if which==0:
            R0=1.5; p,_=rad(R0); lam=p if r.random()<.5 else p+c2; W=1/(.5*den(lam,R0)+.5*den(lam-c2,R0))
            lg=r.normal(size=2); 
            if lo:
                X=cf.virt(z,xi,kv,qv,lam,lv+lg,1); X0=cf.virt(z,xi,kv,qv,lam,xi/y*lv,1); T=sum(X[m] for m in N)-X0['GEA_2']
            else: X=cf.virt(z,xi,kv,qv,lam,0*lv,1,lv,lg); T=X['PAIR_2']
            out[i]=W*(L0@T).real
        else:
            s=r.random(); cc=(xi/y*qv if lo else lv-w/z*kv); tot=0
            # lam'=xi l + r: u=r^2 in (0,2rho2) antithetic about the pole; tail u=2rho2/(1-t)
            th=2*np.pi*r.random(); e_=np.array([np.cos(th),np.sin(th)]); lg=r.normal(size=2)
            def val(u):
                g2=xi*lv+np.sqrt(u)*e_
                # kick lg_=l+lg (Gaussian), lam=g2-kick
                kick=lv+lg; X=cf.virt(z,xi,kv,qv,g2-kick,kick,1); X0=cf.virt(z,xi,kv,qv,g2-xi*lv,xi*lv,1)
                return (L0@(sum(X[m] for m in M)-X0['EAG_1'])).real*np.pi
            if s<.5: t=r.random()**2; u=rho2*t; tot=(val(rho2-u)+val(rho2+u))*rho2*2*np.sqrt(t)/.5
            else:
                t=r.random(); u=2*rho2+6*t/(1-t); tot=val(u)*6/(1-t)**2/.5
            out[i]=tot
    c=2*CF*D.F(abs(l)**2)/(4*np.pi**2*z*y)/(4*np.pi**2); return out.mean()*c,out.var()/n*c*c
if __name__=='__main__':
    with Pool(4) as p:
        R=p.map(job,[(xi,w,s) for xi in(.25,.8) for w in(0,1) for s in range(1,5)],chunksize=1)
    for n,xi in enumerate((.25,.8)):
        r=R[8*n:8*n+8]; m=sum(a[0] for a in r)/4; e=np.sqrt(sum(a[1] for a in r))/4; print('xi=%.2f MC %.4e +- %.1e   quadrature %.4e'%(xi,m,e,V2(z,xi,k,q,D,16,96)))
