"""(1) amplitude vs checks/check_photon_dis.two; (2) both counterterms vs the real integrand in the collinear limits; (3) subtraction vs a cutoff with the analytic logarithm."""
import sys,os
from gluon import *; from multiprocessing import Pool
ns={}; src=open('../checks/check_photon_dis.py').read(); exec(src[:src.index('print("(1)')],ns); vec=lambda a:np.array([a.real,a.imag]); rng=np.random.default_rng(3); dev=0
for _ in range(20):
    z,x=rng.uniform(.1,.45,2); k1,k2,k3,l1=rng.normal(size=4)+1j*rng.normal(size=4); K=ns['kin'](z,x,0.,0.,*map(vec,(k1,k2,k3,l1))); S=0
    for h in(.5,-.5):
        for l in(0,1):
            for r in(0,1): S+=abs(sum(ns['two'](z,x,0.,K,h,h,l,r,p) for p in('ab','aa','qb','qa')))**2
    m=2*sum(abs(v)**2 for v in Bsum(z,x,k1,k2,k3,l1).values()); dev=max(dev,abs(m/S-1))
print('(1) sum |B|^2 vs verified amplitudes: %.0e'%dev)
D=GBW(2.); z,x=.3,.25; k1=1.2+.4j; k3=-.9+.8j; l2=.5-.3j
for d in(1e-2,1e-4):
    f=lambda c:np.mean([[v for v in kern(z,x,k1,k3,c+d*np.exp(1j*t),l2,D,5.,0.)] for t in 2*np.pi*np.arange(16)/16],0); a=f(-k3); b=f(0)
    print('(2) distance %.0e: real/DGLAP term %.5f  real/DPS term %.5f'%(d,a[0]/a[1],b[0]/b[2]))
def cut(a):   # fixed z,x,k1,k3: cutoff delta on both collinear regions, log added analytically; plain mixture sampling
    sd,dl=a; r=np.random.default_rng(sd); n=1500000; mu=2.; k=lambda Q:Q*np.sqrt((lambda u:u/(1-u))(r.random(n)))*np.exp(2j*np.pi*r.random(n)); dn=lambda p,Q:Q*Q/(np.pi*(ab2(p)+Q*Q)**2)
    l2=k(1.4); L=np.log(1e3/dl); s=dl*np.exp(L*r.random(n))*np.exp(2j*np.pi*r.random(n)); ch=r.integers(0,3,n); ka=np.where(ch==0,s,np.where(ch==1,s-k3,k1+k(1.4)))
    lg=lambda p:(abs(p)>dl)*(abs(p)<1e3)/(2*np.pi*L*ab2(p)); den=(lg(ka)+lg(ka+k3)+dn(ka-k1,1.4))/3*dn(l2,1.4); R,_,_=kern(z,x,k1,k3,ka,l2,D,mu,.4)
    R=R*(abs(ka)>dl)*(abs(ka+k3)>dl)/den; q_=l2-k3; e=1-z-x; X=1-e
    c=2*np.pi*np.log(mu/dl)/(2*np.pi**2)*(Pqg(X)/X*sLO(x/X,k3,k1,D.F)*cone(x,e,k3,l2,.4)*D.F(ab2(l2))/dn(l2,1.4)+Pqg(z)/(1-z)*D.F(ab2(k1))*sLOv(x/(1-z),k3,q_,D.F)*cone(x,e,k3,q_,.4)/dn(l2,1.4))
    return np.mean(R-c),np.var(R-c)/n
def sub(sd):
    r=np.random.default_rng(sd); n=1500000; mu=2.; u=r.random((5,n)); Q=1.4; l2=Q*np.sqrt(u[0]/(1-u[0]))*np.exp(2j*np.pi*u[1]); w2=np.pi*(ab2(l2)+Q*Q)**2/Q**2; cen=[0j,-k3,k1]; tot=0; lo=1e-5; L=np.log(1e3/lo)
    for i in range(3):
        rr=lo*np.exp(L*u[2]) if i<2 else Q*np.sqrt(u[2]/(1-u[2])); wr=2*np.pi*rr**2*L if i<2 else np.pi*(rr*rr+Q*Q)**2/Q**2
        for sg in(1,-1):
            ka=cen[i]+sg*rr*np.exp(2j*np.pi*u[3]); R,c1,c2=kern(z,x,k1,k3,ka,l2,D,mu,.4); tot=tot+.5*wr*w2*(R*pou(ka,cen,i)-(c2 if i==0 else c1 if i==1 else 0))
    return tot.mean(),tot.var()/n
if __name__=='__main__':
    print('    (2) and (3) with the isolation cone R=0.4')
    with Pool(4) as p:
        for lab,f,A in(('subtraction',sub,range(4)),('cutoff 0.02',cut,[(s,.02) for s in range(4)]),('cutoff 0.005',cut,[(s+9,.005) for s in range(4)])):
            r=np.array(p.map(f,A)); print('(3) %-13s %.5e +- %.1e'%(lab,r[:,0].mean(),np.sqrt(r[:,1].sum())/4))
