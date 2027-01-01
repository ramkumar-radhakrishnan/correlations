"""Incoming-gluon channel g A -> q qbar gamma, one fermion fragments, eq. (finalgl) of paper.tex, large N_c.
All four K functions become (1/2) S S with the SAME two momenta, so that the cross-section is int F(l1) F(l2) |B(k_i;l1,l2)-B(k_i-x_i l;0,0)|^2.
Subtractions: unobserved antiquark || beam (DGLAP, P_qg) and observed quark || beam (double parton scattering).
The unobserved fermion is vetoed in a cone R around the photon (isolation).  For a fermion collinear to the beam the final momentum is
the kick l2, which may point into the cone: the cone is applied in the counterterms too, otherwise the collinear logarithm does not cancel
(the strict cone is not collinear safe; fermions below mu belong to the proton remnant and are not vetoed)."""
import sys
from hadron import *; from bkevol import Evol,X0; from scipy.stats import qmc
def Bsum(z,x,k1,k2,k3,l1):   # h=+1, sum over emitters and time orderings; [gluon pol][photon pol]
    e=1-z-x; ka=k1-l1; kq=ka+k3; rho=k3+x/(1-z)*ka; pt=(e*k3-x*k2)/(1-z); rq=k3-x/(1-e)*kq; pq=(z*k3-x*k1)/(1-e)
    a2,q2=ab2(ka),ab2(kq); g=1/(z*(1-z)**2*ab2(rho)+x*e*a2); gq=1/(e*(1-e)**2*ab2(rq)+x*z*q2)
    u=(1-z)*g*(1/a2); u2=1/(z*(1-z)*a2*ab2(pt)); v=(1-e)*gq/q2; v2=1/(e*(1-e)*q2*ab2(pq)); O={}
    for s in HEL:
        for t in HEL:
            O[s,t]=(-z*((2*z-1+s)*cs(-s,ka)*(2*e+x-t*x)*cs(t,rho*u-pt*u2)-x*e*g*2*(s==1 and t==1))
                    +e*((2*(z+x)-1+s)*cs(-s,kq)*(2*z+x+t*x)*cs(t,rq*v-pq*v2)-x*z*gq*2*(s==-1 and t==-1)))
    return O
def A2(z,x,k1,k2,k3,l1):
    l=k1+k2+k3; a=Bsum(z,x,k1,k2,k3,l1); b=Bsum(z,x,k1-z*l,k2-(1-z-x)*l,k3-x*l,0.); return 2*sum(ab2(a[h]-b[h]) for h in a)
def cone(x,e,k3,k2,R):  # unobserved fermion outside the isolation cone
    dy=np.log(x/abs(k3)*abs(k2)/e); dp=np.angle(k2*np.conj(k3)); return dy*dy+dp*dp>R*R
def npart(z,x): return 1/(4*(2*np.pi)**4*x)
Pqg=lambda x:.5*(x*x+(1-x)**2)
def sLOv(z,k,q,F): l=k+q; return (1+(1-z)**2)/z*z*z*ab2(l)/(ab2(k)*ab2(k-z*l))*F(ab2(l))/(2*np.pi**2)
def kern(z,x,k1,k3,ka,l2,D,mu,R):
    """(real, DGLAP counterterm, DPS counterterm) per d^2kappa d^2l2, without alpha_s"""
    e=1-z-x; k2=l2-ka-k3; p2=-(ka+k3); X=1-e; F2=D.F(ab2(l2)); real_=npart(z,x)*D.F(ab2(k1-ka))*F2*A2(z,x,k1,k2,k3,k1-ka)*cone(x,e,k3,k2,R)
    c1=(ab2(p2)<mu*mu)/ab2(p2)/(2*np.pi**2)*Pqg(X)/X*sLOv(x/X,k3,k1,D.F)*F2*cone(x,e,k3,l2,R)
    q_=l2-k3; c2=(ab2(ka)<mu*mu)/ab2(ka)/(2*np.pi**2)*Pqg(z)/(1-z)*D.F(ab2(k1))*sLOv(x/(1-z),k3,q_,D.F)*cone(x,e,k3,q_,R)
    return real_,c1,c2
def point(a):
    kt,pt,dphi,yg,yh,rs,mu,muD,R,ev,logn,seed=a; k3=complex(kt); ph=pt*np.exp(1j*dphi); als=PDF.alphas(mu); xg=kt*np.exp(yg)/rs; zm=max(pt*np.exp(yh)/rs/(1-xg),.01)
    u=qmc.Sobol(7,seed=seed).random_base2(logn).T
    def map_(t,a,b): return a+(b-a)*t*t*(3-2*t),(b-a)*6*t*(1-t)
    zh,w=map_(u[0],zm,1.); q=ph/zh; xq=pt*np.exp(yh)/rs/zh; x0=xg+xq; ok=x0<.9995; zh,w,q,xq,x0=[v[ok] for v in(zh,w,q,xq,x0)]; u=u[:,ok]; n=2**logn
    e,we=map_(u[1],0.,1-x0); X=x0/(1-e); z=xq/X; x=xg/X
    fl=sum(c*FF.xf(f,zh,mu)/zh for f,c in FL); W=AEM*als*w*we/zh**2/(1-e)*PDF.xf(21,np.minimum(X,.9999999),mu)*x*z*fl
    xA=(kt*np.exp(-yg)+pt*np.exp(-yh)/.6)/rs; D=ev.at(np.log(X0/xA)); Q=max(D.Q,1.)     # dipole at a typical z_h; no large logarithm here
    r2=Q*np.sqrt(u[4]/(1-u[4])); l2=r2*np.exp(2j*np.pi*u[5]); w2=np.pi*(r2*r2+Q*Q)**2/Q**2
    tot=0.; cen=[0j*q,-k3+0j*q,q]; lo,hi=1e-5*min(mu,muD,kt),200*max(kt,pt,Q); ch=(u[6]*3).astype(int)
    c=np.choose(ch,cen); L=np.log(hi/lo); r=lo*np.exp(L*u[2]); g=ch==2; rg=Q*np.sqrt(u[2]/(1-u[2])); wr=np.where(g,np.pi*(rg*rg+Q*Q)**2/Q**2,2*np.pi*r*r*L); r=np.where(g,rg,r)
    for sg in(1,-1):
        ka=c+sg*r*np.exp(2j*np.pi*u[3]); dd=[1/(ab2(ka-y)**2+1e-300) for y in cen]; pu=np.choose(ch,dd)/sum(dd)
        with np.errstate(all='ignore'): R_=kern(z,x,q,k3,ka,l2,D,mu,R)[0]
        # counterterms live in their own channel
        X1=1-e; F2=D.F(ab2(l2)); ct1=(r<mu)/r**2/(2*np.pi**2)*Pqg(X1)/X1*sLOv(x/X1,k3,q,D.F)*F2*cone(x,e,k3,l2,R)*(ch==1)
        q_=l2-k3; ct2=(r<muD)/r**2/(2*np.pi**2)*Pqg(z)/(1-z)*D.F(ab2(q))*sLOv(x/(1-z),k3,q_,D.F)*cone(x,e,k3,q_,R)*(ch==0)
        tot=tot+.5*3*wr*w2*(np.nan_to_num(R_)*pu-ct1-ct2)
    X1=1-e; cst=X1*(1-X1)/(2*np.pi)/X1*sLOv(x/X1,k3,q,D.F)
    return np.sum(W*(tot+cst))/n, np.sum(W*cst)/n
def mean(a,pool,logn=18,ns=8):
    r=np.array(pool.map(point,[a+(logn,s) for s in range(ns)],chunksize=1)); return r[:,0].mean(),r[:,0].std(ddof=1)/ns**.5
if __name__=='__main__':      # usage: gluon.py {conv|dphi|pt|var}; adds to the same kinematic points as scan.py
    import json; from multiprocessing import Pool; w=sys.argv[1]; e=Evol(9.,dY=.05); J=[]; lab=[]
    def add(l,kt,pt,dp,m=1.,mD=1.,R=.4): mu=m*np.hypot(kt,pt); lab.append(l); J.append((kt,pt,dp,4,4,8800,mu,mD*mu,R,e))
    if w=='conv': [add([dp],5,4,dp) for dp in(np.pi,2.4,1.2)]
    if w=='dphi': [add([float(dp),m],5,4,dp,m) for dp in np.linspace(.8,np.pi,12) for m in(.5,1,2)]
    if w=='pt': [add([kt,float(dp),m],kt,.8*kt,dp,m) for kt in(3,4,6,8,11,15) for dp in(np.pi,2.4) for m in(.5,1,2)]
    if w=='var': [add([float(dp),n,v],5,4,dp,**{n:v}) for dp in(np.pi,2.4,1.5) for n,v in(('mD',1.),('mD',.5),('mD',2.),('R',.2),('R',.7))]
    with Pool(4) as p:
        for ln in((15,17,19) if w=='conv' else (18,)):
            O=[mean(a,p,ln) for a in J]
            for l,o in zip(lab,O): print(ln,l,'%.4e +- %.1e'%o)
    if w!='conv': json.dump([dict(label=l,G=float(o[0]),err=float(o[1])) for l,o in zip(lab,O)],open('out_gluon_%s.json'%w,'w'),indent=0)
