"""Running-coupling BK (Balitsky prescription), initial condition MV^e of Lappi and Mantysaari (arXiv:1309.6963) at x=0.01, for lead at small impact parameter (factor 3.4)."""
import numpy as np
from nlo import comp, j0, j1, ab2, NC
from scipy.interpolate import CubicSpline
LAM=.241; C2=7.2; EC=18.9; X0=.01
def als(r,fix=None):
    if fix: return fix+0*r
    return np.minimum(.7,12*np.pi/(27*np.log(np.maximum(4*C2/(r*r*LAM**2),1.0001))))
def S0(r,Q0=.060*3.4,ec=EC): return np.exp(-r*r*Q0/4*np.log(1/(r*LAM)+ec*np.e))
class Evol:
    def __init__(s,Ymax=8.,dY=.1,fix=None,init=S0,n=260,nu=36,na=24):
        s.lr=np.linspace(np.log(1e-5),np.log(60),n); r=np.exp(s.lr); s.h=s.lr[1]-s.lr[0]
        a=np.pi*(np.arange(na)+.5)/na; W=[];I1=[];I2=[]
        for R in r:          # polar about one end, partition of unity instead of the half plane, factor 2
            u,w=comp(np.linspace(-9,max(np.log(80/R),1)+1,nu//4*3+1),6); x=np.exp(u)[:,None]*np.exp(1j*a)*R; d1=abs(x); d2=abs(x-R)
            pu=d2**2/(d1**2+d2**2); a1,a2=als(d1,fix),als(d2,fix); K=R*R/(d1*d2)**2+(a1/a2-1)/d1**2+(a2/a1-1)/d2**2
            W.append((2*NC/(2*np.pi**2)*als(np.array(R),fix)*K*pu*(w*np.exp(2*u))[:,None]*R*R*2*np.pi/na).ravel()); I1.append(d1.ravel()); I2.append(d2.ravel())
        s.W=np.array(W); ix=lambda d:(np.clip((np.log(d)-s.lr[0])/s.h,0,n-1.000001))
        s.I=[ix(np.array(I)) for I in(I1,I2)]; N=1-init(r); s.Y=[0.]; s.N=[N]
        while s.Y[-1]<Ymax-1e-9:
            k1=s.rhs(N); N=N+dY*s.rhs(N+dY/2*k1); s.N.append(N); s.Y.append(s.Y[-1]+dY)
        s.Y=np.array(s.Y); s.N=np.array(s.N)
        # Hankel tables f(l)=F, q(b)=enclosed
        s.u=np.linspace(np.log(1e-3),np.log(60),900); l=np.exp(s.u); rr,wr=comp(np.linspace(0,16,501),8); J0=j0(np.outer(l,rr))*wr*rr/(2*np.pi); J1=j1(np.outer(l,rr))*wr*l[:,None]
        Sr=np.array([s.S(rr,i) for i in range(len(s.Y))]).T; s.f=(J0@Sr).T; s.q=(J1@Sr).T
    def rhs(s,N):
        L=np.log(np.maximum(N,1e-300))          # N ~ r^2 at small r: interpolate ln N linearly in ln r
        def g(t): i=t.astype(int); t=t-i; return np.exp(L[i]*(1-t)+L[i+1]*t)
        a,b=g(s.I[0]),g(s.I[1]); return (s.W*(a+b-a*b-N[:,None])).sum(1)
    def S(s,r,i): return 1-np.clip(np.exp(CubicSpline(s.lr,np.log(np.maximum(s.N[i],1e-300)))(np.log(np.maximum(r,1.1e-5)))),0,1)
    def at(s,Y): return Dip(s,min(max(Y,0),s.Y[-1]))
class Dip:
    def __init__(d,e,Y):
        t=Y/(e.Y[1]-e.Y[0]); i=min(int(t),len(e.Y)-2); t-=i; d.u=e.u; d.f=(1-t)*e.f[i]+t*e.f[i+1]; d.q=(1-t)*e.q[i]+t*e.q[i+1]; d.q=d.q; d.fr=d.f[-1]
        d.Q=np.exp(np.interp(.5,d.q,d.u)); d.lm=np.exp(d.u[-1])
    def F(d,l2): u=.5*np.log(l2+1e-300); return np.where(u>d.u[-1],d.fr*(d.lm**2/(l2+1e-300))**2,np.interp(u,d.u,d.f))
    def C(d,b):
        b2=ab2(b)+1e-300; u=.5*np.log(b2); return b*np.where(u<d.u[0],np.pi*d.f[0],np.where(u>d.u[-1],1-(1-d.q[-1])*d.lm**2/b2,np.interp(u,d.u,d.q)))/np.where(u<d.u[0],1.,b2)
if __name__=='__main__':
    import time; from nlo import GBW,bk
    t=time.time(); g=Evol(.02,.01,fix=1.,init=lambda r:np.exp(-r*r/2)); D=GBW(2.)
    for l in(.5,1.5811,3.): print('fixed-coupling dF/dY /F at l=%.2f: solver %.4f  independent %.4f'%(l,(g.at(.02).F(l*l)-g.at(0).F(l*l))/.02/g.at(.01).F(l*l),bk(D,l)))
    t=time.time(); e=Evol(); print('rcBK %.1fs'%(time.time()-t))
    for Y in(0,2,4,6,8): d=e.at(Y); r=np.linspace(.05,12,4000); print('Y=%g  Q_s(S=e^-1/2)^2=%.3f GeV^2  norm q(60)=%.4f  F(1,5,20,50)='%(Y,2/r[np.argmax(e.S(r,int(round(Y/.1)))<np.exp(-.5))]**2,d.q[-1]),[ '%.3g'%d.F(np.array(x*x)) for x in(1.,5.,20.,50.)])
