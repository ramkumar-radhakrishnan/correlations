"""Finite part of the one-loop q->q gamma vertex correction (gluon not crossing the shock wave) in d=2-2eps transverse
dimensions, MSbar.  W = 0: emission before the shock wave; W = P^2/(z(1-z)) + i0: emission after it.
Result: vertex/LO = alpha_s C_F/(2 pi) * f,  f = 1/2 int_alpha^1 dxi/xi int_0^1 dbeta [...]."""
import numpy as np
from lcpt import g0,g,gp,gm,al,u,pol
g5=1j*g0@g[0]@g[1]@g[2]; sx=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
one=np.eye(2); G0=np.kron(g0,one); GT=[np.kron(g[0],one),np.kron(g[1],one)]+[np.kron(1j*g5,s) for s in sx]; Gp=np.kron(gp,one); Gm=np.kron(gm,one)
sp_=lambda v:np.kron(v,[1,0])
def slT(a): return sum(GT[i]*a[i] for i in range(5))
def on(x,k): return .5*(Gp*(k@k/x)+Gm*x)-slT(k)
def eps(e,k,x): return .5*Gp*(2*(e@k)/x)-slT(e)
def N(z,xi,k,hk,W,lam,d):
    """F*D1*D2 (polynomial in lam), gluon polarisations summed over d transverse directions"""
    y=1-z; w1=1-xi; K=np.array([k[0],k[1],0,0,0]); e=np.zeros(5,complex); e[:2]=pol(hk).conj(); Ek=eps(e,K,z)
    U=sp_(u(1.,np.zeros(2),1)); B=sp_(u(y,-k,1)).conj()@G0; E5=np.eye(5); D1=W-lam@lam/xi-lam@lam/w1; r=0
    if xi<y:
        w2=y-xi; Q=-K-lam; D2=W-k@k/z-lam@lam/xi-Q@Q/w2
        for i in range(d): r+=B@eps(E5[i],lam,xi)@(on(w2,Q)/w2+Gp*D2/(2*w2))@Ek@(on(w1,-lam)/w1+Gp*D1/(2*w1))@eps(E5[i],lam,xi)@U
    else:
        ab=xi-y; qb=lam+K; D2=W-lam@lam/w1-k@k/y-qb@qb/ab; A=-on(ab,qb)/ab-Gp*D2/(2*ab)
        for i in range(d): r+=B@eps(E5[i],lam,xi)@A@Ek@(on(w1,-lam)/w1)@eps(E5[i],lam,xi)@U
        r+=B@Gp@A@Ek@(on(w1,-lam)/w1)@Gp@U*D1/xi
    return r
def born(z,k,hk):
    K=k; e=pol(hk).conj(); E=.5*gp*(2*(e@K)/z)-g[0]*e[0]-g[1]*e[1]; return (u(1-z,-k,1).conj()@g0)@E@u(1.,np.zeros(2),1)
xb,wb=np.polynomial.legendre.leggauss(40); xb=(xb+1)/2; wb=wb/2
def integrand(z,xi,hk,tl,k=np.array([1.,0.]),mu2=1.):
    """0.5*int dbeta[...] at fixed xi for |k|^2; returns (pole coefficient, finite part)"""
    y=1-z; w1=1-xi; W=(k@k)/(z*y) if tl else 0.; c1=1/(xi*w1); m1=-W/c1; K=np.array([k[0],k[1],0,0,0])
    if xi<y: w2=y-xi; c2=1/xi+1/w2; c=-K/w2/c2; M=(k@k/z+k@k/w2-W)/c2-c@c
    else: ab=xi-y; c2=1/w1+1/ab; c=-K/ab/c2; M=(k@k/y+k@k/ab-W)/c2-c@c
    if abs(M)<1e-13: M=0.
    b0=born(z,k,hk); E5=np.eye(5)
    # N is a cubic polynomial along the line lam=beta c: sample exactly
    def lap(b,d):                                     # Laplacian in d dimensions at beta*c: 2 in-plane + (d-2) equivalent extra
        p=b*c; n0=N(z,xi,k,hk,W,p,d); s=lambda i:N(z,xi,k,hk,W,p+E5[i],d)+N(z,xi,k,hk,W,p-E5[i],d)-2*n0
        return s(0)+s(1)+(d-2)*(s(2) if d>2 else 0),n0
    pts=np.array([0,1/3,2/3,1.]); L={d:np.array([lap(b,d)[0] for b in pts]) for d in(2,3,4,5)}; n=np.array([lap(b,2)[1] for b in pts])
    # polynomial in d of degree 2 (checked with d=5)
    d3=L[5]-(L[2]-3*L[3]+3*L[4]); assert np.abs(d3).max()<1e-7*(1+np.abs(L[5]).max()),d3
    dL=-1.5*L[2]+2*L[3]-.5*L[4]                       # derivative at d=2
    V=np.vander(pts,4); pL,pN,pd=[np.linalg.solve(V,v) for v in(L[2],n,dL)]
    a=.6 if tl else 0.; t=xb*xb*(3-2*xb); jac=6*xb*(1-xb); res=0; pole=0
    for sgn in([-1] if tl else [0]):
        be=t+1j*sgn*a*t*(1-t); db=(1+1j*sgn*a*(1-2*t))*jac*wb
        De=be*(1-be)*(c@c)+(1-be)*m1+be*M
        if tl: De=De-1e-300j
        ev=lambda p:np.polyval(p,be)
        res=np.sum(db*(-ev(pL)/4*np.log(De/mu2)-2*ev(pd)/4+ev(pN)/De)); pole=np.sum(db*ev(pL)/4)
    f=.5/(c1*c2)/b0
    return pole*f,res*f
def f(z,hk,tl,al,mu2=1.,n=24):
    """(pole, finite) integrated over dxi/xi from alpha to 1, |P|^2=1"""
    X,Wt=np.polynomial.legendre.leggauss(n); y=1-z; tot=np.zeros(2,complex)
    segs=[(np.log(al),np.log(y/2),'log'),(y/2,y,'end'),(y,(1+y)/2,'beg'),((1+y)/2,1,'end')]
    for a,b,k in segs:
        s=(X+1)/2
        if k=='log': xi=np.exp(a+(b-a)*s); j=(b-a)*np.ones(n)
        elif k=='end': xi=b-(b-a)*(1-s)**2; j=(b-a)*2*(1-s)/xi
        else: xi=a+(b-a)*s**2; j=(b-a)*2*s/xi
        for x_,w_,j_ in zip(xi,Wt/2,j): tot+=w_*j_*np.array(integrand(z,x_,hk,tl,mu2=mu2))
    return tot
