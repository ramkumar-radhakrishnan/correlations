"""Observed-quark channel of p A -> gamma h X at NLO: eqs. (finalq)-(CT) of paper.tex at large N_c (C_F -> N_c/2).

Cross-sections are per unit transverse area and with alpha_em e_f^2 taken out.  Transverse vectors are complex numbers.
Quark helicity h=+1 (h=-1 is the mirror image and gives the same).  Index s=+1,-1: helicity of a boson.
Because the dipole F is radially symmetric, int d^2l F(l-b) l/l^2 = b/b^2 * Q(|b|), Q = int_{|l|<|b|} F  (Gauss).
This removes one of the two loop integrations of every graph exactly."""
import numpy as np
from scipy.special import spence, j0, j1
HEL=(1,-1); CF=1.5; NC=3.
gl={}
def GL(n):
    if n not in gl: gl[n]=np.polynomial.legendre.leggauss(n)
    return gl[n]
def seg(a,b,n): t,w=GL(n); return a+(b-a)*(t+1)/2, w*(b-a)/2
def comp(br,n):
    p=[seg(a,b,n) for a,b in zip(br[:-1],br[1:])]; return np.concatenate([q[0] for q in p]),np.concatenate([q[1] for q in p])
ab2=lambda a:a.real**2+a.imag**2 if isinstance(a,np.ndarray) else abs(a)**2

class GBW:
    def __init__(s,Q2): s.Q2=Q2; s.Q=np.sqrt(Q2)
    def F(s,l2): return np.exp(-l2/s.Q2)/(np.pi*s.Q2)
    def C(s,b):  b2=ab2(b)+1e-300; return b*(-np.expm1(-b2/s.Q2)/b2)
    def S(s,r):  return np.exp(-r*r*s.Q2/4)
class Table:
    """any radial dipole S(r)"""
    def __init__(s,S,Q2):
        s.S=S; s.Q2=Q2; s.Q=np.sqrt(Q2); rm=14/s.Q; r,w=comp(np.linspace(0,rm,401),12); Sr=S(r)
        s.u=np.linspace(np.log(1e-4*s.Q),np.log(150*s.Q),2400); l=np.exp(s.u)
        s.f=np.array([np.sum(w*r*j0(a*r)*Sr) for a in l])/(2*np.pi); s.q=np.array([a*np.sum(w*j1(a*r)*Sr) for a in l])
    def F(s,l2): return np.interp(.5*np.log(l2+1e-300),s.u,s.f,right=0.)
    def C(s,b):  b2=ab2(b)+1e-300; u=.5*np.log(b2); return b*np.where(u<s.u[0],np.pi*s.f[0],np.interp(u,s.u,s.q,right=1.)/b2)
def MV(Q2,Lam=.241): return Table(lambda r:np.exp(-r*r*Q2/4*np.log(1/(r*Lam+1e-300)+np.e)/np.log(np.sqrt(Q2)/Lam/np.sqrt(2)+np.e)),Q2)

cs=lambda s,a: (np.conj(a) if s==1 else a)/np.sqrt(2)        # eps*_s . a
def V(s,p2,k2,p1,k1,p,k): return np.sqrt(p1*p2)*cs(s,2*k/p-k2/p2-k1/p1+s*(k1/p1-k2/p2))
def Cp(s,p2,k2,a,ka,p,k): return np.sqrt(p2*a)*cs(-s,2*k/p-k2/p2-ka/a-s*(ka/a-k2/p2))   # eps_s . C (gluon absorbed)
def An(s,a,ka,p1,k1,p,k): return np.sqrt(p1*a)*cs(s,2*k/p-ka/a-k1/p1+s*(k1/p1-ka/a))
tau=lambda l,s: 2.*(l==-1 and s==1)                           # eps*_l^i eps*_s^j tau^{ij}; with the emitted gluon e^j = sum_s eps_s^j (eps*_s.e) use s -> -s
tauT=lambda l,s: 2.*(l==1 and s==-1)

def sLO(z,k,q,F):   # dsigma/dz d2k d2q / (S_perp alpha_em e_f^2)
    l=k+q; return (1+(1-z)**2)/z*z*z*ab2(l)/(ab2(k)*ab2(k-z*l))*F(ab2(l))/(2*np.pi**2)
def psi(z,k,q,s):
    y=1-z; l=k+q; P=k-z*l
    return -V(s,y,-k,1,0,z,k)*z*y/ab2(k)+V(s,y,q,1,l,z,k)*z*y/ab2(P)

def polar(c,rmin,rmax,nr,nt,dens=4.):
    u=np.log(rmax/rmin); n=int(np.ceil(u/dens)); r,w=comp(np.linspace(np.log(rmin),np.log(rmax),n+1),nr); r=np.exp(r)
    th=2*np.pi*(np.arange(nt)+.5)/nt; return c+r[:,None]*np.exp(1j*th),(w*r*r)[:,None]*2*np.pi/nt*np.ones(nt),r
def pou(p,cen,i):   # partition of unity
    d=[1/(ab2(p-c)**2+1e-300) for c in cen]; return d[i]/sum(d)

# ---------- virtual ----------
def V2(z,xi,k,q,D,nr=10,nt=48,probe=False):
    """xi dsigma_V2/dxi, per S_perp and alpha_em e_f^2 alpha_s"""
    y=1-z; w=1-xi; l=k+q; E=abs(k)**2/z+abs(q)**2/y; P=k-z*l; LOc=[np.conj(psi(z,k,q,s)) for s in HEL]; tot=0.
    em=lambda s,v: V(s,w,-v,1,0,xi,v); scale=max(abs(k),abs(q),D.Q); big=400*scale; eta=y-xi; a=-eta; lo=xi<y
    Vl=[V(s,y,-k,1,0,z,k) for s in HEL]; Vv=[V(s,y,q,1,l,z,k) for s in HEL]
    # --- outer variable lambda: C2, B2 (xi<y) or D2 (xi>y)
    def outer(L):
        r=0.
        if lo:
            D1=-ab2(L)/(xi*w); D3=-(abs(k)**2/z+ab2(L)/xi+ab2(k+L)/eta); ka=L+xi/y*k
            f=-(xi*eta/y); Cb=D.C(L+l-xi/y*q); Cc=ka/(ab2(ka)+1e-300)
            A={s:f*np.conj(V(s,eta,-Cb,y,0,xi,Cb)) for s in HEL}; A0={s:f*np.conj(V(s,eta,-Cc,y,0,xi,Cc)) for s in HEL}
            e={s:em(s,L) for s in HEL}; g={s:V(s,eta,-k-L,y,-k,xi,L) for s in HEL}
            for i,m in enumerate(HEL):
                c=sum((-z/abs(k)**2*Vl[i]*g[s]+np.sqrt(eta)/y*tauT(m,s))*(A[s]-A0[s]) for s in HEL)
                b=sum((V(m,eta,-k-L,w,-L,z,k)*e[s]/(w*D1)+np.sqrt(eta)/w*tau(m,s))*A[s] for s in HEL)
                r=r+(LOc[i]*(c+b)).real/(eta) * (1/D3)
        else:
            D1=-ab2(L)/(xi*w); R=L+k; Cb=D.C(R-a/z*k); den=ab2(L)/w+abs(k)**2/y+ab2(R)/a
            T=sum(Cp(s,y,-k,a,R,xi,L)*em(s,L) for s in HEL)/D1+4/xi*np.sqrt(y*a*w)
            for i,m in enumerate(HEL): r=r+(LOc[i]*(-(a*w/z))*An(m,a,Cb,w,-Cb,z,0)*T).real/(a*w*den)
        return r
    cen=[0j,-xi/y*k if lo else -w/z*k]; rm=1e-5*scale*min(1,np.sqrt(xi))
    for i in(0,1):
        p,wt,_=polar(cen[i],rm,big,nr,nt); tot+=np.sum(wt*pou(p,cen,i)*outer(p))
    # --- outer variable lambda': A1, B1 (xi<y) or D1 (xi>y); D_w has a pole on a circle -> principal value
    O=xi*l; W=abs(P)**2/(z*y); rho=np.sqrt(xi*w*W); c=(xi/y*q if lo else l-w/z*k)
    def inner(G):
        kp=G-O; Dw=W-ab2(kp)/(xi*w); Cb=D.C(G-l); Cc=kp/(ab2(kp)+1e-300); Et={s:-xi*w*em(s,Cb) for s in HEL}; E0={s:-xi*w*em(s,Cc) for s in HEL}
        aA={s:np.conj(V(s,w,l-G,1,l,xi,G)) for s in HEL}; r=0.
        if lo: aB={s:np.conj(V(s,eta,q-G,y,q,xi,G)) for s in HEL}; Dg=-y*ab2(G-xi/y*q)/(xi*eta)
        else:  pr={s:Cp(s,y,q,a,G-q,xi,G) for s in HEL}; Dp=-z*ab2(G-l+w/z*k)/(a*w)
        for i,m in enumerate(HEL):
            x=sum((Vv[i]*aA[s]/W+np.sqrt(y*w)*tau(m,-s))*(Et[s]-E0[s]) for s in HEL)
            if lo: vv=V(m,eta,q-G,w,l-G,z,k); x=x+sum((vv*aB[s]/(eta*Dg)+np.sqrt(y*w)/eta*tauT(m,-s))*Et[s] for s in HEL)
            else:  vv=An(m,a,G-q,w,l-G,z,k); x=x-sum((vv*pr[s]/(a*Dp)+np.sqrt(y*w)/a*tauT(m,-s))*Et[s] for s in HEL)
            r=r+(LOc[i]*x).real
        return r/(w*Dw)
    if probe: return outer,inner
    d=abs(c-O); mid=(d+rho)/2; n2=2*nt
    th=2*np.pi*(np.arange(n2)+.5)/n2; u=np.exp(1j*th); b=((c-O)*np.conj(u)).real; R=-b+np.sqrt(b*b+mid**2-d*d)   # disc seen from c
    t,wt=comp(np.array([0,.02,.15,1.]),16); tot+=np.sum(inner(c+(t[:,None]*R)*u)*wt[:,None]*t[:,None]*R*R)*2*np.pi/n2
    t,wt=seg(mid,2*rho-mid,24); tot+=np.sum(inner(O+t[:,None]*u)*(wt*t)[:,None])*2*np.pi/n2
    lr=np.log(big/(2*rho-mid)); t,wt=comp(np.linspace(0,lr,int(np.ceil(lr/1.5))+1),12); t=np.exp(t)*(2*rho-mid)
    tot+=np.sum(inner(O+t[:,None]*u)*(wt*t*t)[:,None])*2*np.pi/n2
    return tot*2*(NC/2)*D.F(abs(l)**2)/(4*np.pi**2*z*y)/(4*np.pi**2)

def Vlog(z,xi,k,q,D,mu2):   # second term of eq. (Vfin): the xi-dependent part of the vertex
    l=k+q; P=k-z*l; A=k/abs(k)**2; B=P/abs(P)**2; f=lambda p:np.log(xi*abs(p)**2/(z*(1-z)*mu2))
    return -(1+(1-z)**2)/z/(2*np.pi**2)*2*CF/np.pi*D.F(abs(l)**2)*((A-B)*np.conj(A*f(k)-B*f(P))).real
def V1(z,k,q,D,mu2,xf):      # eq. (V1) with alpha -> xi_f, pole removed
    l=k+q; P=k-z*l; A=k/abs(k)**2; B=P/abs(P)**2; L=np.log(1-z); c=-2*np.log(xf)-1.5+L
    f=lambda p:(1+(1-z)**2)*(-c*np.log(abs(p)**2/(z*(1-z)*mu2))+np.log(xf)**2-.5*L*L-spence(1-z)+np.pi**2/3-3.5)-z/2
    return D.F(abs(l)**2)/(2*np.pi**2*z)*CF/np.pi*((A-B)*np.conj(A*f(k)-B*f(P))).real

# ---------- real ----------
def R12(z,xi,k,q,G):   # R1+R2, [photon][gluon]
    e=1-z-xi; y=1-z; w=1-xi; g2=ab2(G); D3=-(abs(k)**2/z+g2/xi+ab2(k+G)/e); d2=abs(k)**2/z+abs(q)**2/e-abs(k+q)**2/w; out={}
    vg={s:V(s,w,-G,1,0,xi,G) for s in HEL}; vh={s:V(s,e,-k-G,y,-k,xi,G) for s in HEL}
    for m in HEL:
        a=V(m,e,-k-G,w,-G,z,k); b=V(m,y,-k,1,0,z,k); c=V(m,e,q,w,k+q,z,k)
        for s in HEL:
            out[m,s]=(-xi/g2*a*vg[s]-z/abs(k)**2*b*vh[s]+np.sqrt(e)*(tau(m,s)/w+tauT(m,s)/y))/D3-xi/g2*c*vg[s]/d2
    return out
def R34(z,xi,k,q,g):
    e=1-z-xi; y=1-z; w=1-xi; L=k+q+g; X=xi/y; kap=(1-X)*g-X*q; d3=ab2(kap)/(y*X*(1-X)); dw=abs(k)**2/z+abs(q)**2/e-abs(k+q)**2/w
    EL=abs(k)**2/z+abs(q)**2/e+ab2(g)/xi-ab2(L); out={}
    vj={s:V(s,e,q,y,g+q,xi,g) for s in HEL}; vw={s:V(s,w,k+q,1,L,xi,g) for s in HEL}
    for m in HEL:
        a=V(m,y,-k,1,0,z,k); b=V(m,e,q,w,k+q,z,k); c=V(m,y,g+q,1,L,z,k)
        for s in HEL:
            out[m,s]=-z/abs(k)**2*a*vj[s]/d3+(b*vw[s]/(w*dw)+c*vj[s]/(y*d3)+np.sqrt(e)*(tau(m,s)/w+tauT(m,s)/y))/EL
    return out
def real(z,xi,k,q,D,mu2,nr=10,nt=48):
    """xi*(1-xi-z)-free form: xi * [dsigma_R/dz dxi d2k d2q - C_F - C_I], and the constants of Sigma_C"""
    y=1-z; e=y-xi; X=xi/y; scale=max(abs(k),abs(q),D.Q); mu=np.sqrt(mu2); pk=-(k+q); F=D.F; tot=0.; A={};B={}
    pre=1/(4*np.pi**2*z)/(4*np.pi**2)/e*CF
    for which,fn in((0,R34),(1,R12)):
        c0=X/(1-X)*q if which==0 else 0j; jac=1/(1-X) if which==0 else 1.   # r0 in units of kappa=mu: |g-c0|=mu*jac
        cen=[c0,pk]; rmin=1e-5*min(1,np.sqrt(xi))*min(scale,mu); mid=mu*jac; big=300*scale*max(1,jac)
        amp={(m,s):0. for m in HEL for s in HEL}; sq=0.
        if which==0: lo_=sLO(z,k,q/(1-X),F)*jac*jac/y*CF/(2*np.pi**2)*(1+(1-X)**2)/X*xi
        else: lo_=sLO(z/(1-xi),k,q,F)/(1-xi)*CF/(2*np.pi**2)*(1+(1-xi)**2)
        for i in(0,1):
            if i==0:
                u1=np.log(mid/rmin); r1,w1=comp(np.linspace(-u1,0,int(np.ceil(u1/3))+1),nr); u2=np.log(big/mid); r2,w2=comp(np.linspace(0,u2,int(np.ceil(u2/1.5))+1),nr)
                r=mid*np.exp(np.concatenate([r1,r2])); wr=np.concatenate([w1,w2]); nn=nt
            else: r,wr=comp(np.log(np.array([1e-3,.1,.5,1,2,4,10,40,300]))+np.log(scale if False else D.Q),nr); r=np.exp(r); nn=nt
            th=2*np.pi*(np.arange(nn)+.5)/nn; p=cen[i]+r[:,None]*np.exp(1j*th); R=fn(z,xi,k,q,p)
            wt=(wr*r*r)[:,None]*2*np.pi/nn*pou(p,cen,i)*F(ab2(k+q+p))
            for m in R: amp[m]=amp[m]+np.sum(wt*R[m])
            f=sum(ab2(R[m]) for m in R)*wt*pre
            if i==0: f=f.sum(1); f=f-np.where(r<mid,wr*2*np.pi*lo_/(1 if which else 1)/ (jac*jac)*(1/ (1-X)**2 if which==0 else 1),0)
            sq+=f.sum()
        tot+=sq
        if which==0: B=amp
        else: A=amp
    tot+=pre*2*sum((A[m]*np.conj(B[m])).real for m in A)
    const=CF/(2*np.pi)*(X/(y*(1-X)**2)*sLO(z,k,q/(1-X),F)+xi/(1-xi)*sLO(z/(1-xi),k,q,F))*xi
    return tot,const
def bk(D,l):
    """(d_Y F)/F at momentum l, per alpha_s (fixed-coupling BK, large N_c)"""
    rr,wr=comp(np.linspace(0,10/D.Q,25),8); val=[]
    for r in rr:    # polar about each end of the dipole, half plane each
        a=2*np.pi*(np.arange(96)+.5)/96; u,w=comp(np.linspace(-9,np.log(60/(D.Q*r)+3),20),8); x=np.exp(u)[:,None]*np.exp(1j*a)*r
        half=x.real<r/2; f=r*r/(ab2(x)*ab2(x-r))*(D.S(abs(x))*D.S(abs(x-r))-D.S(r))*half
        # smooth the half-plane edge by the partition 1/x^2 : 1/(r-x)^2
        pu=ab2(x-r)/(ab2(x)+ab2(x-r)); f=r*r/(ab2(x)*ab2(x-r))*(D.S(abs(x))*D.S(abs(x-r))-D.S(r))*pu
        val.append(2*np.sum(f*(w*np.exp(2*u))[:,None])*r*r*2*np.pi/96)
    return NC/(2*np.pi**2)*np.sum(wr*rr*j0(abs(l)*rr)*np.array(val))/(2*np.pi)/D.F(abs(l)**2)
