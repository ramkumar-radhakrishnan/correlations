"""Quark channel with an observed gluon, q A -> q gamma g with D_{h/g}, eq. (finalg) of paper.tex, large N_c, Gaussian quadrupole.
With Gamma=-ln S = int d^2kap w(kap)(1-e^{i kap r}) the quadrupole is  Q = S(u)S(u') + int_0^1 ds [S(u)S(u')]^{1-s} T [S(q-q')S(g-g')]^s,
T = int w |e^{i kap q}-e^{i kap g}|^2, and the cross-section becomes a sum of squares (u=q-g, G = gluon momentum before the collision):
  F(L)|A+R3+R4|^2 + int ds d^2b d^2c F_s(b) F_{1+s}(c) w(kap) |M_s|^2 ,  kap=L-b-c, p'=k+q-b,
  A = int d^2G F(k+q+G) R12(G),  M_s = int d^2G R12(G) [F_{1-s}(p'+G-kap) - F_{1-s}(p'+G)],   F_nu = Fourier transform of S^nu.
The splitting singularity G->0 (double parton scattering) is regulated by R12 -> R12 G^2/(G^2+del^2); int_{G<mu} -> pi [ln(mu^2/del^2)-1]."""
import sys
from hadron import *; from bkevol import Evol,X0; from scipy.fft import fht,fhtoffset; from scipy.interpolate import CubicSpline; from scipy.stats import qmc
from gluon import cone,sLOv
class Hank:      # F on a uniform grid in ln l, stored times (l^2+c^2)^2
    def __init__(s,lr,a,c):
        dl=lr[1]-lr[0]; n=len(lr); off=fhtoffset(dl,mu=0.); k=np.exp(off-lr[::-1]); s.u0=np.log(k[0]); s.h=dl; s.c=c; s.n=n; s.t=fht(a*np.exp(lr),dl,0.,offset=off)/k/(2*np.pi)*(k*k+c*c)**2
        i=(np.log(k)<np.log(3e3)); m=np.nonzero(i)[0][-1]; s.t[m:]=s.t[m]                   # 1/l^4 beyond 3 TeV
    def __call__(s,l2): x=np.clip((.5*np.log(l2+1e-300)-s.u0)/s.h,0,s.n-1.001); i=x.astype(np.int64); x=x-i; return (s.t[i]*(1-x)+s.t[i+1]*x)/(l2+s.c**2)**2
def snodes(n=5):
    t,w=comp(np.linspace(0,np.log(100),3),n); return list(zip(1-np.exp(-t),w*np.exp(-t),w))      # s, weight ds, weight dt
class Quad:
    def __init__(d,Nr,lrN):                                   # N(r) on a log grid
        L=np.linspace(np.log(1e-8),np.log(1e9),8192); r=np.exp(L); cs_=CubicSpline(lrN,np.log(np.maximum(Nr,1e-300))); lo=lrN[2]
        lN=np.where(L<lo,cs_(lo)+2*(L-lo),cs_(np.clip(L,lo,lrN[-1]))); G=-np.log1p(-np.minimum(np.exp(lN),1-1e-9))
        i=np.nonzero(G>6)[0][0]; g=CubicSpline(L[i-400:i+1:20],G[i-400:i+1:20]); x0=L[i-10]; x=np.maximum(L-x0,0); G=np.where(L>x0,g(x0)+g(x0,1)*x+max(g(x0,2),0)*x*x/2+.1*x**4,G)   # S<e^-6 there; the last term makes S^nu decay inside the grid for nu=0.01
        d.L=L; d.G=G; d.Q=np.sqrt(2/np.exp(2*np.interp(.5,G,L))); lap=CubicSpline(L[::8],G[::8])(L,2)*np.exp(-2*L); d.W=Hank(L,lap,d.Q); d.T={}
        d.F=d.nu(1.); d.F2=d.nu(2.); d.sn=snodes(); d.sn+=[(.99,.005,.25),(1.,.005,.25)]
        d.tab=[(d.nu(s),d.nu(1+s),d.nu(1-s) if s<1 else None) for s,_,_ in d.sn]
    def wid(d,v): return np.sqrt(2)/np.exp(np.interp(.5/v,d.G,d.L))        # width of F_v
    def nu(d,v): return Hank(d.L,np.exp(-v*d.G),d.wid(v))
    def w(d,k2): return d.W(k2)/(k2+1e-300)
def quad_at(e,Y): i=int(round(Y/(e.Y[1]-e.Y[0]))); return Quad(e.N[i],e.lr)
RES=dict(f=(3,9,16),c=(2,7,8),x=(4,12,32))    # fine, coarse, extra fine: panels, nodes, angles
def Gint(R,cens,Ffun,hi,res='f',rlo=5e-4):       # sum over G of R(G)*Ffun(G), polar patches round cens (arrays N)
    npan,nr,nth=RES[res]; TH=np.exp(2j*np.pi*(np.arange(nth)+.5)/nth); L=np.log(hi/rlo); t,wt=comp(np.linspace(0,1,npan+1),nr); r=rlo*np.exp(L*t); W=(wt*r*r*L)[:,None]*2*np.pi/len(TH)*np.ones(len(TH)); off=(r[:,None]*TH).ravel(); W=W.ravel(); tot=None
    for i,c in enumerate(cens):
        G=c[:,None]+off; dd=[1/(ab2(G-x[:,None])**2+1e-300) for x in cens]; f=Ffun(G)*W*dd[i]/sum(dd); a=R(G); v=np.array([(a[m]*f).sum(1) for m in a]); tot=v if tot is None else tot+v
    return tot
def amp12(z,xi,k,q,dl,part='12'):
    c=lambda a:a[:,None] if isinstance(a,np.ndarray) else a
    def R(G):
        a=R12(c(z),c(xi),c(k),c(q),G); reg=ab2(G)/(ab2(G)+dl*dl)
        if part=='1': b=R2only(c(z),c(xi),c(k),c(q),G); return {m:(a[m]-b[m])*reg for m in a}
        return {m:a[m]*reg for m in a}
    return R
def R2only(z,xi,k,q,G):
    e=1-z-xi; w=1-xi; d2=abs(k)**2/z+abs(q)**2/e-abs(k+q)**2/w; return {(m,s):-xi/ab2(G)*V(m,e,q,w,k+q,z,k)*V(s,w,-G,1,0,xi,G)/d2 for m in HEL for s in HEL}
ph=lambda x,Q: Q*Q/(np.pi*(ab2(x)+Q*Q)**2)
def sph(u,v,Q): return Q*np.sqrt(u/(1-u))*np.exp(2j*np.pi*v)
def slg(u,v,lo,hi): return lo*np.sqrt(np.expm1(u*np.log1p((hi/lo)**2)))*np.exp(2j*np.pi*v)      # density 1/(x^2+lo^2) up to hi
HI=60
def lg(x,lo,hi): a=ab2(x); return (a<hi*hi)/(np.pi*np.log1p((hi/lo)**2)*(a+lo*lo))
PN=np.array([.16,.3,.19,.1,.05,.05,.04,.03,.02,.02,.02,.02])           # probabilities of the s nodes
def elastic(z,xi,k,g,D,dl,mu,R,u,res='f'):
    """F(L)|A+R34|^2 - C_g(mu), integrated over q; u: 3 random numbers"""
    e=1-z-xi; X=xi/(1-z); q0=(1-X)/X*g; qg=k*e/z+0*g; cen=[-k-g,q0,qg]; ch=np.minimum((u[0]*3).astype(int),2); s1=.5*abs(qg); hi=300*np.maximum(abs(g),abs(k)); lo=1e-4*np.minimum(abs(k),mu/X)
    LL=np.log(hi/lo); r=np.where(ch==1,lo*np.exp(LL*u[1]),np.where(ch==0,D.Q,s1)*np.sqrt(u[1]/(1-u[1]))); Qc=np.where(ch==0,D.Q,s1); wr=np.where(ch==1,2*np.pi*r*r*LL,np.pi*(r*r+Qc**2)**2/Qc**2); tot=0.
    for sg in(1,-1):
        q=np.choose(ch,cen)+sg*r*np.exp(2j*np.pi*u[2]); dd=[1/(ab2(q-c)**2+1e-300) for c in cen]; pu=np.choose(ch,dd)/sum(dd); p=k+q
        A=Gint(amp12(z,xi,k,q,dl),[0*q,-xi/(1-z)*k+0*q,-p],lambda G:D.F(ab2(p[:,None]+G)),8*np.max(abs(g))+100,res); B=R34(z,xi,k,q,g); B=np.array([B[m] for m in B])
        f=D.F(ab2(p+g))*(ab2(A+B)).sum(0)*cone(z,e,k,q,R); ok=np.isfinite(f); tot=tot+.5*3*wr*np.where(ok,f*pu,0)
    pre=1/(4*np.pi**2*z)/(4*np.pi**2*xi)/e*CF; K=CF/(2*np.pi**2)*(1+(1-X)**2)/X/(1-z)*sLOv(z,k,g/X,D.F)      # K/kappa^2 * d^2kappa/X^2
    return tot*pre-3*wr*(ch==1)*(r*X<mu)*K/(r*X)**2, K/X**2
def inelastic(z,xi,k,g,D,dl,R,u,part='12',res='f',sc=1.):
    """second term, integrated over q,b,c,s; u: 9 random numbers"""
    e=1-z-xi; N=len(u[0]); pn=PN; nd=np.minimum(np.searchsorted(np.cumsum(pn),u[0]),len(pn)-1); s=np.array([a[0] for a in D.sn])[nd]; ws=np.array([a[1] for a in D.sn])[nd]/pn[nd]
    Qb=np.array([D.wid(a[0]) for a in D.sn])[nd]; Qc=D.Q*np.sqrt(1+s); Q2=D.Q; hi=HI*np.maximum(abs(g),abs(k)); l0,l1=sc*D.Q,sc*.5*dl; P=(.4,.3,.3); ch=np.searchsorted(np.cumsum(P),u[1])
    c=sph(u[2],u[3],Qc); gp=np.where(ch==1,slg(u[2],u[3],l1,hi),g-c); x=np.where(ch==2,slg(u[4],u[5],l1,hi),slg(u[4],u[5],l0,hi)); pp=np.where(ch==2,x,x-gp); kap=pp+gp; c=g-gp
    den=P[0]*ph(c,Qc)*lg(kap,l0,hi)+P[1]*lg(gp,l1,hi)*lg(kap,l0,hi)+P[2]*lg(pp,l1,hi)*ph(c,Qc)
    b0=k+k*e/z-pp; Qv=.5*abs(k)*e/z; sl=np.searchsorted((.4,.7,1.),u[6]); b=np.choose(sl,[sph(u[7],u[8],Qb),sph(u[7],u[8],Q2),b0+sph(u[7],u[8],Qv)]); den=den*(.4*ph(b,Qb)+.3*ph(b,Q2)+.3*ph(b-b0,Qv)); q=pp+b-k
    f=np.zeros(N); cn=cone(z,e,k,q,R)
    for n in range(len(pn)):
        i=np.nonzero((nd==n)&cn&(abs(kap)>1e-4))[0]
        if not len(i): continue
        Fs,Fp,Fm=D.tab[n]; zi,xii,qi,pi_,gi,ki=z[i],xi[i],q[i],pp[i],gp[i],kap[i]; Rf=amp12(zi,xii,k,qi,dl,part)
        if Fm is None: a=Rf(gi[:,None]); b_=Rf(-pi_[:,None]); M=np.array([(a[m]-b_[m])[:,0] for m in a])
        else: M=Gint(Rf,[0*qi,-xii/(1-zi)*k+0*qi,-pi_,gi],lambda G:Fm(ab2(G-gi[:,None]))-Fm(ab2(G+pi_[:,None])),8*np.max(abs(g))+100,res)
        f[i]=Fs(ab2(b[i]))*Fp(ab2(c[i]))*D.w(ab2(ki))*ab2(M).sum(0)
    return np.where(np.isfinite(f),f,0)/den*ws/(4*np.pi**2*z)/(4*np.pi**2*xi)/e*CF
def dps(z,xi,k,g,D,R,u):
    """coefficient of int d^2G/G^2 in C_g^DPS"""
    e=1-z-xi; w=1-xi; b0=k+k*e/z; Qv=.5*abs(k)*e/z; b=np.where(u[0]<.5,sph(u[1],u[2],D.Q),b0+sph(u[1],u[2],Qv)); q=b-k
    return CF/(2*np.pi**2)*(1+w*w)/xi/w*D.F2(ab2(g))*sLOv(z/w,k,q,D.F)*cone(z,e,k,q,R)/(.5*ph(b,D.Q)+.5*ph(b-b0,Qv))
def point(a):
    """returns rows [total, elastic, inelastic-DPS] for each mu; one seed"""
    kt,pt,dphi,yg,yh,rs,mus,mD,R,D,dl,logn,seed=a; k=complex(kt); phh=pt*np.exp(1j*dphi); xga=kt*np.exp(yg)/rs; zm=max(pt*np.exp(yh)/rs/(1-xga),.01); n=2**logn
    U=qmc.Sobol(17,seed=seed).random_base2(logn).T; t=U[0]; zh=zm+(1-zm)*t*t*(3-2*t); wz=(1-zm)*6*t*(1-t); g=phh/zh; xg=pt*np.exp(yh)/rs/zh; x0=xga+xg
    ok=x0<.9995; U=U[:,ok]; ne=int(ok[:n//4].sum()); zh,wz,g,xg,x0=[v[ok] for v in(zh,wz,g,xg,x0)]; t=U[1]; e=(1-x0)*t*t*(3-2*t); we=(1-x0)*6*t*(1-t); x=x0/(1-e); z=xga/x; xi=xg/x; X=xi/(1-z); mu0=kt; E=[];I=[];K=[]
    for j in range(0,len(z),256):
        s=slice(j,min(j+256,ne))                  # the elastic term has a small variance: fine quadrature on the first quarter of the points
        if j<ne: E_,K_=elastic(z[s],xi[s],k,g[s],D,dl,mu0,R,U[2:5,s]); E.append(E_); K.append(K_)
        s=slice(j,j+256); I.append(inelastic(z[s],xi[s],k,g[s],D,dl,R,U[5:14,s],res='c'))
    E,I,K=map(np.concatenate,(E,I,K)); C=dps(z,xi,k,g,D,R,U[14:17]); out=[]
    cst=CF/(2*np.pi)*X/((1-z)*X*X)*sLOv(z,k,g/X,D.F)
    for mu in mus:
        W=AEM*PDF.alphas(mu)*wz/zh**2*we/(1-e)*z*xi*sum(c*PDF.xf(f,np.minimum(x,.9999999),mu) for f,c in FL)*FF.xf(21,zh,mu)/zh
        el=np.zeros(len(z)); el[:ne]=4*(E-2*np.pi*np.log(mu/mu0)*K+cst[:ne]); inn=I-np.pi*(2*np.log(mD*mu/dl)-1)*C; out.append([np.sum(W*v)/n for v in(el+inn,el,inn)])
    return out
def dip(e,kt,pt,rs,zt=.6,yg=4,yh=4): return quad_at(e,np.log(X0*rs/(kt*np.exp(-yg)+pt/zt*np.exp(-yh))))      # zt: typical z_h in x_A
if __name__=='__main__':      # usage: obsgluon.py {dphi|pt|var}; kinematic points of scan.py
    import json; from multiprocessing import Pool; w=sys.argv[1]; e=Evol(9.,dY=.05); J=[]; lab=[]; MU=(1.,.5,2.); LN=14; NS=16
    def add(l,kt,pt,dp,mD=1.,R=.4,dl=.3,zt=.6): m=np.hypot(kt,pt); lab.append(l); J.append((kt,pt,dp,4,4,8800,[c*m for c in MU],mD,R,dip(e,kt,pt,8800,zt),dl,LN))
    if w=='dphi': [add([float(dp)],5,4,dp) for dp in np.linspace(.8,np.pi,12)[[0,1,3,5,7,9,10,11]]]
    if w=='pt': [add([kt,float(dp)],kt,.8*kt,dp) for kt in(3,4,6,8,11,15) for dp in(np.pi,2.4)]
    if w=='var': [add([float(dp),n,v],5,4,dp,**{n:v}) for dp in(np.pi,1.5) for n,v in(('dl',.15),('mD',.5),('mD',2.),('R',.2),('R',.7))]
    if w=='xA': [add([float(dp),'zt',.2],5,4,dp,zt=.2) for dp in(np.pi,1.5)]
    with Pool(4) as P: O=np.array(P.map(point,[a+(s,) for a in J for s in range(NS)],chunksize=1)).reshape(len(J),NS,len(MU),3)
    out=[dict(label=l+[m],H=float(o[:,i,0].mean()),err=float(o[:,i,0].std(ddof=1)/NS**.5),el=float(o[:,i,1].mean()),inel=float(o[:,i,2].mean())) for l,o in zip(lab,O) for i,m in enumerate(MU)]
    json.dump(out,open('out_obsgluon_%s.json'%w,'w'),indent=0)
    for o in out: print(o['label'],'%.4e +- %.1e  el %.3e inel %.3e'%(o['H'],o['err'],o['el'],o['inel']))
