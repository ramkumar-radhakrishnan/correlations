"""Cancellation of ln^2(alpha).  M^2 = xi k^2/(z(1-z)) is the scale where gluon lifetime = photon formation time.
(1) pointwise, in the region lam^2 ~ M^2 (lam = sqrt(xi) rho): sums of graphs vs the uniform eikonal form.
(2) coincidence limit of X_C: angular average = psi_b * 4/(kappa^2+M^2); X_A: psi_v * 4/(kappa^2-M_P^2).
(3) integrated: the psi_b virtual correction at fixed xi with a Gaussian dipole (large Nc), using the full X_C and X_B2:
    d f/d ln(1/xi) grows like +2 ln(1/xi), the crossing graphs like -2 ln(1/xi), the sum tends to a constant."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from check_formulas import virt,real,lo,V,J,d2
rng=np.random.default_rng(8); z=.35; y=1-z
k=np.array([.9,-.4]); q=np.array([.3,1.1]); l=k+q; P=k-z*l; h=1
b,v=lo(z,k,q,h)
print('(1) max deviation from the eikonal form with lam,lam\' (or g,G) = sqrt(xi)*O(1); single graphs in brackets')
for xi in(1e-4,1e-6,1e-8):
    s=np.sqrt(xi); dev=dict(Xb=0,Xv=0,R12=0,R34=0); one=dict(Xb=0,Xv=0)
    for _ in range(40):
        r1,r2=rng.normal(size=(2,2))*2; F=virt(z,xi,k,q,s*r1,s*(r2-r1),h); E=4*(r1@r2)/((r1@r1)*(r2@r2))/xi
        n=4/np.sqrt((r1@r1)*(r2@r2))/xi
        dev['Xb']=max(dev['Xb'],np.abs(F['GEA_2']+F['EGA_2']-b*E).max()/np.abs(b).max()/n); one['Xb']=max(one['Xb'],np.abs(F['GEA_2']-b*E).max()/np.abs(b).max()/n)
        Dw=abs(P@P/(z*y)-r2@r2)/(P@P/(z*y)+r2@r2)       # distance from the pole of the single graphs
        dev['Xv']=max(dev['Xv'],Dw*np.abs(F['EAG_1']+F['EGA_1']-v*E).max()/np.abs(v).max()/n); one['Xv']=max(one['Xv'],Dw*np.abs(F['EAG_1']-v*E).max()/np.abs(v).max()/n)
        g_=s*r1; G=s*r2; R=real(z,xi,k,q,g_,l+g_-(g_-G),g_-G,h)
        pr=lambda psi,c,p:c*2*np.outer(psi,p)/(p@p)
        dev['R12']=max(dev['R12'],np.abs(R['UVt_1']-pr(b,-1,G)).max()*np.sqrt(G@G),np.abs(R['UVt_2']-pr(v,-1,G)).max()*np.sqrt(G@G))
        dev['R34']=max(dev['R34'],np.abs(R['tV_1']-pr(b,1,g_)).max()*np.sqrt(g_@g_),np.abs(R['tV_2']-pr(v,1,g_)).max()*np.sqrt(g_@g_))
    print('   xi=%.0e'%xi,{m:'%.1e'%x for m,x in dev.items()},'[X_C alone %.2f, X_A alone %.2f]'%(one['Xb'],one['Xv']))
w=0; xi=1e-7
for r in(.3,1.,4.):
    avb=avv=0
    for t in np.arange(64)*np.pi/32+.03:
        kap=np.sqrt(xi)*r*np.array([np.cos(t),np.sin(t)])
        avb=avb+virt(z,xi,k,q,kap-xi/y*k,xi/y*l,h)['GEA_2']/64; avv=avv+virt(z,xi,k,q,kap,xi*l,h)['EAG_1']/64
    w=max(w,np.abs(avb/b*(xi*r*r+xi*(k@k)/(z*y))/4-1).max(),np.abs(avv/v*(xi*r*r-xi*(P@P)/(z*y))/4-1).max())
print('(2) coincidence limits, max rel dev: %.1e'%w)
# ------------------------------------------------- (3) vectorised X_C and X_B2
ep=np.array([[0,1],[-1,0]])
def Vv(p2,k2,p1,k1,p,kk):
    a=2*kk/p-k2/p2-k1/p1; c=k1/p1-k2/p2; return np.sqrt(p1*p2)*(a-1j*h*np.stack([c[...,1],-c[...,0]],-1))
def Xb(xi,lam,lg):
    e=y-xi; w1=1-xi; g2=lam+lg; Q=q-g2; sq=lambda a:(a*a).sum(-1); Kk=np.broadcast_to(k,lam.shape); Z0=np.zeros_like(lam); qq=np.broadcast_to(q,lam.shape)
    D1=-sq(lam)/(xi*w1); D3=-(k@k/z+sq(lam)/xi+sq(k+lam)/e); Dg=q@q/y-sq(g2)/xi-sq(Q)/e; Db=-(k@k)/(z*y)
    A=np.conj(Vv(e,Q,y,qq,xi,g2)); em=Vv(w1,-lam,1,Z0,xi,lam); c=lambda a,b:(a*b).sum(-1)
    XC=(Vv(y,-Kk,1,Z0,z,Kk)*(c(A,Vv(e,-k-lam,y,-Kk,xi,lam))/(y*Db))[:,None]+np.sqrt(e)/y*A@J(h))/(e*D3*Dg)[:,None]
    XB=(Vv(e,-k-lam,w1,-lam,z,Kk)*(c(em,A)/w1/D1)[:,None]+np.sqrt(e)/w1*A@J(h).T)/(e*D3*Dg)[:,None]
    return XC,XB
t1,t2=rng.normal(size=(2,2)); a,c_=Xb(.1,t1[None],t2[None]); F=virt(z,.1,k,q,t1,t2,h); assert max(np.abs(a[0]-F['GEA_2']).max(),np.abs(c_[0]-F['EGA_2']).max())<1e-10
Qs=1.; lo_,hi=1e-7,1e4; n=400000; bs=np.conj(b)/(b@np.conj(b))
def pdf(r): r2=(r*r).sum(-1); return ((r2>lo_**2)&(r2<hi**2))/(2*np.pi*np.log(hi/lo_)*r2)
print('(3) z=.35, Gaussian dipole, |k|^2=mu^2 normalisation; units alpha_s C_F/(2 pi) relative to psi_b')
print('     xi      vertex: 2 ln(1/xi)-2 ln(k^2/(z(1-z)mu^2))   crossing-subtraction (+- MC)      sum')
for xi in(1e-2,1e-3,1e-4,1e-5,1e-6,1e-7):
    acc=[]
    for rep in range(6):
        lg=l-rng.normal(size=(n,2))*Qs/np.sqrt(2)                    # l - l_g distributed as the Gaussian dipole
        r=lo_*(hi/lo_)**rng.random(n); t=2*np.pi*rng.random(n); o=np.stack([r*np.cos(t),r*np.sin(t)],-1)
        ch=rng.random(n)<.5; lam=np.where(ch[:,None],o,o-lg+xi/y*q)
        W=1/(.5*pdf(lam)+.5*pdf(lam+lg-xi/y*q))
        XC,XB=Xb(xi,lam,lg); C0,_=Xb(xi,lam,np.broadcast_to(xi/y*l,lam.shape))
        acc.append(np.mean((((XC+XB-C0)@bs).real)*W)/(2*np.pi))
    m,s=np.mean(acc),np.std(acc)/6**.5; vtx=2*np.log(1/xi)-2*np.log(k@k/(z*y))
    print('   %.0e   %9.4f      %9.4f +- %.4f    %8.4f'%(xi,vtx,m,s,m+vtx))
from scipy.special import exp1
print('   analytic xi->0 value of the sum, -2 <ln(l_g^2/mu^2)>: %.4f'%(-2*(np.log(l@l)+exp1(l@l/Qs**2))))
