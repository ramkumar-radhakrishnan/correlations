"""The formulas exactly as printed in the note, against the Dirac-spinor engine lcpt.py; and the small-xi limit."""
import warnings; warnings.filterwarnings('ignore')
from lcpt import *
ep=np.array([[0,1],[-1,0]]); d2=np.eye(2)
def V(p2,k2,p1,k1,p,k,h):      # eq. (vertex): vector index i of the boson
    return np.sqrt(p1*p2)*(2*k/p-k2/p2-k1/p1-1j*h*ep@(k1/p1-k2/p2))
J=lambda h:d2+1j*h*ep          # sigma^i sigma^j between helicity-h spinors
def lo(z,k,q,h):
    y=1-z; l=k+q; P=k-z*l
    return V(y,-k,1,ZERO,z,k,h)/(-k@k/(z*y)), V(y,q,1,l,z,k,h)/(P@P/(z*y))
def real(z,x,k,q,g_,l1,l2,h):  # tensors [photon i, gluon j]
    e=1-z-x; y=1-z; w=1-x; G=g_-l2; Q=q-l1; o=np.outer; r={}
    D3=-(k@k/z+G@G/x+Q@Q/e); s=np.sqrt(e)
    r['UVt_1']=(o(V(e,Q,w,-G,z,k,h),V(w,-G,1,ZERO,x,G,h))/w/(-G@G/(x*w))+s/w*J(h)
               +o(V(y,-k,1,ZERO,z,k,h),V(e,Q,y,-k,x,G,h)).reshape(2,2)/y/(-k@k/(z*y))+s/y*J(h).T)/D3
    E=k@k/z+g_@g_/x+q@q/e; L=k+q+g_
    r['UVt_2']=o(V(e,q,w,k+q,z,k,h),V(w,-G,1,ZERO,x,G,h))/w/(-G@G/(x*w))/(E-g_@g_/x-(k+q)@(k+q)/w)
    r['tV_1']=o(V(y,-k,1,ZERO,z,k,h),V(e,q,y,g_+q,x,g_,h))/y/(-k@k/(z*y))/(E-k@k/z-(g_+q)@(g_+q)/y)
    r['tV_2']=(o(V(e,q,w,k+q,z,k,h),V(w,k+q,1,L,x,g_,h))/w/(E-g_@g_/x-(k+q)@(k+q)/w)+s/w*J(h)
              +o(V(y,g_+q,1,L,z,k,h),V(e,q,y,g_+q,x,g_,h))/y/(E-k@k/z-(g_+q)@(g_+q)/y)+s/y*J(h).T)/(E-L@L)
    return r
def virt(z,x,k,q,lam,lg,h,kq=ZERO,ka=ZERO): # crossing graphs, vector index of the photon; lg = gluon kick
    y=1-z; w=1-x; l=k+q; g2=lam+lg; E=k@k/z+q@q/y; r={}; o=np.outer; D1=-lam@lam/(x*w); em=V(w,-lam,1,ZERO,x,lam,h)
    # EAG_1
    A=np.conj(V(w,l-g2,1,l,x,g2,h)); r['EAG_1']=(V(y,q,1,l,z,k,h)*(A@em)/(E-l@l)+np.sqrt(y*w)*J(h)@em)/w/D1/(E-g2@g2/x-(l-g2)@(l-g2)/w)
    if x<y:
        e=y-x; Q=q-g2; Dg=E-k@k/z-g2@g2/x-Q@Q/e; Db=-k@k/(z*y); D3=-(k@k/z+lam@lam/x+(k+lam)@(k+lam)/e)
        A=np.conj(V(e,Q,y,q,x,g2,h))
        r['GEA_2']=(V(y,-k,1,ZERO,z,k,h)*(A@V(e,-k-lam,y,-k,x,lam,h))/(y*Db)+np.sqrt(e)/y*J(h).T@A)/e/D3/Dg
        r['EGA_2']=(V(e,-k-lam,w,-lam,z,k,h)*(A@em)/w/D1+np.sqrt(e)/w*J(h)@A)/e/D3/Dg
        q1=l-g2; r['EGA_1']=(V(e,Q,w,q1,z,k,h)*(A@em)/e/Dg+np.sqrt(y*w)/e*(J(h).T@em))/w/D1/(E-g2@g2/x-q1@q1/w)
    else:
        a=x-y; Dg0=D1; q1=l-g2; qb=g2-q; Dg=E-g2@g2/x-q1@q1/w; Dp=E-q1@q1/w-q@q/y-qb@qb/a
        pr=pair(y,q,a,qb,x,g2,h)
        r['PAIR_1']=(-(pr@em)*ann(a,qb,w,q1,z,k,h)/(a*Dp)-np.sqrt(y*w)/a*(J(h).T@em))/w/Dg0/Dg
        qf=q-kq; qb0=lam-qf; qb=qb0+ka; q1=k-qb; Db=-(lam@lam/w+qf@qf/y+qb0@qb0/a); Da=E-q1@q1/w-q@q/y-qb@qb/a
        r['PAIR_2']=-ann(a,qb,w,q1,z,k,h)*((pair(y,qf,a,qb0,x,lam,h)@em)/D1+4*np.sqrt(y*a*w)/x)/(a*w)/Db/Da
    return r
def pair(p2,k2,a,ka,p,k,h):    # g -> q(p2,k2) qbar(a,ka)
    return np.sqrt(p2*a)*(2*k/p-k2/p2-ka/a-1j*h*ep@(ka/a-k2/p2))
def ann(a,ka,p1,k1,p,k,h):     # q(p1,k1) qbar(a,ka) -> photon
    return np.sqrt(p1*a)*(2*k/p-ka/a-k1/p1-1j*h*ep@(k1/p1-ka/a))
if __name__=='__main__':
    rng=np.random.default_rng(6); dev={}
    def cmp(n,a,b): dev[n]=max(dev.get(n,0),abs(a-b)/(abs(b)+1e-9))
    for _ in range(6):
        z=rng.uniform(.2,.6); k,q,g_,l1,l2,lam,kq,ka=rng.normal(size=(8,2)); y=1-z
        for h in(1,-1):
            for hk in(1,-1):
                ek=pol(hk).conj(); a=LO(z,k,q,h,hk); b=lo(z,k,q,h)
                for i in(0,1): cmp('LO',ek@b[i],a[i])
                x=.4*y; q_=q; tot=k+q+g_; lg=l1; R=REAL(z,x,k,q,g_,l1,tot-l1,h,hk,1); F=real(z,x,k,q,g_,l1,tot-l1,h)
                for m in R: cmp(m,ek@F[m]@pol(1).conj(),R[m]); 
                R=REAL(z,x,k,q,g_,l1,tot-l1,h,hk,-1)
                for m in R: cmp(m,ek@F[m]@pol(-1).conj(),R[m])
                for x in(.4*y,y+.4*z):
                    R=VIRT(z,x,k,q,lam,h,hk,kg=l2,kq=kq,ka=ka,Pin=1e-300); F=virt(z,x,k,q,lam,l2,h,kq,ka)
                    for m in F: cmp(m,ek@F[m],R[m])
    print('formula vs engine, max relative deviation:',{m:'%.0e'%v for m,v in dev.items()})
    z=.35; k,q,lam,lg=rng.normal(size=(4,2)); x=1e-7; F=virt(z,x,k,q,lam,lg,1); g2=lam+lg; b,v=lo(z,k,q,1); E=4*(lam@g2)/((lam@lam)*(g2@g2))
    print('soft crossing graphs / [LO x 4 lam.lam\'/(lam^2 lam\'^2)]:',np.round(F['GEA_2']/b/E,5),np.round(F['EAG_1']/v/E,5),' EGA:',np.abs(F['EGA_1']).max()/abs(E),np.abs(F['EGA_2']).max()/abs(E))
