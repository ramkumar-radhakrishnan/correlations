import numpy as np
K=lambda u: u/np.dot(u,u)
d=np.dot
rng=np.random.default_rng(1)
y=rng.normal(size=2); a=rng.normal(size=2); x=np.zeros(2)
ts,wt=np.polynomial.legendre.leggauss(40); ts=(ts+1)/2; wt=wt/2
def ker(z,t,comp=True):
    yx=y-x; yz=y-z; xz=x-z; zx=z-x
    pref=1.0/(t*d(yx,yx)+(1-t)*d(yz,yz))
    D=(d(yx,yx)-d(yz,yz))
    T1=t*(1-t)*D/d(xz,xz)*d(a,K(zx))
    T2=(1-t)*d(a,K(zx))*(d(yz,K(xz))+0.5*d(yz,K(yx))-D/(2*d(xz,xz)))
    T3=t*d(a,K(zx))*(d(yx,K(xz))-0.5*d(yx,K(yz))-D/(2*d(xz,xz)))
    T4=d(yx,yx)/d(yz,yz)*(-d(yz,a)/d(xz,xz)+0.5*d(yz,a)*d(K(zx),K(yx)))
    T5=d(yz,yz)/d(yx,yx)*(-d(yx,a)/d(xz,xz)-0.5*d(yx,a)*d(K(zx),K(yz)))
    T6=(-d(yx,K(zx))*d(K(xz),a)+0.5*d(yx,K(zx))*d(K(yz),a)
        -d(yz,K(zx))*d(K(xz),a)-0.5*d(K(yx),a)*d(yz,K(zx)))
    v=pref*(T1+T2+T3+T4+T5+T6)
    if comp: v+=(2-t*(1-t))*d(a,K(yx))*d(yx,K(yz))/d(xz,xz)
    return v
th=np.linspace(0,2*np.pi,400,endpoint=False)
for comp in (False,True):
    print('with compensating term' if comp else 'first term only')
    for r in [1e-1,1e-2,1e-3,1e-4]:
        F=np.mean([sum(w*ker(r*np.array([np.cos(q),np.sin(q)]),t,comp) for t,w in zip(ts,wt)) for q in th])
        print('  r=%.0e  r^2*<kernel>=% .3e   r*<kernel>=% .3e'%(r,r*r*F,r*F))
