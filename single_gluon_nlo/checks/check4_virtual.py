"""Virtual one-gluon amplitude, two-rho f-type sector.
4a: 'before' block (diagrams A,B,C,I,commutator) against LM (3.101).
4b: after-shock kernel W(k,p): cancellation of the instantaneous double pole and of the singular denominator at p+ -> k+, and the hard/soft limits."""
from common import *
from numpy.polynomial.legendre import leggauss
gx,gw=leggauss(400)
def logint(fn,a,b):       # int_a^b dx fn(x), log-mapped
    la,lb=np.log(a),np.log(b); y=.5*(lb-la)*gx+.5*(lb+la); x=np.exp(y)
    return .5*(lb-la)*sum(w*xx*fn(xx) for w,xx in zip(gw,x))
def before(k,p,de,M):
    q=k-p; r=-q; k2,p2,q2=k@k,p@p,q@q
    A=lambda xi: 2*np.einsum('inl,n,l->i',T(p-xi*k,xi),p,q)/(xi*(1-xi)*p2*q2)
    IA=logint(A,de,.5)+logint(lambda y:A(1-y),de,.5)
    def BCI(l):           # l = zeta-1 >0
        z=1+l; xi=1/z; en=k2+q2/l
        B=4*np.einsum('mil,l,m->i',T(k-xi*p,xi),r,p)/(l*l*z*p2*en)
        I=-2*(l-1)*r/(l*l*z*z*en)
        return B+I-2*(z+1)*p/(z*l*l*p2)
    IB=logint(BCI,de,1)+logint(BCI,1,M-1)
    C=lambda z:-2*(z+1)*p/(z*(z-1)**2*p2)
    IC=logint(C,de,.5)+logint(lambda y:C(1-y),de,.5)
    E=logint(lambda z:-4*k/(z*(p2+z*k2)),de,1)+logint(lambda z:-4*k/(z*(p2+z*k2)),1,M)
    return IA+IB+IC+E
def LM(k,p,de,M):
    q=k-p;k2,p2,q2,kp=k@k,p@p,q@q,k@p; L=np.log
    v=((2-kp/q2)*L(de)+2*p2/q2*L(q2/k2))*k+L(de)*k2/q2*p+((2*p2-2*kp+k2)*k+k2*p)/q2*L(1+(M-1)*k2/q2)-(p2*k+k2*p)/q2*L((M-1)/de)-k*L(M)
    return 2*v/p2
for s in range(3):
    k,p=rng.normal(size=2),rng.normal(size=2)
    for de,M in((1e-5,1e5),(1e-6,1e6)):
        a=before(k,p,de,M)-before(k,k-p,de,M); b=LM(k,p,de,M)-LM(k,k-p,de,M)
        print('4a',s,de,M,' this work',a,' LM(3.101)',b)
def omega(k,p,z):          # rapidity-normalised, units i g^2 f^{bec} rho^c(p-k)/16 pi^3 ; k+=1,p+=z ; [i,n]
    k2,p2=k@k,p@p; d=np.eye(2)
    w=(1+z)*d/(z-1)**2-2*np.outer(k,p)/p2
    if z>1:
        q=p-k; xi=1/z; w=w-2*np.einsum('l,nil->in',q,T(k-xi*p,xi))/(q@q*z*(1-xi))*1.0
    else:
        q=k-p; P=p-z*k; w=w-2*z*np.einsum('l,inl->in',q,T(P,z))/((1-z)*(P@P))
    return w
G=lambda k,p,z: 2*z*omega(k,p,z)/(z*k@k-p@p)
k,p=rng.normal(size=2),rng.normal(size=2); q=p-k
print('4b (zeta-1)G at 1+-: expect -/+ 2/q^2 delta =',2/(q@q))
for e in(1e-2,1e-3,1e-4): print('   ',e,(e*G(k,p,1+e)).round(5).tolist(),(e*G(k,p,1-e)).round(5).tolist())
print('4c hard limit, G vs 4 k_i/k^2 (q_n/q^2-p_n/p^2):',abs(G(k,p,1e6)-4*np.outer(k/(k@k),q/(q@q)-p/(p@p))).max(),'  soft limit G(0):',abs(G(k,p,1e-7)).max())
