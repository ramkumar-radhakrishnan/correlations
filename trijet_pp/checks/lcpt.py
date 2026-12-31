"""Two-component light-cone amplitudes of the paper, momentum space.  Every cascade is i -> a + n, n -> b + c.
  M = 2 g^2 p^+ sqrt(z_quarks) * sum_cascades { Phi1 S3 - Phi2 S2 + (Phi2-Phi1) S1 },
  Phi1 = Nreg f1 + Ninst g,  Phi2 = Nreg f2."""
import numpy as np, itertools
H=(.5,-.5)
def d(a,b): return 1. if a==b else 0.
def e2(a,b): return [[0,1.],[-1.,0]][a][b]
def phi(i,j,l1,l2,u): return d(l1,l2)*((2*u-1)*d(i,j)+2j*e2(i,j)*l1)
def tau(n,m,l,lp,b,c): return d(l,lp)*((2*b+c)*d(n,m)+2j*c*e2(n,m)*l)
def mu(i,a,b): return d(b,-a)*(2*a*d(i,0)-1j*d(i,1))
# numerators of the elementary vertices, as arrays
def Vqqg(b,c,P,m):   # q(l)->q(l',b) g(m,c): [l',l,m]
    s=b+c; return np.array([[[sum(tau(n,r,lp,l,b,c)*P[n] for n in(0,1))+c*c*m/s*mu(r,lp,l) for r in(0,1)] for l in H] for lp in H])
def Vaag(b,c,P,m):   # qbar(l)->qbar(l2,b) g(m,c): [l,l2,m]
    s=b+c; return np.array([[[sum(tau(r,n,l,l2,b,c)*P[n] for n in(0,1))+c*c*m/s*mu(r,l,l2) for r in(0,1)] for l2 in H] for l in H])
def Vgqq(u,k,m):     # g(i)->Q(l1,u) Qbar(l2,1-u), k = relative momentum of the quark: [i,l1,l2]
    return np.array([[[sum(phi(i,j,l1,l2,u)*k[j] for j in(0,1))+m*mu(i,l1,l2) for l2 in H] for l1 in H] for i in(0,1)])
def Vggg(b,c,P):     # g(i)->g(j,b) g(l,c): [i,j,l]
    s=b+c; return np.array([[[s/c*P[l]*d(i,j)+s/b*P[j]*d(i,l)-P[i]*d(j,l) for l in(0,1)] for j in(0,1)] for i in(0,1)])
SS=np.array([[[[d(l,lp)*(d(m,i)+2j*e2(m,i)*lp) for i in(0,1)] for m in(0,1)] for l in H] for lp in H]) # chi'^+ s^m s^i chi : [l',l,m,i]
D2=np.eye(2)
def scales(za,zb,zc,ma,mn,mb,mc,mi):
    s=1-za
    return (s*ma**2+za*mn**2-za*s*mi**2, (zc*mb**2+zb*mc**2)/s-zb*zc*mn**2/s**2)
def fs(za,zb,zc,eps2,om2,K,P):
    s=1-za; A=K@K+eps2; B=P@P+om2; g=1/(za*s*s*B+zb*zc*A)
    return s*g/A, 1/(za*s*A*B), g
# ---- cascades: each returns (a,(b,c), masses(ma,mn,mb,mc,mi), Nreg(K,P), Ninst). helicity/pol index order fixed per channel
def ch_qgg(z,m):      # q(l) -> q(1,l1) g(2,j) g(3,r) ; index [l1,l,j,r]
    z1,z2,z3=z
    def A(K,P):  # 2 first, then 3 from quark: a=2, (b,c)=(1,3)
        return z2*np.einsum('xyr,ylj->xljr',Vqqg(z1,z3,P,m),Vqqg(1-z2,z2,K,m))
    iA=-z1*z2*z3*np.einsum('xlrj->xljr',SS)
    def B(K,P): return z3*np.einsum('xyj,ylr->xljr',Vqqg(z1,z2,P,m),Vqqg(1-z3,z3,K,m))
    iB=-z1*z2*z3*np.einsum('xljr->xljr',SS)
    def C(K,P):  # a=1, n=g*, (b,c)=(2,3)
        return 2*z1*z2*z3/(1-z1)*np.einsum('xli,ijr->xljr',Vqqg(z1,1-z1,-K,m),Vggg(z2,z3,P))
    iC=-2*z1*z2*z3*(z3-z2)/(1-z1)*np.einsum('xl,jr->xljr',D2,D2)
    return [(1,(0,2),(0,m,m,0,m),A,iA),(2,(0,1),(0,m,m,0,m),B,iB),(0,(1,2),(m,0,0,0,m),C,iC)]
def ch_gqqg(z,m):     # g(i) -> Q(1,l1) Qb(2,l2) g(3,r) ; [i,l1,l2,r]
    z1,z2,z3=z
    def A(K,P): return -z1*np.einsum('ixy,yzr->ixzr',Vgqq(z1,K,m),Vaag(z2,z3,P,m))
    iA=z1*z2*z3*np.einsum('xzir->ixzr',SS)      # chi^+ s^i s^r chi
    def B(K,P): return z2*np.einsum('xyr,iyz->ixzr',Vqqg(z1,z3,P,m),Vgqq(1-z2,-K,m))
    iB=-z1*z2*z3*np.einsum('xzri->ixzr',SS)
    def C(K,P): return 2*z3**2*(1-z3)*np.einsum('irl,lxz->ixzr',Vggg(z3,1-z3,-K),Vgqq(z1/(1-z3),-P,m))
    iC=-2*z1*z2*z3*(1+z3)/(1-z3)*np.einsum('ir,xz->ixzr',D2,D2)
    return [(0,(1,2),(m,m,m,0,0),A,iA),(1,(0,2),(m,m,m,0,0),B,iB),(2,(0,1),(0,0,m,m,0),C,iC)]
def ch_qqq(z,m,M):    # q(l) -> q(1,l1) Q(2,l2) Qb(3,l3) ; [l1,l,l2,l3]
    z1,z2,z3=z
    def C(K,P): return z1*np.einsum('xli,iyz->xlyz',Vqqg(z1,1-z1,-K,m),Vgqq(z2/(1-z1),-P,M))
    iC=-4*z1*z2*z3/(1-z1)*np.einsum('xl,yz->xlyz',D2,D2)
    return [(0,(1,2),(m,0,M,M,m),C,iC)]
def ch_ggg(z):        # g(i) -> g(1,j) g(2,k) g(3,l) ; [i,j,k,l]
    def mk(a,b,c):
        za,zb,zc=z[a],z[b],z[c]; out='i'+'jkl'[a]+'jkl'[b]+'jkl'[c]+'->ijkl'
        def N(K,P): return np.einsum(out,4*za**2*zb*zc*np.einsum('iae,ebc->iabc',Vggg(za,1-za,-K),Vggg(zb,zc,P)))
        inst=np.einsum(out,-za*zb*zc*(1+za)*(zc-zb)/(1-za)*np.einsum('ia,bc->iabc',D2,D2)
            # quartic vertex, colour factor f^{i a e}f^{e b c}: (ib)(ac)-(ic)(ab)
            +QS*za*zb*zc*(1-za)*(np.einsum('ib,ac->iabc',D2,D2)-np.einsum('ic,ab->iabc',D2,D2)))
        return (a,(b,c),(0,0,0,0,0),N,inst)
    return [mk(0,1,2),mk(1,2,0),mk(2,0,1)]
QS=1.
