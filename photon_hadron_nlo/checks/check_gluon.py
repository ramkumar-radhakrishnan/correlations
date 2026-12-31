"""g + A -> q(k1,zeta) qbar(k2,eta) gamma(k3,xi): the DIS amplitudes at Q^2=0 plus the term with the gluon scattering first."""
import numpy as np, itertools, os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_photon_dis.py')).read()
exec(src[:src.index('print("(1)')])                       # kin, two, dirac, eps, sl, u, v, bar, H of the DIS check
rng=np.random.default_rng(12); hel=list(itertools.product((1,-1),(1,-1),(0,1),(0,1))); PARTS=('ab','aa','qb','qa')
mi=lambda k,p,M:(k@k+M*M)/p
def first(z,x,m,k1,k2,k3,L1,L2,l,r):
    """gluon scatters first (momentum lt=k1+k2+k3, fraction 1), then splits; Feynman propagators, Dirac spinors"""
    e=1-z-x; lt=k1+k2+k3; Pm=mi(k1,z,m)+mi(k2,e,m)+mi(k3,x,0); ea=eps(l,lt,1.); eg=eps(r,k3,x)
    a=k1+k3; am=mi(k1,z,m)+mi(k3,x,0); b=k2+k3; bm=mi(k2,e,m)+mi(k3,x,0)
    N=eg@(sl(z+x,am,a)+m*np.eye(4))@ea/((z+x)*am-a@a-m*m)+ea@(-sl(e+x,bm,b)+m*np.eye(4))@eg/((e+x)*bm-b@b-m*m)
    return bar(u(z,k1,m,L1))@N@v(e,k2,m,L2)/(Pm-lt@lt)
w=[0,0]
for m in(0.,.8):
  for _ in range(5):
    z,x=rng.uniform(.15,.4,2); e=1-z-x; k1,k2,k3,l1=rng.normal(size=(4,2)); lt=k1+k2+k3; K=kin(z,x,m,0.,k1,k2,k3,l1); s=(z*e)**.5
    p1,p2,p3=k1-z*lt,k2-e*lt,k3-x*lt; K0=kin(z,x,m,0.,p1,p2,p3,np.zeros(2)); F=[];B=[]
    for h in hel:
        for p in PARTS:
            a=dirac(z,x,m,0.,K,k1,k2,k3,l1,*h,p); b=two(z,x,m,K,h[0]/2,-h[1]/2,h[2],h[3],p)*s; w[0]=max(w[0],abs(a-b)/(1+abs(b)))
        F.append(first(z,x,m,k1,k2,k3,*h)); B.append(s*sum(two(z,x,m,K0,h[0]/2,-h[1]/2,h[2],h[3],p) for p in PARTS))
    F,B=map(np.array,(F,B)); w[1]=max(w[1],np.abs(F+B).max()/np.abs(F).max())
print('(1) amplitudes at Q^2=0 vs Dirac: %.0e;  gluon scattering first = -(sum of the others) at k_i - x_i l, zero kicks: %.0e'%tuple(w))

# (2) colour
N=3; gm_=[]
for i in range(N):
    for j in range(i+1,N):
        a=np.zeros((N,N),complex); a[i,j]=a[j,i]=.5; b=np.zeros((N,N),complex); b[i,j]=-.5j; b[j,i]=.5j; gm_+=[a,b]
gm_+=[np.diag([1,-1,0])/2+0j,np.diag([1,1,-2])/12**.5+0j]
def su3():
    q_,r=np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))); return q_/np.linalg.det(q_)**(1/3)
D=lambda a:a.conj().T; tr=np.trace; Vv={n:su3() for n in('a','b','w','a_','b_','w_')}
U=lambda V:np.array([[2*tr(tc@V@td@D(V)) for td in gm_] for tc in gm_])        # adjoint line: V t^d V^+ = t^c U^{cd}
op=lambda a,b,w_:[Vv[a]@t@D(Vv[b])-sum(gm_[c]*U(Vv[w_])[c,i] for c in range(8)) for i,t in enumerate(gm_)]
lhs=sum(tr(A@D(B)) for A,B in zip(op('a','b','w'),op('a_','b_','w_')))
Kf=lambda a,b,a_,b_:.5*tr(Vv[a]@D(Vv[a_]))*tr(Vv[b_]@D(Vv[b]))-tr(Vv[a]@D(Vv[b])@Vv[b_]@D(Vv[a_]))/(2*N)
rhs=Kf('a','b','a_','b_')-Kf('a','b','w_','w_')-Kf('w','w','a_','b_')+Kf('w','w','w_','w_')
print('(2) colour sum with random SU(3) matrices vs the four K functions: %.0e'%abs(lhs-rhs))

# (3) normalisation: antiquark collinear to the incoming gluon -> P_qg x LO(q->q gamma)
print('(3) antiquark || incoming gluon: gluon channel / [P_qg x LO of the quark channel]')
z,x=.3,.25; e=1-z-x; X=1-e; zz=x/X; k1,k3=rng.normal(size=(2,2)); n=np.array([.6,-.8]); pi=np.pi
for d_ in(1e-2,1e-3,1e-4):
    p2=d_*n; ka=-k3-p2; lk=k1-ka; k2=p2                                     # no kick on the antiquark
    K=kin(z,x,0.,0.,k1,k2,k3,k1-ka); S=sum(abs(sum(two(z,x,0.,K,a/2,-b/2,l,r,p) for p in('ab','qb','qa')))**2 for a,b,l,r in hel)
    lhs=.5*S/(2*(2*pi)**4*x); P=k3-zz*(k1+k3); t=k3/(k3@k3)-P/(P@P)
    print('   |p2|=%.0e: %.6f'%(d_,lhs/(1/(2*pi**2)*.5*(X*X+e*e)/(p2@p2)/X*(1/(2*pi**2))*(1+(1-zz)**2)/zz*(t@t))))
# (4) no rapidity divergence: weight of d eta (or d zeta) when a fermion becomes soft
print('(4) soft unobserved fermion, sum|A|^2 with all graphs at fixed momenta (cross-section = this x d eta):')
k1,k2,k3,l1=rng.normal(size=(4,2)); x=.25
for s_ in(1e-2,1e-4,1e-6):
    out=[]
    for z in(1-x-s_,s_):
        K=kin(z,x,0.,0.,k1,k2,k3,l1); out.append(sum(abs(sum(two(z,x,0.,K,a/2,-b/2,l,r,p) for p in PARTS))**2 for a,b,l,r in hel))
    print('   fraction %.0e: eta->0: %.4f   zeta->0: %.4f'%(s_,*out))
# (5) splitting functions in d transverse dimensions
from vertex import GT,Gp,G0,on as onT,eps as epsT
def tot(kind,xx,d):
    k=np.array([.7,-.3,0,0,0]); r=0; E5=np.eye(5); T=lambda a,b,Ei,Ej:np.trace(a@Ei@b@Ej).real
    for i in range(d):
        if kind=='qg':                                                      # g(p=1) -> q(x,k) qbar(1-x,-k), averaged over d polarisations
            E_=epsT(E5[i],np.zeros(5),1.); r+=T(onT(xx,k),onT(1-xx,-k),E_,E_)/d
        else:                                                               # q -> q(x,-k) g(1-x,k)
            E_=epsT(E5[i],k,1-xx); r+=T(onT(xx,-k),onT(1.,np.zeros(5)),E_,E_)
    return abs(r)
for kind,P0,P1 in(('qq',lambda x:(1+x*x)/(1-x),lambda x:-(1-x)),('qg',lambda x:.5*(x*x+(1-x)**2),lambda x:-x*(1-x))):
    dev=[]
    for xx in(.2,.5,.7):
        jac=1/(1-xx) if kind=='qq' else 1.
        n2=tot(kind,xx,2); c=P0(xx)/n2; f=[tot(kind,xx,d)*c for d in(2,3,4,5)]
        # exact d dependence: qq linear in d; qg = 1/2 [1 - 4x(1-x)/d];  d=2-2 eps
        ex=[P0(xx)+P1(xx)*(2-d)/2 if kind=='qq' else .5*(1-4*xx*(1-xx)/d) for d in(2,3,4,5)]
        dev.append(max(abs(a/b-1) for a,b in zip(f,ex)))
    print('(5) P_%s in d=2-2eps vs P0+eps*P1 form (qg: exact 1/2[1-2x(1-x)/(1-eps)]): %.0e'%(kind,max(dev)))
# (6) second collinear region: OBSERVED quark || incoming gluon, the antiquark emits the photon (double-parton-scattering topology)
print('(6) observed quark || incoming gluon, photon from the antiquark: kappa^2 sum|A|^2 / [2 P_qg(zeta) x |psi|^2 normalisation]')
z,x=.3,.25; e=1-z-x; zz=x/(1-z); k3,k2=rng.normal(size=(2,2)); n=np.array([.6,-.8])
for d_ in(1e-2,1e-3,1e-4):
    ka=d_*n; k1=ka+np.array([.5,.2]); K=kin(z,x,0.,0.,k1,k2,k3,k1-ka)
    S=sum(abs(sum(two(z,x,0.,K,a/2,-b/2,l,r,p) for p in('ab','aa')))**2 for a,b,l,r in hel); Kq=k2+k3; P=k3-zz*Kq; t=k3/(k3@k3)-P/(P@P)
    print('   |kappa|=%.0e: %.6f'%(d_,.5*S/(2*(2*pi)**4*x)/(1/(2*pi**2)*.5*(z*z+(1-z)**2)/(ka@ka)/(1-z)*(1/(2*pi**2))*(1+(1-zz)**2)/zz*(t@t))))
