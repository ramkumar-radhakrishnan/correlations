# Checks for gamma*_T A -> q(k1) qbar(k2) gamma(k3), massive quarks (runs in a few seconds; needs numpy only).
# (1) Amplitude with momentum transfers l1 (quark), l2 (antiquark), INCLUDING emission after the shock wave, built from
#     four-component Lepage-Brodsky spinors and light-cone energy denominators, vs the two-component formulas.
#     One common constant is required for: antiquark/quark emitter, before/after, 16 helicity/polarisation states.
# (2) helicity sums written with the vectors K, V and the scalars s, g (exact algebra, random kinematics).
# (3) soft photon: total amplitude vanishes like xi at fixed k3 (no rapidity logarithm); a gluon-like colour factor does not.
# (4) photon collinear to the antiquark: LO factor x massive q -> gamma splitting function, and its integral D_gamma.
import numpy as np, itertools
I=1j; rng=np.random.default_rng(5)
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-I],[I,0]]); s3=np.diag([1,-1]).astype(complex); Z=np.zeros((2,2)); E=np.eye(2)
g0=np.block([[E,Z],[Z,-E]]).astype(complex); g=[np.block([[Z,s],[-s,Z]]) for s in (s1,s2,s3)]
gp,gm=g0+g[2],g0-g[2]; al=[g0@x for x in g]
chi={1:np.array([1,0,1,0])/2**.5,-1:np.array([0,1,0,-1])/2**.5}
def u(p,k,m,l): return (p*np.eye(4)+g0*m+al[0]*k[0]+al[1]*k[1])@chi[l]/p**.5
def v(p,k,m,l): return (p*np.eye(4)-g0*m+al[0]*k[0]+al[1]*k[1])@chi[-l]/p**.5
bar=lambda s:s.conj()@g0
def eps(r,k,kp): e=np.eye(2)[r]; return .5*gp*(2*e@k/kp)-g[0]*e[0]-g[1]*e[1]
def sl(ap,am,a): return .5*(gp*am+gm*ap)-g[0]*a[0]-g[1]*a[1]
eM=np.array([[0,1],[-1,0]]); d=np.eye(2)
phi=lambda l,j,a,b,z:(a==b)*((2*z-1)*d[l,j]+2*I*eM[l,j]*a)
tau=lambda r,n,a,b,x,p:(a==b)*((2*p+x)*d[r,n]+2*I*x*eM[r,n]*a)
mu=lambda p,a,b:(b==-a)*(2*a*d[p,0]-I*d[p,1])
H=(.5,-.5)
def kin(z,x,m,Q2,k1,k2,k3,l1):
    e=1-z-x; l2=k1+k2+k3-l1; w=x*m/(1-z); wq=x*m/(1-e)
    ka=k1-l1; rho=k3+x/(1-z)*ka; pt=(e*k3-x*k2)/(1-z)
    kq=ka+k3; rq=k3-x/(1-e)*kq; pq=(z*k3-x*k1)/(1-e)
    e2=z*(1-z)*Q2+m*m; e2q=e*(1-e)*Q2+m*m
    f1=(1-z)/((ka@ka+e2)*(z*(1-z)**2*(rho@rho+w*w)+x*e*(ka@ka+e2))); f2=1/(z*(1-z)*(ka@ka+e2)*(pt@pt+w*w))
    ga=1/(z*(1-z)**2*(rho@rho+w*w)+x*e*(ka@ka+e2))
    h1=(1-e)/((kq@kq+e2q)*(e*(1-e)**2*(rq@rq+wq*wq)+x*z*(kq@kq+e2q))); h2=1/(e*(1-e)*(kq@kq+e2q)*(pq@pq+wq*wq))
    gq=1/(e*(1-e)**2*(rq@rq+wq*wq)+x*z*(kq@kq+e2q))
    return dict(e=e,l2=l2,w=w,wq=wq,ka=ka,rho=rho,pt=pt,kq=kq,rq=rq,pq=pq,f1=f1,f2=f2,g=ga,h1=h1,h2=h2,gq=gq)
def two(z,x,m,K,a1,a2,l,r,part):
    """two-component amplitude; part: ab,aa (antiquark before/after), qb,qa (quark). Prefactors as in the cross-section."""
    e=K['e']; A=0
    if part[0]=='a':
        p,f=(K['rho'],K['f1']) if part=='ab' else (K['pt'],K['f2'])
        for c in H: A+=(sum(phi(l,j,a1,c,z)*K['ka'][j] for j in(0,1))+m*mu(l,a1,c))*(sum(tau(r,n,c,a2,x,e)*p[n] for n in(0,1))+x*K['w']*mu(r,c,a2))
        A*=f
        if part=='ab': A-=x*e*(d[l,r]+2*I*eM[l,r]*a1)*(a1==a2)*K['g']
        return -z*A*(1 if part=='ab' else -1)
    p,f=(K['rq'],K['h1']) if part=='qb' else (K['pq'],K['h2'])
    for c in H: A+=(sum(tau(n,r,a1,c,x,z)*p[n] for n in(0,1))+x*K['wq']*mu(r,a1,c))*(sum(phi(l,j,c,a2,z+x)*K['kq'][j] for j in(0,1))+m*mu(l,c,a2))
    A*=f
    if part=='qb': A-=x*z*(d[l,r]-2*I*eM[l,r]*a1)*(a1==a2)*K['gq']
    return e*A*(1 if part=='qb' else -1)
def dirac(z,x,m,Q2,K,k1,k2,k3,l1,L1,L2,l,r,part):
    """same with Dirac spinors, q+=1, a^pm=a^0 pm a^3 (minus momentum = (k^2+m^2)/k^+)."""
    e=K['e']; mi=lambda k,p,M:(k@k+M*M)/p; qm=-Q2; ea=eps(l,np.zeros(2),1.)
    if part[1]=='b':                      # emission before: Feynman propagators (contain the instantaneous pieces)
        p1,p2=k1-l1,k2-K['l2']; D=qm-mi(p1,z,m)-mi(p2,e,m)-mi(k3,x,0); eg=eps(r,k3,x)
        if part=='ab': P=(1-z,qm-mi(p1,z,m),-p1); N=ea@(-sl(*P)+m*np.eye(4))@eg
        else: P=(1-e,qm-mi(p2,e,m),-p2); N=eg@(sl(*P)+m*np.eye(4))@ea
        return bar(u(z,p1,m,L1))@N@v(e,p2,m,L2)/(P[0]*P[1]-P[2]@P[2]-m*m)/D
    eg=eps(r,k3,x); tot=0                 # emission after: on-shell intermediate pair, eikonal scattering keeps helicity
    for c in(1,-1):
        if part=='aa':
            pa=-K['ka']; pb=k2+k3; D1=qm-mi(K['ka'],z,m)-mi(pa,1-z,m); D2=mi(k2,e,m)+mi(k3,x,0)-mi(pb,1-z,m)
            tot+=-(bar(u(z,K['ka'],m,L1))@ea@v(1-z,pa,m,c))*(bar(v(1-z,pb,m,c))@eg@v(e,k2,m,L2))/(1-z)/D1/D2
        else:
            pa=K['kq']; pb=k1+k3; D1=qm-mi(pa,1-e,m)-mi(-pa,e,m); D2=mi(k1,z,m)+mi(k3,x,0)-mi(pb,1-e,m)
            tot+=(bar(u(z,k1,m,L1))@eg@u(1-e,pb,m,c))*(bar(u(1-e,pa,m,c))@ea@v(e,-pa,m,L2))/(1-e)/D1/D2
    return tot
print("(1) Dirac / two-component, divided by sqrt(zeta eta):")
for z,x,m,Q2 in((.3,.2,.7,1.3),(.5,.1,1.4,.2),(.25,.45,0.,2.)):
    R={p:[] for p in('ab','aa','qb','qa')}; bad=0
    for _ in range(4):
        k1,k2,k3,l1=rng.normal(size=(4,2)); K=kin(z,x,m,Q2,k1,k2,k3,l1)
        for L1,L2,l,r in itertools.product((1,-1),(1,-1),(0,1),(0,1)):
            for p in R:
                a=dirac(z,x,m,Q2,K,k1,k2,k3,l1,L1,L2,l,r,p); b=two(z,x,m,K,L1/2,-L2/2,l,r,p)
                if abs(b)<1e-12: bad+=abs(a)>1e-10
                else: R[p].append(a/b/(z*K['e'])**.5)
    print("  ",(z,x,m,Q2),{p:(np.round(np.mean(q),10),"spread %.0e"%np.ptp(np.abs(np.array(q)-np.mean(q)))) for p,q in R.items()},"zeros mismatched:",bad)

print("(2) helicity sums (relative error)")
dot=lambda a,b:a@b; crs=lambda a,b:a[0]*b[1]-a[1]*b[0]
def struct(K): return (K['rho']*K['f1']-K['pt']*K['f2'],K['f1']-K['f2'],K['g']),(K['rq']*K['h1']-K['pq']*K['h2'],K['h1']-K['h2'],K['gq'])
def Ha(z,x,m,K,B):
    e=K['e'];w=K['w'];a,b=K['ka'],B['ka'];(V,s,g_),(Vb,sb,gb)=struct(K)[0],struct(B)[0];zb=1-z
    return (8*(z*z+zb*zb)*(e*e+zb*zb)*dot(a,b)*dot(V,Vb)-8*x*(2*z-1)*(2*zb-x)*crs(a,b)*crs(V,Vb)+8*m*m*(e*e+zb*zb)*dot(V,Vb)
     +8*x*x*w*w*(z*z+zb*zb)*dot(a,b)*s*sb+8*m*m*x*x*w*w*s*sb-8*z*e*m*x*w*(dot(a,V)*sb+dot(b,Vb)*s-dot(a,Vb)*s-dot(b,V)*sb)
     -8*z*x*e*e*(dot(a,V)*gb+dot(b,Vb)*g_)+8*x*x*e*m*w*(s*gb+sb*g_)+8*x*x*e*e*g_*gb)
def Hq(z,x,m,K,B):
    e=K['e'];w=K['wq'];a,b=K['kq'],B['kq'];(V,s,g_),(Vb,sb,gb)=struct(K)[1],struct(B)[1];eb=1-e
    return (8*(z*z+eb*eb)*(e*e+eb*eb)*dot(a,b)*dot(V,Vb)-8*x*(2*e-1)*(2*eb-x)*crs(a,b)*crs(V,Vb)+8*m*m*(z*z+eb*eb)*dot(V,Vb)
     +8*x*x*w*w*(e*e+eb*eb)*dot(a,b)*s*sb+8*m*m*x*x*w*w*s*sb+8*z*e*m*x*w*(dot(a,V)*sb+dot(b,Vb)*s-dot(a,Vb)*s-dot(b,V)*sb)
     +8*z*z*x*e*(dot(a,V)*gb+dot(b,Vb)*g_)+8*x*x*z*m*w*(s*gb+sb*g_)+8*x*x*z*z*g_*gb)
def Hx(z,x,m,K,B):   # quark emitter in the amplitude (K), antiquark emitter in the conjugate (B)
    e=K['e'];w,wq=K['w'],K['wq'];a,b=K['kq'],B['ka'];(V,s,g_)=struct(K)[1];(Vb,sb,gb)=struct(B)[0]
    return (8*(1-x-2*z*e)*(x*(1-x)+2*z*e)*dot(a,b)*dot(V,Vb)-8*x*(1-2*z-x)**2*crs(a,b)*crs(V,Vb)
     -8*x*e*(z+x)**2*dot(a,V)*gb+8*x*z*(1-z)**2*g_*dot(b,Vb)+8*m*m*(x+2*z*e)*dot(V,Vb)-8*(x+2*z*e)*x*x*w*wq*dot(a,b)*s*sb
     -8*(z+x)**2*m*x*w*dot(a,V)*sb+8*(1-z)**2*m*x*wq*s*dot(b,Vb)-8*e*e*m*x*wq*dot(a,Vb)*s+8*z*z*m*x*w*dot(V,b)*sb)
def amps(z,x,m,K):
    return [np.array([sum(two(z,x,m,K,a,b,l,r,p) for p in ps) for a,b,l,r in itertools.product(H,H,(0,1),(0,1))]) for ps in(('ab','aa'),('qb','qa'))]
err=[]
for _ in range(20):
    z,x=rng.uniform(.1,.45,2); m,Q2=rng.uniform(.2,2,2); k1,k2,k3,l1,l1b=rng.normal(size=(5,2))
    K,B=kin(z,x,m,Q2,k1,k2,k3,l1),kin(z,x,m,Q2,k1,k2,k3,l1b); e=K['e']; (A,Q),(Ab,Qb)=amps(z,x,m,K),amps(z,x,m,B)
    for num,an in((np.vdot(Ab,A),z*z*Ha(z,x,m,K,B)),(np.vdot(Qb,Q),e*e*Hq(z,x,m,K,B)),(np.vdot(Ab,Q),-z*e*Hx(z,x,m,K,B))): err.append(abs(num-an)/np.sqrt((abs(A)**2).sum()*(abs(Ab)**2).sum()+(abs(Q)**2).sum()*(abs(Qb)**2).sum()))
print("   max over 20 random points, 3 channels: %.1e"%max(err))

print("(3) soft photon, fixed k3: sum|A|^2 (cross-section dsigma/dxi ~ sum|A|^2 / xi)")
z,m,Q2=.35,.8,1.2; k1,k2,k3,l1=rng.normal(size=(4,2))
for x in(1e-1,1e-2,1e-3,1e-4):
    A,Q=amps(z,x,m,kin(z,x,m,Q2,k1,k2,k3,l1)); K=kin(z,x,m,Q2,k1,k2,k3,l1)
    b=np.array([two(z,x,m,K,a,c,l,r,'ab') for a,c,l,r in itertools.product(H,H,(0,1),(0,1))])
    print(f"   xi={x:.0e}: total/xi^2 = {(abs(A+Q)**2).sum()/x**2:.5f}    before-only (no cancellation) = {(abs(b)**2).sum():.5f}")

print("(4) collinear to the antiquark: exact sum|A|^2 / [LO x splitting function]")
z,x,m,Q2=.35,.25,.1,1.5; zg=x/(1-z); k1,Kt,l1=rng.normal(size=(3,2)); n=np.array([.6,.8])
for P in(1e-1,1e-2,1e-3):
    mm=P*1.5; k3=zg*Kt+P*n; k2=Kt-k3; K=kin(z,x,mm,Q2,k1,k2,k3,l1); A,Q=amps(z,x,mm,K); ka=K['ka']; e2=z*(1-z)*Q2+mm*mm
    LO=((z*z+(1-z)**2)*(ka@ka)+mm*mm)/(ka@ka+e2)**2
    spl=((1+(1-zg)**2)*P*P+zg**4*mm*mm)/(P*P+zg**2*mm*mm)**2
    print(f"   |P|={P:.0e}, m=1.5|P|: {(abs(A+Q)**2).sum()/(8*LO*spl):.6f}")
t=np.logspace(-12,0,400001); zg,mm=.4,1e-3      # integral over P^2 up to mu^2=1
f=((1+(1-zg)**2)/zg-2*zg*(1-zg)*mm**2/(t+zg**2*mm**2))/(t+zg**2*mm**2)
print("   int dP^2 splitting: %.5f   analytic: %.5f"%(np.trapezoid(f*t,np.log(t)),(1+(1-zg)**2)/zg*np.log(1/(zg*mm)**2)-2*(1-zg)/zg))
