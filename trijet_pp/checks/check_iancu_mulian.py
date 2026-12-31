"""Check I: the quark-initiated channels against Iancu-Mulian, arXiv:2009.11930 = JHEP 03 (2021) 005, massless, large and finite Nc.
Notation of the reference: x1=1-vartheta, xi; (x,z,z') = positions of the partons (1,2,3); z1=1-vartheta, z2=xi, z3=vartheta-xi.
Both states carry the same prefactor g^2 q^+/(2(2pi)^4), so that the brackets are compared directly."""
import numpy as np, itertools, lcpt as lc
rng=np.random.default_rng(3); H=(.5,-.5); D=np.eye(2); e2=np.array([[0,1.],[-1,0]])
phi=lambda t:np.array([[[[(l1==l)*((2-t)*D[i,j]-2j*t*e2[i,j]*l) for j in(0,1)] for i in(0,1)] for l in H] for l1 in H])       # [l1,l,i,j]
vph=lambda u:np.array([[[[(l1==l)*((2*u-1)*D[i,j]+2j*e2[i,j]*l) for j in(0,1)] for i in(0,1)] for l in H] for l1 in H])        # [l2,l3,i,l]
tau=lambda t,xi:np.array([[[[(l1==l)*((2-xi-t)*D[i,j]+2j*(xi-t)*e2[i,j]*l) for j in(0,1)] for i in(0,1)] for l in H] for l1 in H])
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
def geom(z,X,a,b,c):
    sa=1-z[a]; R=X[a]-(z[b]*X[b]+z[c]*X[c])/sa; Y=X[b]-X[c]
    D2=sum(z[i]*z[j]*(X[i]-X[j])@(X[i]-X[j]) for i in range(3) for j in range(i)); return R,Y,D2
def mine(cas,z,X,kap):           # (regular, instantaneous) coefficients of S3-S1, massless: G11=1/(Y^2 D^2), GE=1/D^2
    a,(b,c),_,N,I=cas; R,Y,D2=geom(z,X,a,b,c)
    # N is bilinear in K,P  ->  R,Y ; the instantaneous coefficient of lcpt.py multiplies g, i.e. GE/(1-z_a)
    return np.sqrt(kap)*N(R,Y)/(Y@Y*D2), np.sqrt(kap)*I/(1-z[a])/D2
def ratio(a,b):
    m=abs(b)>1e-9; assert np.allclose(a[~m],0,atol=1e-9); r=a[m]/b[m]; assert np.allclose(r,r[0]),r; return np.round(r[0],12).real
def states():
    z=rng.dirichlet([2,2,2]); X=[rng.normal(size=2) for _ in range(3)]; t=1-z[0]; xi=z[1]; x,zz,zp=X
    y=(xi*zz+(t-xi)*zp)/t; R=x-y; Z=zz-zp; den=t*t*(1-t)*R@R+xi*(t-xi)*Z@Z
    # --- q -> q q qbar : eqs. (3.10), (3.11)
    reg=t*(1-t)*np.einsum('yzil,xlij,j,l->xlyz'.replace('xlij','xaij').replace('->xlyz','->xayz'),vph(xi/t),phi(t),R,Z)/(Z@Z)/den
    inst=-2*(1-t)*xi*(t-xi)/t*np.einsum('xa,yz->xayz',D,D)/den
    mr,mi=mine(lc.ch_qqq(z,0,0)[0],z,X,1.)
    print('I: state qqqbar   theirs/ours  regular %g   instantaneous %g'%(ratio(reg,mr),ratio(inst,mi)))
    # --- q -> q g g, topology 1 : eqs. (qgg1_out), (qgg1_inst); overall minus sign included
    y=((1-t)*x+(t-xi)*zp)/(1-xi); Y=y-zz; Xp=x-zp; den1=(1-t)*(t-xi)*Xp@Xp+xi*(1-xi)**2*Y@Y
    reg=-np.sqrt(xi)*(1-xi)/np.sqrt(t-xi)*np.einsum('xyrm,yajl,l,m->xajr',tau(t,xi),phi(xi),Y,Xp)/(Xp@Xp)/den1
    inst=-(1-t)*np.sqrt(xi*(t-xi))*np.array([[[[(s[r]@s[j])[p,q] for r in(0,1)] for j in(0,1)] for q in(0,1)] for p in(0,1)])/den1
    A,B,C=lc.ch_qgg(z,0); k=1/(z[1]*z[2]); mr,mi=mine(A,z,X,k)
    print('I: state qgg (1)  theirs/ours  regular %g   instantaneous %g'%(ratio(reg,mr),ratio(inst,mi)))
    # --- topology 2 : eq. (qgg2_tot); i f^{abe} t^a = [t^2,t^3], as for our cascade 1|23
    G=np.array([[[[D[n,l]*D[i,j]/t-D[n,i]*D[l,j]/xi-D[n,j]*D[l,i]/(t-xi) for j in(0,1)] for i in(0,1)] for l in(0,1)] for n in(0,1)])
    q=np.sqrt(xi*(t-xi))*(1-t)
    reg=q*t*np.einsum('nlij,xalm,m,n->xaij',G,phi(t),R,Z)/(Z@Z)/den; inst=-q*(t-2*xi)/t*np.einsum('xa,ij->xaij',D,D)/den
    mr,mi=mine(C,z,X,k)
    print('I: state qgg (2)  theirs/ours  regular %g   instantaneous %g   (1/2 = symmetric gluon pair: 2 contractions)'%(ratio(reg,mr),ratio(inst,mi)))
def prefactor():
    """square their regular state with their Fock-space rules; result in units of alpha_s^2 delta(..)/((2pi)^10 q^+2) x Phi Phi^* x S(normalised to 1)"""
    from feynman import T,N
    tp=2*np.pi; CF=(N*N-1)/2/N
    # LO test of the rules: state g phi sqrt(q+)/(4 sqrt(2 v) pi^2), phi phi^* = 4(1+(1-v)^2), rules: (2pi)^{2n} (2pi)^{-3n} / (2pi q+^2)
    lo=(4*np.pi)/(32*np.pi**4)*4*.5*np.einsum('aij,aji->',T,T).real/N * tp**4/tp**6/tp
    print('I: LO qg cross-section from their state / their eq. (LOfinal) = %.12g'%(lo/(2*CF/tp**6)))
    col=np.einsum('aij,bji,akl,blk->',T,T,T,T).real/N; assert abs(col-CF/2)<1e-12
    c=(4*np.pi)**2/(4*tp**8)*.5*col*tp**6/tp**9/tp
    print('I: qqqbar prefactor from their state = %.12g C_F ; printed: 0.5 C_F ; ours: 0.25 C_F'%(c*tp**10/CF))
def prefactor_qgg():
    """no-scattering colour factors x (1/2) x (ours/theirs)^2 against the printed prefactors of (3.39), (3.46), (3.52), in units of
    alpha_s^2/((2pi)^10 q^+2); their S-matrices are 1 without scattering. Sign: colour of (3.52) is that of -(topology 1) x (topology 2)^*"""
    from feynman import T,N
    CF=(N*N-1)/2/N; e=np.einsum; A=e('bij,ajk->abik',T,T); B=e('aij,bjk->abik',T,T)-A; tr=lambda x,y:e('abik,abik->',x,y.conj()).real/N
    r=[.5*tr(A,A)/(CF**2/2), .5*4*tr(B,B)/(4*CF*N/2), .5*2*tr(-A,B)/(2*CF*N/4)]
    print('I: qgg prefactors from the states / printed: (3.39) %.12g  (3.46) %.12g  (3.52) %.12g'%tuple(r))
def dglap():
    """momentum sum rule: the N_f part of the virtual g->g term is -(2/3) N_f T_R (alpha_s/2pi); needs 2 N_f int z P_{g->q}"""
    from scipy.integrate import quad
    v=1/3; ours=2*quad(lambda u:u*.5*(u*u+(1-u)**2),0,1)[0]; theirs=2*2*quad(lambda u:u*.5*(u*u+(1-u)**2),0,1)[0]   # alpha_s/pi x P = alpha_s/2pi x 2P
    print('I: DGLAP momentum sum rule, N_f part: real/|virtual| = %g with T_R[..], %g with eq. (frag3)'%(ours/v,theirs/v))
def tensor():
    """vertex products: eq. (Phi2) and eq. (XIXI)"""
    t,xi=.63,.24; a=phi(t); b=vph(xi/t)
    L=(t*(1-t))**2*np.einsum('yzrj,xari,yztn,xatm->ijmn',b,a,b.conj(),a.conj()); d,e=D,np.einsum
    f=lambda A,B:A*e('rj,tn->rjtn',d,d)+B*(e('rt,jn->rjtn',d,d)-e('rn,jt->rjtn',d,d))
    P=4*(1-t)**2*e('rjtn,ritm->ijmn',f((t-2*xi)**2,t*t),f((2-t)**2,t*t)); print('I: eq. (Phi2) deviation %.1e'%abs(L-P).max())
    c=tau(t,xi); p=phi(xi); k=xi*(1-xi)**2/(t-xi)
    L=k*e('xyjn,yaim,xwjq,waip->mnpq',c,p,c.conj(),p.conj()); P=8*k*(1+(1-xi)**2)*((1-t)**2+(1-xi)**2)*e('mp,nq->mnpq',d,d)
    E=-8*k*(1-(1-xi)**2)*((1-xi)**2-(1-t)**2)*e('mp,nq->mnpq',e2,e2)
    print('I: eq. (XIXI) = (3.41): max|exact-printed|/max|printed| %.3f ; exact-printed-(eps eps term) %.1e'%(abs(L-P).max()/abs(P).max(),abs(L-P-E).max()))
def tensor2():
    """eq. (Pi2), final form"""
    t,xi=.63,.24; d,e=D,np.einsum; a=phi(t); r=t-xi
    G=e('nl,ij->nlij',d,d)/t-e('ni,lj->nlij',d,d)/xi-e('nj,li->nlij',d,d)/r; V=np.sqrt(xi*r)*(1-t)*t*e('nlij,xalm->xaijmn',G,a)
    L=e('xaijmn,xaijpq->mnpq',V,V.conj())
    pre=4*xi*r*t*t*(1-t)**2; h=1+(1-t)**2
    P=pre*(((2-t)**2*e('nm,qp->mnpq',d,d)+t*t*(e('mp,nq->mnpq',d,d)-e('np,qm->mnpq',d,d)))/t**2+e('nq,mp->mnpq',d,d)*h*(1/xi**2+1/r**2))
    E=-pre*2*h/(xi*r)*e('mp,nq->mnpq',e2,e2)
    print('I: eq. (Pi2)  = (3.48): max|exact-printed|/max|printed| %.3f ; exact-printed-(eps eps term) %.1e'%(abs(L-P).max()/abs(P).max(),abs(L-P-E).max()))
def covariant():
    """the q->qqqbar amplitude against the Feynman-rule oracle with the instantaneous term x 1 and x 1/2"""
    import check_amplitude as ca
    z=rng.dirichlet([2,2,2]); k=[rng.normal(size=2) for _ in range(3)]; cv=lambda n:rng.normal(size=n)+1j*rng.normal(size=n)
    cols=[cv(ca.N) for _ in range(3)]; ci=cv(ca.N); cd=rng.normal(size=ca.N**2-1)+0j; F=ca.feyn('qqq',z,k,0,0,cols,ci,cd); orig=lc.ch_qqq
    for f in(1,.5):
        lc.ch_qqq=lambda *A:[c[:4]+(f*c[4],) for c in orig(*A)]
        M=ca.lcamp('qqq',z,k,0,0,cols,ci,cd); r=np.vdot(F,M)/np.vdot(F,F); print('I: covariant check, instantaneous x %g : const %s  rel. dev. %.1e'%(f,np.round(r,6),abs(M-r*F).max()/abs(M).max()))
    lc.ch_qqq=orig
states(); prefactor(); prefactor_qgg(); tensor(); tensor2(); dglap(); covariant()
