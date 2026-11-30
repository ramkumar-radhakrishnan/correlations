r"""Coefficient of ln(vee/k+) in the order-g^4 cross section, computed from the PDF inputs
(Omega coefficients and the amplitudes of Sec. 4) with explicit, non-commuting colour charges, and
compared with the rho^2-only BFKL result.  Any surviving rho^3 or rho^4 log term would show up as a
mismatch for projectiles with <rho rho rho> != 0 (baryon, qq~qq~).

Lattice: periodic L x L, minimal-image vectors, K(0)=0.  Charges: quarks (t^a) and antiquarks (-t^aT).
Leading-log forms (region q+ >> k+, unobserved gluon q harder than the measured gluon k):
  N^(2)_>   = -(g^2/8pi^3) l  sum_v a(v).a(v),         a^a_i(w) = sum_x K^i(x-w) rho^a(x)
  A(p+,-w)  = (c/sqrt p+) a(w),  A_1(p+,w) = (c/sqrt p+) a(w),   c = i g/(sqrt2 pi)
  B2[hard (al,mu,P), soft (be,nu,S)] = -(g^2/4pi^2 sqrt(P+S+)) [a^be_nu(S) a^al_mu(P) + i f^{al be ga} a^ga_mu(P) K^nu(P-S)]
  B3^dag^{ca}_{ki}(k,w;q,-y) = -(g^2/2pi^2 sqrt(kq)) [a^c_k(y) a^a_i(w) + i f^{ace} K^i(y-w) a^e_k(y)]   (barred)
  C1 (xi->1, measured soft)  -> (g f^{daf}/(2 sqrt2 pi sqrt k+)) delta_mj delta(z-v) K^i(w-v)
"""
import numpy as np, itertools
_es=np.einsum
np.einsum=lambda *a,**k: _es(*a,optimize=True,**k)
rng=np.random.default_rng(7)
N=3; Nc=N; dA=N*N-1
# SU(3) generators
lam=np.zeros((8,3,3),complex)
lam[0][0,1]=lam[0][1,0]=1; lam[1][0,1]=-1j; lam[1][1,0]=1j; lam[2][0,0]=1; lam[2][1,1]=-1
lam[3][0,2]=lam[3][2,0]=1; lam[4][0,2]=-1j; lam[4][2,0]=1j; lam[5][1,2]=lam[5][2,1]=1
lam[6][1,2]=-1j; lam[6][2,1]=1j; lam[7]=np.diag([1,1,-2])/np.sqrt(3)
t=lam/2
f=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((t[a]@t[b]-t[b]@t[a])@t[c]))
def randSU3():
    X=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); Q,R=np.linalg.qr(X)
    Q=Q@np.diag(np.diag(R)/abs(np.diag(R))); return Q/np.linalg.det(Q)**(1/3)
def adj(V): return np.real(np.array([[2*np.trace(t[a]@V@t[b]@V.conj().T) for b in range(8)] for a in range(8)]))

L=3; sites=[(i,j) for i in range(L) for j in range(L)]; S=len(sites)
def mimg(d): return (d+L/2)%L-L/2
Kv=np.zeros((S,S,2))                       # K(x-w) vector, index [x,w]
for X,(x1,x2) in enumerate(sites):
    for W,(w1,w2) in enumerate(sites):
        r=np.array([mimg(x1-w1),mimg(x2-w2)])
        if r@r>0: Kv[X,W]=r/(r@r)
kmom=2*np.pi*np.array([1,2])/L
ph=np.array([np.exp(-1j*kmom@np.array(s)) for s in sites])   # e^{-ik.w}
U=np.array([adj(randSU3()) for _ in sites])                     # U[x][a,b]
g=1.0; kp=1.0; c=1j*g/(np.sqrt(2)*np.pi); alphas=g*g/(4*np.pi)

def projectile(kind):
    if kind=='dipole':
        pos=[1,5]; reps=['q','qb']
    elif kind=='dipole2':
        pos=[0,7]; reps=['q','qb']
    elif kind=='dipole3':
        pos=[2,4]; reps=['q','qb']
    elif kind=='baryon':
        pos=[1,8,17]; reps=['q','q','q']
    elif kind=='qqbqqb':
        pos=[0,7,13,21]; reps=['q','qb','q','qb']
    D=3**len(pos)
    def gen(rep,a): return t[a] if rep=='q' else -t[a].T
    rho=np.zeros((S,8,D,D),complex)
    for s,(x,rep) in enumerate(zip(pos,reps)):
        for a in range(8):
            ops=[np.eye(3)]*len(pos); ops=list(ops); ops[s]=gen(rep,a)
            M=ops[0]
            for o in ops[1:]: M=np.kron(M,o)
            rho[x,a]+=M
    # singlet state: lowest eigenvector of total Casimir
    Q=rho.sum(0); C2=sum(Q[a]@Q[a] for a in range(8))
    ev,vec=np.linalg.eigh(C2); singlets=vec[:,np.abs(ev)<1e-9]
    psi=singlets@ (rng.normal(size=singlets.shape[1])+1j*rng.normal(size=singlets.shape[1]))
    psi/=np.linalg.norm(psi)
    return rho,psi,D


T=np.array([-1j*f[e] for e in range(8)])            # adjoint generators (T^e)_{bc}=-i f^{ebc}
def minus_H(G):
    """-Htilde O, O=sum_{pq} G[p,q,E,e](U_p^T U_q)_{Ee}  (formula validated in check_jimwlk.py)."""
    N=Nc
    KK=np.einsum('xzi,yzi->xyz',Kv,Kv)
    cm=np.einsum('zead,fda->zef',np.einsum('zba,ebc,zcd->zead',U,T,U),T).real/N
    Kd=np.einsum('ppz->pz',KK); X=np.einsum('pcE,qce->pqEe',U,U)
    M=Kd[:,None,:]+Kd[None,:,:]-2*KK
    out=N*np.einsum('pq,pqEe,pqEe->',(M+Kd[:,None,:]+Kd[None,:,:]).sum(-1),G,X)
    TXT=np.einsum('gEa,pqab,gbe->pqEe',T,X,T)
    out+=-2*np.einsum('pq,pqEe,pqEe->',KK.sum(-1),G,TXT)
    Y1=np.einsum('fEa,pba,gbd,qde->pqgfEe',T,U,T,U); Y2=np.einsum('pbE,gbd,qda,fae->pqgfEe',U,T,U,T)
    out+=-2*np.einsum('pqz,zgf,pqEe,pqgfEe->',Kd[:,None,:]-KK,cm,G,Y1)
    out+=-2*np.einsum('pqz,zgf,pqEe,pqgfEe->',Kd[None,:,:]-KK,cm,G,Y2)
    return -out

def run(kind):
    rho,psi,D=projectile(kind)
    E=lambda X: psi.conj()@X@psi
    dag=lambda X: np.conj(np.swapaxes(X,-1,-2))
    a = np.einsum('xwi,xaDE->waiDE',Kv,rho)
    rr= np.einsum('xab,xbDE->xaDE',U,rho)
    ab= np.einsum('xwi,xaDE->waiDE',Kv,rr)
    Ua= np.einsum('wab,wbiDE->waiDE',U,a)
    l = Ua-ab
    cc=abs(c)**2
    n  = -(cc/(4*np.pi))*np.einsum('vajDE,vajEF->DF',a,a)
    nb = -(cc/(4*np.pi))*np.einsum('vajDE,vajEF->DF',ab,ab)
    A0 = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph,l)
    # ---- Group I, ln(k+/Lambda) parts
    A1 = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, np.einsum('DE,waiEF->waiDF',nb,l)+np.einsum('waiDE,EF->waiDF',ab,nb-n))
    def A3amp(aa,nn,part):
        crossO = -(cc/(2*np.pi))*np.einsum('wvj,baA,vbjDE,wAiEF->waiDF',Kv.transpose(1,0,2),-1j*f,aa,aa)
        crossR = -(cc/(2*np.pi))*np.einsum('wvj,baA,wAiDE,vbjEF->waiDF',Kv.transpose(1,0,2),-1j*f,aa,aa)
        self_ = -(cc*Nc/(4*np.pi))*np.einsum('wv,waiDE->waiDE',np.einsum('vwj,vwj->wv',Kv,Kv),aa)
        if part=='base': return np.einsum('DE,waiEF->waiDF',nn,aa)
        if part=='sym': return 0.5*(crossO+crossR)
        if part=='comm': return 0.5*(crossO-crossR)
        if part=='self': return self_
    A2p={pt:(c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, np.einsum('wab,wbiDE->waiDE',U,A3amp(a,n,pt))-A3amp(ab,nb,pt)) for pt in ['base','sym','comm','self']}
    A2=A2p['base']
    A3 = (1/(2*np.pi))*(-g*g*c/(2*np.pi**2*np.sqrt(kp)))*np.einsum('w,waiDE->aiDE',ph,np.einsum('waiDE,yckEF,yckFG->waiDG',ab,ab,l))
    S1=np.einsum('ydkDE,ydkEF,waiFG->waiDG',ab,ab,ab)
    S2=1j*np.einsum('adg,wyk,ydkDE,wgiEF->waiDF',f,Kv.transpose(1,0,2),ab,ab)
    S3=np.einsum('ydc,wab,ydkDE,yckEF,wbiFG->waiDG',U,U,ab,a,a)
    S4=1j*np.einsum('ydc,wab,bcg,wyk,ydkDE,wgiEF->waiDF',U,U,f,Kv.transpose(1,0,2),ab,a)
    A4 = 2*(1/(2*np.pi))*c*(-g*g/(4*np.pi**2*np.sqrt(kp)))*np.einsum('w,waiDE->aiDE',ph,S1+S2-S3-S4)
    # term 5 (C B2), both soft regions -> factor 4
    Kwy=Kv.transpose(1,0,2)        # K(w-y) indexed [w,y]
    R1=np.einsum('adc,wyl,wce,ydf,yflDE,weiEF->waiDF',f,Kwy,U,U,a,a)
    R2=1j*np.einsum('adc,wyl,wce,ydf,efg,wyl,wgiDE->waiDE',f,Kwy,U,U,f,Kwy,a)
    R3=np.einsum('adc,wyl,ydlDE,wciEF->waiDF',f,Kwy,ab,ab)
    R4=1j*np.einsum('adc,wyl,cdg,wyl,wgiDE->waiDE',f,Kwy,f,Kwy,ab)
    A5 = 4*(1/(2*np.pi))*(g/(2*np.sqrt(2)*np.pi))*(-g*g/(4*np.pi**2*np.sqrt(kp)))*np.einsum('w,waiDE->aiDE',ph,R1+R2-R3-R4)
    Al=A1+A2+A3+A4+A5
    G1=(1/(2*np.pi)**3)*(np.einsum('aiDE,aiEF->DF',dag(A0),Al)+np.einsum('aiDE,aiEF->DF',dag(Al),A0))
    # ---- two gluons, q soft
    pre=(2/np.sqrt(2*np.pi))*(-g*g/(4*np.pi**2*np.sqrt(kp)))
    P1=np.einsum('w,wac,vbjDE,wciEF->vabijDF',ph,U,a,a)
    P2=1j*np.einsum('w,wac,cbg,wvj,wgiDE->vabijDE',ph,U,f,Kv.transpose(1,0,2),a)
    P3=np.einsum('w,vcb,vcjDE,waiEF->vabijDF',ph,U,ab,ab)
    P4=1j*np.einsum('w,vcb,acg,wvj,wgiDE->vabijDE',ph,U,f,Kv.transpose(1,0,2),ab)
    al1=pre*(P1+P2-P3-P4)
    pre2=(1/np.sqrt(2*np.pi))*(c*c/np.sqrt(kp))
    al2=pre2*np.einsum('w,vcb,vcjDE,waiEF->vabijDF',ph,U,ab,ab-Ua)
    al3=pre2*np.einsum('w,waiDE,vbjEF->vabijDF',ph,ab,np.einsum('vcb,vcjDE->vbjDE',U,ab)-a)
    al4=(2/np.sqrt(2*np.pi))*(g/(2*np.sqrt(2)*np.pi))*(c/np.sqrt(kp))*np.einsum('w,vdb,fda,wvj,wfiDE->vabijDE',ph,U,f,Kv.transpose(1,0,2),ab-Ua)
    al=al1+al2+al3+al4
    G23=(1/(2*np.pi)**3)*np.einsum('vabijDE,vabijEF->DF',dag(al),al)
    tot=E(G1+G23)
    # ---- prediction: -(alpha_s/2pi^2) Htilde O_LO
    V = np.zeros((S,8,2,D,D),complex)       # A0^a_i = sum_p U_p^{ab} V_p^b
    V += (c/np.sqrt(kp))*np.einsum('w,wbiDE->wbiDE',ph,a)
    V += -(c/np.sqrt(kp))*np.einsum('w,xwi,xbDE->xbiDE',ph,Kv,rho)
    G = (1/(2*np.pi)**3)*np.einsum('D,pEiDF,qeiFG,G->pqEe',psi.conj(),dag(V),V,psi)
    pred=(alphas/(2*np.pi**2))*minus_H(G)
    LO=E((1/(2*np.pi)**3)*np.einsum('aiDE,aiEF->DF',dag(A0),A0)).real
    LOG=np.einsum('pqEe,pEa,qea->',G,U,U).real
    extra={pt:E((1/(2*np.pi)**3)*(np.einsum('aiDE,aiEF->DF',dag(A0),A2p[pt])+np.einsum('aiDE,aiEF->DF',dag(A2p[pt]),A0))).real for pt in ['sym','comm','self']}
    return LO,LOG,tot.real,pred.real,extra




from scipy.linalg import expm
U0=np.array([adj(randSU3()) for _ in sites]); U=U0
rho,psi,D=projectile('dipole')
a = np.einsum('xwi,xaDE->waiDE',Kv,rho)
dag=lambda X: np.conj(np.swapaxes(X,-1,-2))
V = np.zeros((S,8,2,D,D),complex)
V += (c/np.sqrt(kp))*np.einsum('w,wbiDE->wbiDE',ph,a)
V += -(c/np.sqrt(kp))*np.einsum('w,xwi,xbDE->xbiDE',ph,Kv,rho)
G = (1/(2*np.pi)**3)*np.einsum('D,pEiDF,qeiFG,G->pqEe',psi.conj(),dag(V),V,psi)
def O(UU): return np.einsum('pqEe,pcE,qce->',G,UU,UU)
Tm=np.array([-1j*f[e] for e in range(8)])
def rot(UU,u,e,t,side):
    W=UU.copy(); R=expm(1j*t*Tm[e]).real if False else expm(1j*t*Tm[e])
    W=W.astype(complex); W[u]= (R@W[u]) if side=='L' else (W[u]@R); return W
h=1e-3
def JJ(u,e,s1,v,f_,s2):   # J_s1^e(u) J_s2^f(v) O  with J = -i d/dt
    val=0
    for a1,b1 in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        W=rot(rot(U.astype(complex),v,f_,b1*h,s2),u,e,a1*h,s1)
        val+=a1*b1*O(W)
    return -val/(4*h*h)
KK=np.einsum('xzi,yzi->xyz',Kv,Kv)
cm=np.einsum('zead,fda->zef',np.einsum('zba,ebc,zcd->zead',U,Tm,U),Tm).real/Nc
Ht=0
for u in range(S):
  for v in range(S):
    w=KK[u,v,:]
    if not np.any(w): continue
    for e in range(8):
        Ht+= w.sum()*(JJ(u,e,'L',v,e,'L')+JJ(u,e,'R',v,e,'R'))
        for f_ in range(8):
            cz=(w*cm[:,e,f_]).sum()
            if abs(cz)>1e-14: Ht+= -2*cz*JJ(u,e,'L',v,f_,'R')
print("numerical -Htilde O :", -Ht)
print("formula   -Htilde O :", minus_H(G))
