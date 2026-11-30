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
    elif kind=='baryon':
        pos=[1,5,6]; reps=['q','q','q']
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

def run(kind):
    rho,psi,D=projectile(kind)
    I=np.eye(D)
    a = np.einsum('xwi,xaDE->waiDE',Kv,rho)                         # a[w,a,i]
    rr= np.einsum('xab,xbDE->xaDE',U,rho)                           # U rho
    ab= np.einsum('xwi,xaDE->waiDE',Kv,rr)                          # abar[w,a,i]
    Ua= np.einsum('wab,wbiDE->waiDE',U,a)                           # (U a)(w)
    l = Ua-ab                                                       # (Ua - abar)
    mm=lambda A,B: np.einsum('...DE,...EF->...DF',A,B)
    n  = -(g*g/(8*np.pi**3))*np.einsum('vajDE,vajEF->DF',a,a)
    nb = -(g*g/(8*np.pi**3))*np.einsum('vajDE,vajEF->DF',ab,ab)
    A0 = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph,l)
    # one-gluon ln(vee/k+) pieces
    A1 = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, np.einsum('DE,waiEF->waiDF',nb,l)+np.einsum('waiDE,EF->waiDF',ab,nb-n))
    A2 = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, np.einsum('wab,DE,wbiEF->waiDF',U,n,a)-np.einsum('DE,waiEF->waiDF',nb,ab))
    # A3: (1/2pi) c (-g^2/(2pi^2 sqrt k)) sum_y [ab(y,c,k) ab(w,a,i) + i f^{ace} K^i(y-w) ab(y,e,k)] l(y,c,k)
    T1 = np.einsum('yckDE,waiEF,yckFG->waiDG',ab,ab,l)
    T2 = 1j*np.einsum('ace,ywi,yekDE,yckEF->waiDF',f,Kv,ab,l)
    A3 = (1/(2*np.pi))*c*(-g*g/(2*np.pi**2*np.sqrt(kp)))*np.einsum('w,waiDE->aiDE',ph,T1+T2)
    # A4: 2 (1/2pi) c (-g^2/(4pi^2 sqrt k)) sum_y ab(y,d,k)[ {ab(w,a,i)ab(y,d,k) + i f^{da g} ab(y,g,k)K^i(y-w)} - U^{dc}(y)U^{ab}(w){a(w,b,i)a(y,c,k) + i f^{cbg} a(y,g,k) K^i(y-w)} ]
    S1 = np.einsum('ydkDE,waiEF,ydkFG->waiDG',ab,ab,ab)
    S2 = 1j*np.einsum('dag,ywi,ydkDE,ygkEF->waiDF',f,Kv,ab,ab)
    S3 = np.einsum('ydc,wab,ydkDE,wbiEF,yckFG->waiDG',U,U,ab,a,a)
    S4 = 1j*np.einsum('ydc,wab,cbg,ywi,ydkDE,ygkEF->waiDF',U,U,f,Kv,ab,a)
    A4 = 2*(1/(2*np.pi))*c*(-g*g/(4*np.pi**2*np.sqrt(kp)))*np.einsum('w,waiDE->aiDE',ph,S1+S2-S3-S4)
    A1nc = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, -np.einsum('waiDE,EF->waiDF',ab,n)+np.einsum('wab,DE,wbiEF->waiDF',U,nb,a))
    A2AN = (c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph, np.einsum('wab,wbiDE,EF->waiDF',U,a,n)-np.einsum('waiDE,EF->waiDF',ab,nb))
    VAR={'commutator kept, NA (inputs)':A1+A2,'no commutator, NA (original)':A1nc+A2,
         'commutator kept, AN':A1+A2AN,'no commutator, AN':A1nc+A2AN}
    Al = A1+A2+A3+A4
    dag=lambda X: np.conj(np.swapaxes(X,-1,-2))
    G1 = (1/(2*np.pi)**3)*(np.einsum('aiDE,aiEF->DF',dag(A0),Al)+np.einsum('aiDE,aiEF->DF',dag(Al),A0))
    # two-gluon alphas (sqrt(q+) * amplitude), index [v,a,b,i,j]
    pre1=(2/np.sqrt(2*np.pi))*(-g*g/(4*np.pi**2*np.sqrt(kp)))
    # U^{ac}(w)[a(w,c,i)a(v,b,j) + i f^{bcg} a(v,g,j) K^i(v-w)] - U^{cb}(v)[ab(w,a,i)ab(v,c,j) + i f^{cag} ab(v,g,j) K^i(v-w)]
    P1 = np.einsum('w,wac,wciDE,vbjEF->vabijDF',ph,U,a,a)
    P2 = 1j*np.einsum('w,wac,bcg,vwi,vgjDE->vabijDE',ph,U,f,Kv,a)
    P3 = np.einsum('w,vcb,waiDE,vcjEF->vabijDF',ph,U,ab,ab)
    P4 = 1j*np.einsum('w,vcb,cag,vwi,vgjDE->vabijDE',ph,U,f,Kv,ab)
    al1 = pre1*(P1+P2-P3-P4)
    pre2=(1/np.sqrt(2*np.pi))*(c*c/np.sqrt(kp))
    al2 = pre2*np.einsum('w,vcb,vcjDE,waiEF->vabijDF',ph,U,ab,ab-Ua)
    al3 = pre2*np.einsum('w,waiDE,vbjEF->vabijDF',ph,ab, np.einsum('vcb,vcjDE->vbjDE',U,ab)-a)
    pre4=(2/np.sqrt(2*np.pi))*(g/(2*np.sqrt(2)*np.pi*np.sqrt(kp)))*c
    al4 = pre4*np.einsum('w,wvi,vdb,daf,vfjDE->vabijDE',ph,Kv,U,f,-l)
    al = al1+al2+al3+al4
    G23=(1/(2*np.pi)**3)*np.einsum('vabijDE,vabijEF->DF',dag(al),al)
    tot = psi.conj()@(G1+G23)@psi
    out={}
    for nm,X in VAR.items():
        Alx=X+A3+A4
        G1x=(1/(2*np.pi)**3)*(np.einsum('aiDE,aiEF->DF',dag(A0),Alx)+np.einsum('aiDE,aiEF->DF',dag(Alx),A0))
        out[nm]=(psi.conj()@(G1x+G23)@psi).real
    print(out, flush=True)
    # rho^2 BFKL prediction
    nxy=np.einsum('D,xaDE,yaEF,F->xy',psi.conj(),rho,rho,psi)
    UT=U.transpose(0,2,1)
    D_ = UT[:,None,:,:]-UT[None,:,:,:]          # [x,w] U^T(x)-U^T(w)
    E_ = U[:,None,:,:]-U[None,:,:,:]            # [y,w'] U(y)-U(w')
    F=np.einsum('w,v,xwi,yvi,xwab,yvba->xy',ph,ph.conj(),Kv,Kv,D_,E_)
    K=np.einsum('xzi,yzi->xyz',Kv,Kv)
    Kd=np.einsum('xxz->xz',K)
    M=Kd[:,None,:]+Kd[None,:,:]-2*K
    br=(-M*F[:,:,None] + 2*K*np.diag(F)[None,None,:]
        -K*(F[:,None,:].transpose(0,1,2)*0 + F[:,None,:]*0) )
    # build bracket explicitly
    Fxz=F[:,None,:]; Fzx=F.T[:,None,:]; Fyz=F[None,:,:]; Fzy=F.T[None,:,:]
    br=(-M*F[:,:,None] + 2*K*np.diag(F)[None,None,:]
        -K*(Fxz+Fzx+Fyz+Fzy) + 0.5*Kd[:,None,:]*(Fyz+Fzy) + 0.5*Kd[None,:,:]*(Fxz+Fzx))
    pred=(alphas/(4*np.pi**4*dA*kp))*(alphas*Nc/(2*np.pi**2))*np.einsum('xy,xyz->',nxy,br)
    LO=(alphas/(4*np.pi**4*dA*kp))*np.einsum('xy,xy->',nxy,F)
    LOomega=(1/(2*np.pi)**3)*(psi.conj()@np.einsum('aiDE,aiEF->DF',dag(A0),A0)@psi)
    return LO,LOomega,tot,pred


def exact_pred(kind):
    """Exact one-gluon (q+ >> k+) evolution: real emission of a gluon at z from all charges, the LO
    observable evaluated with the gluon as an extra source, minus the normalisation."""
    rho,psi,D=projectile(kind)
    a = np.einsum('xwi,xaDE->waiDE',Kv,rho)
    Tg=np.array([-1j*f[e] for e in range(8)])        # (T^e)_{bc}=-i f^{ebc}
    def OLO(rhot,Dt):
        rr=np.einsum('xab,xbDE->xaDE',U,rhot)
        aa=np.einsum('xwi,xaDE->waiDE',Kv,rhot); abb=np.einsum('xwi,xaDE->waiDE',Kv,rr)
        l=np.einsum('wab,wbiDE->waiDE',U,aa)-abb
        A0=(c/np.sqrt(kp))*np.einsum('w,waiDE->aiDE',ph,l)
        return (1/(2*np.pi)**3)*np.einsum('aiDE,aiEF->DF',np.conj(np.swapaxes(A0,-1,-2)),A0)
    O0=OLO(rho,D)
    n=-(g*g/(8*np.pi**3))*np.einsum('vajDE,vajEF->DF',a,a)
    virt=psi.conj()@(n@O0+O0@n)@psi
    real=0
    for z in range(S):
        rhot=np.einsum('xaDE,gh->xaDgEh',rho,np.eye(8)).reshape(S,8,D*8,D*8)
        rhot[z]+=np.einsum('DE,agh->aDgEh',np.eye(D),Tg).reshape(8,D*8,D*8)
        Ot=OLO(rhot,D*8).reshape(D,8,D,8)
        # sum_j a^e_j(z)^dag [O]_{e e'} a^{e'}_j(z)
        real+=np.einsum('D,ejDE,EeFh,hjFG,G->',psi.conj(),a[z],Ot,a[z],psi)
    real*= (1/(2*np.pi))*abs(c)**2
    return real+virt
for kind in ['dipole','baryon']:
    LO,LOo,tot,pred=run(kind)
    ex=exact_pred(kind)
    print(f"{kind:7s} LO: formula {LO.real:+.6e} amplitudes {LOo.real:+.6e} | ln(vee/k+) coefficient: Omega {tot.real:+.8e}  exact {ex.real:+.8e}  BFKL(rho^2) {pred.real:+.8e}", flush=True)
