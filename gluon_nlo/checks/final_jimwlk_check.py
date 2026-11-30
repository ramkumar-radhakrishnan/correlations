r"""Lattice check of the JIMWLK block of Final_terms.tex (compact, rho^2-only form).

Evaluates the bracket multiplying (1/(2pi)^3) g^4/(16 pi^5) (1/k+) ln(k+/Lambda) with explicit
SU(3) charges (singlet dipole / baryon), and compares it with -Htilde acting on the LO
observable O_LO = A0^dag A0, normalised the same way.  Setup (lattice, U, charges, minus_H)
is taken verbatim from jimwlk_numH.py.
"""
import numpy as np, sys
src=open('jimwlk_numH.py').read().split('def run(kind)')[0]
exec(src)
seed=int(sys.argv[1]) if len(sys.argv)>1 else 7
rng=np.random.default_rng(seed)
U=np.array([adj(randSU3()) for _ in sites])
Kd=np.einsum('xzi,xzi->xz',Kv,Kv)          # 1/(x-z)^2, zero at x=z
KK=lambda: None
def KX(A,B): return np.einsum('azi,bzi->abz',Kv,Kv)   # K(a-z).K(b-z) [a,b,z]
K2=np.einsum('azi,bzi->abz',Kv,Kv)
W=np.einsum('xwi,ypi,w,p->xywp',Kv,Kv,ph,ph.conj())   # K(x-w).K(x'-w') e^{-ik(w-w')}, [x,x',w,w']
ff=np.einsum('abc,deh->abcdeh',f,f)
ffa=np.einsum('abc,ade->bcde',f,f)

def bracket(R):
    """R[x',b,x,c] = <rho^b(x') rho^c(x)>.  Returns the bracket of the compact NLO formula."""
    e=np.einsum; t=0
    # ---- 1/(x-z)^2
    Kz=Kd.sum(1)   # sum_z 1/(x-z)^2
    t+= 2*Nc*e('xywp,x,pab,xac,ybxc->',W,Kz,U,U,R)-2*Nc*e('xywp,x,yab,xac,ybxc->',W,Kz,U,U,R)
    t+= 2*e('xywp,xz,abcdeh,zda,pel,xhb,ylxc->',W,Kd,ff,U,U,U,R)-2*e('xywp,xz,abcdeh,zda,yel,xhb,ylxc->',W,Kd,ff,U,U,U,R)
    # ---- 1/(x'-z)^2
    Kzy=Kd.sum(1)
    t+= 2*Nc*e('xywp,y,yab,wac,ybxc->',W,Kzy,U,U,R)-2*Nc*e('xywp,y,yab,xac,ybxc->',W,Kzy,U,U,R)
    t+= 2*e('xywp,yz,abcdeh,zda,wel,yhb,ycxl->',W,Kd,ff,U,U,U,R)-2*e('xywp,yz,abcdeh,zda,xel,yhb,ycxl->',W,Kd,ff,U,U,U,R)
    # ---- K(x-z).K(x'-z)
    t+= 2*Nc*e('xywp,xyz,yab,xac,ybxc->',W,K2,U,U,R)+2*e('xywp,xyz,bcde,yhb,xhd,ycxe->',W,K2,ffa,U,U,R)
    t+=-2*e('xywp,xyz,abcdeh,zda,xeb,yhl,ylxc->',W,K2,ff,U,U,U,R)-2*e('xywp,xyz,abcdeh,zda,yeb,xhl,ycxl->',W,K2,ff,U,U,U,R)
    # ---- 1/(w-z)^2
    t+=-2*Nc*e('xywp,w,pab,wac,ybxc->',W,Kz,U,U,R)+2*Nc*e('xywp,w,yab,wac,ybxc->',W,Kz,U,U,R)
    t+=-2*e('xywp,wz,abcdeh,zda,pel,whb,ylxc->',W,Kd,ff,U,U,U,R)+2*e('xywp,wz,abcdeh,zda,yel,whb,ylxc->',W,Kd,ff,U,U,U,R)
    # ---- 1/(w'-z)^2
    t+=-2*Nc*e('xywp,p,pab,wac,ybxc->',W,Kz,U,U,R)+2*Nc*e('xywp,p,pab,xac,ybxc->',W,Kz,U,U,R)
    t+=-2*e('xywp,pz,abcdeh,zda,wel,phb,ycxl->',W,Kd,ff,U,U,U,R)+2*e('xywp,pz,abcdeh,zda,xel,phb,ycxl->',W,Kd,ff,U,U,U,R)
    # ---- K(w-z).K(w'-z)
    t+= 2*Nc*e('xywp,wpz,pab,wac,ybxc->',W,K2,U,U,R)+2*e('xywp,wpz,bcde,phb,whd,ycxe->',W,K2,ffa,U,U,R)
    t+=-2*e('xywp,wpz,abcdeh,zda,web,phl,ylxc->',W,K2,ff,U,U,U,R)-2*e('xywp,wpz,abcdeh,zda,peb,whl,ycxl->',W,K2,ff,U,U,U,R)
    # ---- K(x-z).K(w'-z)
    t+=-2*Nc*e('xywp,xpz,pab,xac,ybxc->',W,K2,U,U,R)-2*e('xywp,xpz,bcde,phb,xhd,ycxe->',W,K2,ffa,U,U,R)
    t+= 2*e('xywp,xpz,abcdeh,zda,xeb,phl,ylxc->',W,K2,ff,U,U,U,R)+2*e('xywp,xpz,abcdeh,zda,peb,xhl,ycxl->',W,K2,ff,U,U,U,R)
    # ---- K(x'-z).K(w-z)
    t+=-2*Nc*e('xywp,ywz,yab,wac,ybxc->',W,K2,U,U,R)-2*e('xywp,ywz,bcde,yhb,whd,ycxe->',W,K2,ffa,U,U,R)
    t+= 2*e('xywp,ywz,abcdeh,zda,web,yhl,ylxc->',W,K2,ff,U,U,U,R)+2*e('xywp,ywz,abcdeh,zda,yeb,whl,ycxl->',W,K2,ff,U,U,U,R)
    return t

def check(kind,pos=None):
    global projectile
    rho,psi,D=projectile(kind)
    R=np.einsum('D,ybDE,xcEF,F->ybxc',psi.conj(),rho,rho,psi)
    a=np.einsum('xwi,xaDE->waiDE',Kv,rho)
    dag=lambda X: np.conj(np.swapaxes(X,-1,-2))
    V=(c/np.sqrt(kp))*np.einsum('w,wbiDE->wbiDE',ph,a)-(c/np.sqrt(kp))*np.einsum('w,xwi,xbDE->xbiDE',ph,Kv,rho)
    G=(1/(2*np.pi)**3)*np.einsum('D,pEiDF,qeiFG,G->pqEe',psi.conj(),dag(V),V,psi)
    norm=(1/(2*np.pi)**3)*abs(c)**2/kp
    mH=minus_H(G)/norm
    br=bracket(R)
    # LO check in the same notation: O_LO/norm = sum W [U(w')-U(x')]^{ab}[U(w)-U(x)]^{ac} R[x',b,x,c]
    LO=np.einsum('pqEe,pcE,qce->',G,U,U)/norm
    D_=np.einsum('xywp,pab,wac,ybxc->',W,U,U,R)-np.einsum('xywp,yab,wac,ybxc->',W,U,U,R)-np.einsum('xywp,pab,xac,ybxc->',W,U,U,R)+np.einsum('xywp,yab,xac,ybxc->',W,U,U,R)
    print(f"{kind:8s} LO(G)={LO.real:+.6e} LO(R)={D_.real:+.6e} | user bracket={br.real:+.8e}{br.imag:+.1e}i  -H O_LO={mH.real:+.8e}{mH.imag:+.1e}i  ratio={br.real/mH.real:.8f}")

for k in ['dipole','dipole2','dipole3']:
    check(k)

# arbitrary (non-singlet, non-symmetric) correlator R[x',b,x,c]: identity must hold term by term in G
Rr=rng.normal(size=(S,8,S,8))+1j*rng.normal(size=(S,8,S,8))
Wc=np.einsum('xwi,ypi,w,p->xywp',Kv,Kv,ph,ph.conj())
Vop=np.zeros((S,8,2,S,8),complex)   # V_p^{b}_i as linear map on rho(x,c)
for x in range(S):
    for w in range(S):
        Vop[w,:,:,x,:]+=ph[w]*np.einsum('i,bc->bic',Kv[x,w],np.eye(8))
        Vop[x,:,:,x,:]+=-ph[w]*np.einsum('i,bc->bic',Kv[x,w],np.eye(8))
G=np.einsum('pEiyb,qeixc,ybxc->pqEe',Vop.conj(),Vop,Rr)
print("arbitrary R: user bracket=",bracket(Rr)," -H O=",minus_H(G))
