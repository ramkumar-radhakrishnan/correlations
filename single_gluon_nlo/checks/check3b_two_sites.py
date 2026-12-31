"""Same, with two valence spins at different 'positions' (different couplings) so that rho_Q rho_P does not commute with rho_K."""
import numpy as np, itertools
sg=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
S1=[np.kron(q,np.eye(2)) for q in sg]; S2=[np.kron(np.eye(2),q) for q in sg]
E,e=1.0,0.7; kap=(1.0,0.3); pi=(0.8,-0.5)
rK=[kap[0]*S1[a]+kap[1]*S2[a] for a in range(3)]; rP=[pi[0]*S1[a]+pi[1]*S2[a] for a in range(3)]
C=lambda a,b:a@b-b@a
basis=[o for o in itertools.product(range(4),repeat=6) if sum(o)<=3]; idx={o:i for i,o in enumerate(basis)}; n=len(basis)
en=np.array([E*sum(o[:3])+e*sum(o[3:]) for o in basis])
def ad(m):
    M=np.zeros((n,n))
    for o,i in idx.items():
        q=list(o);q[m]+=1;q=tuple(q)
        if q in idx: M[idx[q],i]=np.sqrt(o[m]+1)
    return M
A=[ad(m) for m in range(6)]
V=[sum(np.kron(A[m]+A[m].T,rK[m]) for m in range(3)),sum(np.kron(A[m]+A[m].T,rP[m-3]) for m in range(3,6))]
H0=np.kron(np.diag(en),np.eye(4)); i0=idx[(0,)*6]; ik=[idx[tuple(int(j==m) for j in range(6))] for m in range(3)]
QP=sum(q@q for q in rP)
def run(coul):
    VC=np.kron(np.eye(n),QP)/e*coul
    def comp(gk,gp):
        w,v=np.linalg.eigh(H0+gk*V[0]+gp*V[1]+gp*gp*VC); v=v[:,:4]; c=v[4*i0:4*i0+4]
        Om=v@np.linalg.inv(c); ew,ev=np.linalg.eigh(Om.conj().T@Om); Om=Om@(ev/np.sqrt(ew))@ev.conj().T
        return np.array([Om[4*i:4*i+4] for i in ik])
    c=lambda a,b:(comp(a,b)-comp(-a,b))/2
    g3=lambda h:(c(h,h)-c(h,1e-9))/h**3; h=.02
    return (4*g3(h/2)-g3(h))/3
base=lambda a:(e/(E+e))*sum(q@C(q,rK[a]) for q in rP)
bloch=np.array([base(a)+.5*rK[a]@QP for a in range(3)])/(E*e*e)
lm=np.array([base(a)+.5*QP@rK[a] for a in range(3)])/(E*e*e)
extra=np.array([(e/E)*C(rK[a],QP) for a in range(3)])/(E*e*e)
r0,r1=run(0),run(1)
print('3b no Coulomb term : |num-(Bloch+(e/E)[K,QP])| = %.1e'%abs(r0-bloch-extra).max(),'| size %.2f'%abs(r0).max())
print('3c with Coulomb    : |num-Bloch order 1/2 K QP| = %.1e'%abs(r1-bloch).max(),' |num-order 1/2 QP K| = %.1e'%abs(r1-lm).max())
