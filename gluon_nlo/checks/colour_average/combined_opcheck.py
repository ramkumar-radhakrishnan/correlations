import numpy as np, sys
sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks/colour_average')
from su3 import f, adj, randV, N
ein=np.einsum
# fundamental generators
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1; l[6][1,2]=-1j; l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/np.sqrt(3); T=l/2
assert np.allclose(ein('aij,bjk->abik',T,T)-ein('bij,ajk->abik',T,T), 1j*ein('abc,cik->abik',f,T))
def charges(points, sites):
    """sites: list of distinct site names; points map to site. Return rho[pt] as (8,D,D) operators."""
    S=sorted(set(sites.values())); n=len(S); D=3**n
    rho={}
    for pt,s in sites.items():
        k=S.index(s); ops=[]
        for a in range(8):
            M=np.array([[1.]])
            for j in range(n): M=np.kron(M, T[a] if j==k else np.eye(3))
            ops.append(M)
        rho[pt]=np.array(ops)
    return rho, D
rng=np.random.default_rng(11)
def Ws(names, same=None):
    U={p:adj(randV(rng)) for p in names}
    if same:
        for a,b in same: U[b]=U[a]
    return U
def op3(Ctensor, r1, r2, r3):   # sum C^{pqr} rho1^p rho2^q rho3^r
    return ein('pqr,pij,qjk,rkl->il',Ctensor,r1,r2,r3)
def op2(C, r1, r2): return ein('pq,pij,qjk->ik',C,r1,r2)
E=np.eye(8)
def check(name,lhs,rhs): print(f'{name}: max|lhs-rhs|={np.abs(lhs-rhs).max():.2e}  (|lhs|={np.abs(lhs).max():.2e})')
