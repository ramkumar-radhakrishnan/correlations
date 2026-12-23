import numpy as np, itertools
N=3
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j; l[6][2,1]=1j; l[7]=np.diag([1,1,-2])/np.sqrt(3)
t=l/2
f=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((t[a]@t[b]-t[b]@t[a])@t[c]))
T=-1j*f
def U(al):
    H=np.einsum('a,abc->bc',al,T); w,v=np.linalg.eigh(H)
    return np.real(v@np.diag(np.exp(1j*w))@v.conj().T)
Ud=lambda M:M.T
tr=np.trace
def TT(A,B): return sum(tr(T[e]@A@T[e]@B) for e in range(8)).real
def quad(F,pts,h=2e-3):
    """coefficient of G(p_i,p_j) in <F> at second order in alpha, <a_i^a a_j^b>=delta^{ab} G_ij"""
    Z={p:np.zeros(8) for p in pts}
    def ev(sh):
        al=dict(Z); 
        for p,v in sh.items(): al=dict(al); al[p]=al[p]+v
        return F({p:U(al[p]) for p in pts})
    F0=ev({}); out={}
    for i,p in enumerate(pts):
        for q in pts[i:]:
            s=0.
            for a in range(8):
                e=np.zeros(8); e[a]=h
                if p==q: s+=0.5*(ev({p:e})+ev({p:-e})-2*F0)/h**2
                else:   s+=(ev({p:e,q:e})-ev({p:e,q:-e})-ev({p:-e,q:e})+ev({p:-e,q:-e}))/(4*h*h)
            if abs(s)>1e-6: out[(p,q)]=round(s,4)
    return F0,out
