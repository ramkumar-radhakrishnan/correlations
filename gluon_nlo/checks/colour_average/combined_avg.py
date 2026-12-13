# end-to-end check of the averaged combinations A and B on a baryon (qqq singlet) projectile
import sys, itertools, numpy as np
sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks/colour_average')
from su3 import f,d,T,D,randV,adj,N
ein=np.einsum; Tr=np.trace; H=lambda M:M.T
# fundamental generators
lam=np.zeros((8,3,3),complex)
lam[0][0,1]=lam[0][1,0]=1; lam[1][0,1]=-1j; lam[1][1,0]=1j; lam[2][0,0]=1; lam[2][1,1]=-1
lam[3][0,2]=lam[3][2,0]=1; lam[4][0,2]=-1j; lam[4][2,0]=1j; lam[5][1,2]=lam[5][2,1]=1
lam[6][1,2]=-1j; lam[6][2,1]=1j; lam[7]=np.diag([1,1,-2])/np.sqrt(3); t=lam/2
# check f convention matches
fc=np.array([[[ -2j*Tr((t[a]@t[b]-t[b]@t[a])@t[c]) for c in range(8)] for b in range(8)] for a in range(8)]).real
assert np.allclose(fc,f), 'f convention'
I3=np.eye(3)
def rho(a,s):
    ops=[I3,I3,I3]; ops[s]=t[a]; return np.kron(np.kron(ops[0],ops[1]),ops[2])
R=[[rho(a,s) for a in range(8)] for s in range(3)]
eps=np.zeros((3,3,3))
for p in itertools.permutations(range(3)):
    eps[p]=np.linalg.det(np.eye(3)[list(p)])
psi=eps.reshape(27)/np.sqrt(6)
ev=lambda M: psi.conj()@M@psi
def n(u,v): return sum(ev(R[u][f_]@R[v][f_]) for f_ in range(8))
def sigma(u1,u2,u3):
    tot=0
    for p in itertools.permutations(range(3)):
        us=[u1,u2,u3]
        for e,f_,g in zip(*np.nonzero(np.abs(d)>1e-12)):
            idx=[e,f_,g]
            M=R[us[p[0]]][idx[p[0]]]@R[us[p[1]]][idx[p[1]]]@R[us[p[2]]][idx[p[2]]]
            tot+=d[e,f_,g]*ev(M)
    return tot/6
def E3(u1,u2,u3):
    return np.array([[[ev(R[u1][a]@R[u2][b]@R[u3][c]) for c in range(8)] for b in range(8)] for a in range(8)])
def E2(u1,u2):
    return np.array([[ev(R[u1][a]@R[u2][b]) for b in range(8)] for a in range(8)])
rng=np.random.default_rng(5)
siteU=[adj(randV(rng)) for _ in range(3)]
Ux={k:adj(randV(rng)) for k in ["w","w'","z","y'"]}
cs=lambda u:2*N/((N**2-4)*(N**2-1))
worst=0
for xp,y,x in itertools.product(range(3),repeat=3):
    U=dict(Ux); U["x'"]=siteU[xp]; U['y']=siteU[y]; U['x']=siteU[x]
    dl=lambda a,b: 1.0 if a==b else 0.0
    # ---- A: direct
    Dl=U["w'"]-U["x'"]
    F2=ein('cbr,ac->abr',f,U['w'])-ein('acd,cb,dr->abr',f,U['z'],U['x'])
    CA=ein('ap,abr->pbr',Dl,F2)
    E=E3(xp,y,x); E_=E3(y,xp,x).transpose(1,0,2)
    W=U["x'"]-U['z']
    QA=ein('ach,hg,cb,abr->gr',f,U["x'"],W,F2)
    dirA=ein('pbr,pbr',CA,E+E_)+1j*dl(xp,y)*ein('gr,gr',QA,E2(xp,x))
    def PhiA(Uxp):
        Dl_=U["w'"]-Uxp
        return N*Tr(H(Dl_)@U['w'])-sum(Tr(T[e]@H(U['x'])@U['z']@T[e]@H(Dl_)@U['x']) for e in range(8))
    sA=-1j*sum(Tr(T[h]@H(U['x'])@U['z']@D[h]@H(Dl)@U['x']) for h in range(8))
    qA=sum(Tr(T[e]@H(U['w'])@U["x'"]@T[e]@H(W)@U['w']) for e in range(8))-sum(Tr(T[e]@U["x'"]@H(U['x'])@T[e]@U['z']@H(W)) for e in range(8))
    forA=cs(0)*sigma(xp,y,x)*sA+1j/(N**2-1)*(dl(y,x)*n(xp,x)*PhiA(U["x'"])-dl(xp,x)*n(x,y)*PhiA(U['x'])+dl(xp,y)*n(xp,x)*qA)
    # ---- B: direct
    L=U["y'"]-U["x'"]; D1=U['w']-U['y']; D2=U['z']-U['x']
    CB=ein('kja,kp,ac,jb->pcb',f,L,D1,D2)
    QB=ein('kja,kp,je,ad,deg->pg',f,L,U['x'],U['w'],f)-ein('kja,kp,ad,jb,dbg->pg',f,L,U['x'],U['z'],f)
    dirB=ein('pcb,pcb',CB,E3(xp,y,x)+E3(xp,x,y).transpose(0,2,1))+1j*dl(y,x)*ein('pg,pg',QB,E2(xp,x))
    def trs(O_list,M1,M2,G):
        return sum(sg*sum(Tr(T[h]@H(O)@M1@G[h]@H(M2)@O) for h in range(8)) for O,sg in O_list)
    def PhiB(Uy,Uxp):
        L_=U["y'"]-Uxp
        return -trs([(U['w'],1),(Uy,-1)],D2,L_,T)
    sB=1j*trs([(U['w'],1),(U['y'],-1)],D2,L,D)
    qB=sum(-Tr(T[e]@H(U['w'])@U['x']@T[e]@H(L)@U['w'])+Tr(T[e]@H(U['x'])@U['z']@T[e]@H(L)@U['x']) for e in range(8))
    forB=cs(0)*sigma(xp,y,x)*sB+1j/(N**2-1)*(dl(xp,y)*n(xp,x)*PhiB(U["x'"],U["x'"])-dl(xp,x)*n(xp,y)*PhiB(U['y'],U['x'])+dl(y,x)*n(xp,x)*qB)
    eA=abs(dirA-forA)/(abs(dirA)+1e-12); eB=abs(dirB-forB)/(abs(dirB)+1e-12)
    worst=max(worst,eA,eB)
    print((xp,y,x),'A %.1e'%eA,'B %.1e'%eB, 'sizes %.2f %.2f'%(abs(dirA),abs(dirB)))
print('worst',worst)
