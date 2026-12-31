"""Independent oracle.  Colour-dressed tree amplitudes  i(p) + A^-(q) -> 1 2 3  in the light-cone gauge A^+=0, by
Berends-Giele recursion with the ordinary covariant Feynman rules (Peskin conventions, D = d - i g A^a t^a, g=1).
No light-cone perturbation theory is used here.  v^pm=(v0 pm v3)/sqrt2.  The target field has only A^- != 0."""
import numpy as np, itertools
s2=np.sqrt(2.)
sig=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
I2=np.eye(2);Z=np.zeros((2,2))
g0=np.block([[I2,Z],[Z,-I2]]).astype(complex); gi=[np.block([[Z,s],[-s,Z]]) for s in sig]
GAM=[g0]+gi; MET=np.diag([1.,-1,-1,-1])
def vec(pp,pm,x,y): return np.array([(pp+pm)/s2,x,y,(pp-pm)/s2],complex)
nvec=vec(0,1,0,0)               # n.v = v^+ ;  A^mu = A^- n^mu
def dot(a,b): return a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]
def slash(a): return a[0]*GAM[0]-a[1]*GAM[1]-a[2]*GAM[2]-a[3]*GAM[3]
def mom(pp,k,m): return vec(pp,(k@k+m*m)/(2*pp),*k)
CH={+1:np.array([1,0,1,0],complex)/s2,-1:np.array([0,1,0,-1],complex)/s2}
def U(pp,k,m,L):  # Lepage-Brodsky
    kp=s2*pp; return (kp*np.eye(4)+g0*m+g0@gi[0]*k[0]+g0@gi[1]*k[1])@CH[L]/np.sqrt(kp)
def Vv(pp,k,m,L):
    kp=s2*pp; return (kp*np.eye(4)-g0*m+g0@gi[0]*k[0]+g0@gi[1]*k[1])@CH[-L]/np.sqrt(kp)
def eps(r,pp,k): return vec(0,k[r]/pp,1.*(r==0),1.*(r==1))
def sun(N):
    T=[]
    for a in range(N):
        for b in range(a+1,N):
            m=np.zeros((N,N),complex);m[a,b]=m[b,a]=.5;T.append(m)
            m=np.zeros((N,N),complex);m[a,b]=-.5j;m[b,a]=.5j;T.append(m)
    for l in range(1,N):
        m=np.zeros((N,N),complex)
        for j in range(l): m[j,j]=1
        m[l,l]=-l; T.append(m/np.sqrt(2*l*(l+1)))
    T=np.array(T); f=np.real(-2j*np.einsum('aij,bjk,cki->abc',T,T,T)+2j*np.einsum('bij,ajk,cki->abc',T,T,T))
    return T,f
N=3; T,F=sun(N); FF=np.einsum('abe,cde->abcd',F,F)
def prop(k):   # gluon LC-gauge propagator, contravariant indices
    k2=dot(k,k); kp=dot(nvec,k)
    return 1j/k2*(-MET+(np.outer(nvec,k)+np.outer(k,nvec))/kp)
def low(J): return J@MET
def v3(k1,J1,k2,J2):
    """vertex with two currents J[a,mu] (momenta k flowing INTO the vertex), open index: covariant-lowered, 3rd momentum -(k1+k2)"""
    k3=-(k1+k2); J12=np.einsum('am,bm->ab',J1,low(J2))
    A=np.einsum('ab,m->abm',J12,low((k1-k2)[None])[0])
    B=np.einsum('a,bm->abm',J1@low((k2-k3)[None])[0],low(J2))
    C=np.einsum('b,am->abm',J2@low((k3-k1)[None])[0],low(J1))
    return np.einsum('abc,abm->cm',F,A+B+C)
def v4(J1,J2,J3):  # -i[f abe f cde (g_mr g_ns - g_ms g_nr)+...], open index d,s (lowered)
    d12=np.einsum('am,bm->ab',J1,low(J2));d13=np.einsum('am,bm->ab',J1,low(J3));d23=np.einsum('am,bm->ab',J2,low(J3))
    L1,L2,L3=low(J1),low(J2),low(J3)
    r =np.einsum('abcd,ac,bs->ds',FF,d13,L2)-np.einsum('abcd,as,bc->ds',FF,L1,d23)
    r+=np.einsum('acbd,ab,cs->ds',FF,d12,L3)-np.einsum('acbd,as,bc->ds',FF,L1,d23)
    r+=np.einsum('adbc,ab,cs->ds',FF,d12,L3)-np.einsum('adbc,ac,bs->ds',FF,d13,L2)
    return -1j*r
def tree(legs, root):
    """legs: list of dict(kind 'g','q','qb','A', p(out), wf, col, fl, m). root: dict(kind 'g'/'q', p(in), wf, col, fl, m).
    returns i*M."""
    n=len(legs); full=(1<<n)-1; P={};G={};QB={};QV={}   # QB[(S,fl)] row spinor x colour ; QV column
    def add(d,k,v): d[k]=d[k]+v if k in d else v
    for S in range(1,full+1): P[S]=sum(legs[i]['p'] for i in range(n) if S>>i&1)
    def splits(S,ordered=True):
        A=(S-1)&S
        while A:
            if ordered or A>S^A: yield A,S^A
            A=(A-1)&S
    fls={}
    for l in legs:
        if l['kind'] in('q','qb'): fls[l['fl']]=l['m']
    def gvert(S):  # open lowered index amplitude for gluon out of S (momenta of currents flow into the vertex as -P)
        r=np.zeros((len(T),4),complex)
        for A,B in splits(S,False):
            if A in G and B in G: r=r+v3(-P[A],G[A],-P[B],G[B])
        for A,BC in splits(S):
            if A not in G: continue
            for B,C in splits(BC):
                if A>B>C and B in G and C in G: r=r+v4(G[A],G[B],G[C])
        for A,B in splits(S):
            for fl in fls:
                if (A,fl) in QB and (B,fl) in QV:
                    r=r+1j*np.einsum('si,mst,aij,tj->am',QB[A,fl],np.array(GAM),T,QV[B,fl])@MET
        return r
    def qvert(S,fl):   # row spinor
        r=np.zeros((4,N),complex)
        for A,B in splits(S):
            if (A,fl) in QB and B in G: r=r+1j*np.einsum('si,ast,aij->tj',QB[A,fl],np.array([slash(x) for x in G[B]]),T)
        return r
    def qbvert(S,fl):
        r=np.zeros((4,N),complex)
        for A,B in splits(S):
            if (A,fl) in QV and B in G: r=r+1j*np.einsum('ast,aij,tj->si',np.array([slash(x) for x in G[B]]),T,QV[A,fl])
        return r
    cnt=lambda S: bin(S).count('1')
    for S in sorted(range(1,full),key=cnt):
        if cnt(S)==1:
            l=legs[[i for i in range(n) if S>>i&1][0]]
            if l['kind'] in('g','A'): G[S]=np.outer(l['col'],l['wf'])
            elif l['kind']=='q': QB[S,l['fl']]=np.outer(l['wf'],l['col'])
            else: QV[S,l['fl']]=np.outer(l['wf'],l['col'])
            continue
        k=P[S]; r=gvert(S)
        if np.abs(r).max()>0: G[S]=r@prop(k)
        for fl,m in fls.items():
            r=qvert(S,fl)
            if np.abs(r).max()>0: QB[S,fl]=np.einsum('si,st->ti',r,1j*(slash(k)+m*np.eye(4))/(dot(k,k)-m*m))
            r=qbvert(S,fl)
            if np.abs(r).max()>0: QV[S,fl]=np.einsum('st,ti->si',1j*(-slash(k)+m*np.eye(4))/(dot(k,k)-m*m),r)
    if root['kind']=='g': return np.einsum('am,a,m->',gvert(full),root['col'],root['wf'])
    return np.einsum('si,s,i->',qvert(full,root['fl']),root['wf'],root['col'])
