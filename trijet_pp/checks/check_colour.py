"""Check C: every partonic S-matrix of the paper (finite N_c, in terms of fundamental Wilson lines) against the defining traces with
adjoint Wilson lines, for random SU(3) matrices; coincidence limits; large-N_c limits of the ggg correlators (N=3,4,5,6 scaling)."""
import numpy as np, itertools
from feynman import sun
rng=np.random.default_rng(5); dag=lambda M:M.conj().T
def rsu(N):
    q,r=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))); q=q@np.diag(np.diag(r)/abs(np.diag(r))); return q/np.linalg.det(q)**(1/N)
def adj(V,T): return 2*np.einsum('aij,jk,bkl,li->ab',T,V,T,dag(V)).real   # U^{ab}=2tr(t^a V t^b V^+)
def S3(ch,c,V,T,F):  # V=(Vx,Vy,Vz); returns tensor [i,1,2,3]
    x,y,z=V; f=1j*F; U=[adj(v,T) for v in V]
    if ch=='qgg':
        A=np.einsum('cik,bkj->jibc',T,T); B=np.einsum('bik,ckj->jibc',T,T); X={'A':A,'B':B,'C':B-A}[c]
        return np.einsum('jkde,ik,bd,ce->jibc',X,x,U[1],U[2])
    if ch=='gQQg':
        A=np.einsum('aik,ckj->aijc',T,T); B=np.einsum('cik,akj->aijc',T,T); X={'A':A,'B':B,'C':A-B}[c]
        return np.einsum('akld,ik,lj,cd->aijc',X,x,dag(y),U[2])
    if ch=='qQQ': return np.einsum('ekj,emn,ik,lm,np->jilp',T,T,x,y,dag(z))
    if ch=='qQQx': return np.einsum('ekj,emn,lk,im,np->jilp',T,T,y,x,dag(z))
    if ch=='ggg':
        X={'A':np.einsum('ian,nbc->iabc',f,f),'B':np.einsum('ibn,nca->iabc',f,f),'C':np.einsum('icn,nab->iabc',f,f)}[c]
        return np.einsum('ijkl,aj,bk,cl->iabc',X,*U)
def run(N):
    T,F=sun(N); tr=np.trace; V=[rsu(N) for _ in range(3)]; W=[rsu(N) for _ in range(3)]; x,y,z=V; X,Y,Z=W
    S=lambda a,b: tr(a@dag(b))/N; Q=lambda a,b,c,d: tr(a@dag(b)@c@dag(d))/N
    def L(*v): 
        M=np.eye(N)
        for i,u in enumerate(v): M=M@(u if i%2==0 else dag(u))
        return tr(M)/N
    ex=lambda ch,c,d: np.vdot(S3(ch,d,W,T,F),S3(ch,c,V,T,F)); o=[]
    n=N
    o+=[('qgg AA',ex('qgg','A','A'), n**3/4*(S(y,Y)*Q(z,y,Y,Z)*Q(x,z,Z,X)-(S(y,Y)*Q(x,y,Y,X)+S(z,Z)*Q(x,z,Z,X))/n**2+S(x,X)/n**4))]
    o+=[('qgg BB',ex('qgg','B','B'), n**3/4*(S(z,Z)*Q(y,z,Z,Y)*Q(x,y,Y,X)-(S(z,Z)*Q(x,z,Z,X)+S(y,Y)*Q(x,y,Y,X))/n**2+S(x,X)/n**4))]
    o+=[('qgg AB',ex('qgg','A','B'), n/4*(L(x,z,Z,Y,y,Z,z,y,Y,X)-S(z,Z)*Q(x,z,Z,X)-S(y,Y)*Q(x,y,Y,X)+S(x,X)/n**2))]
    o+=[('gQQg AA',ex('gQQg','A','A'), n**3/4*(S(x,X)*S(Z,z)*Q(z,y,Y,Z)-(Q(z,y,Y,Z)*Q(x,z,Z,X)+S(x,X)*S(Y,y))/n**2+Q(x,y,Y,X)/n**4))]
    o+=[('gQQg BB',ex('gQQg','B','B'), n**3/4*(S(Y,y)*S(z,Z)*Q(x,z,Z,X)-(Q(z,y,Y,Z)*Q(x,z,Z,X)+S(x,X)*S(Y,y))/n**2+Q(x,y,Y,X)/n**4))]
    o+=[('gQQg AB',ex('gQQg','A','B'), n/4*(L(x,Z,z,y,Y,z,Z,X)-S(Y,y)*S(x,X)-Q(z,y,Y,Z)*Q(x,z,Z,X)+Q(x,y,Y,X)/n**2))]
    s6a=L(x,z,Z,Y,y,X); s6b=L(x,Y,y,z,Z,X)
    o+=[('qQQ dir',ex('qQQ','A','A'), n**2/4*(S(y,Y)*Q(x,z,Z,X)-(s6a+s6b-S(x,X)*Q(y,z,Z,Y))/n**2))]
    o+=[('qQQ exch',np.vdot(S3('qQQx','A',W,T,F),S3('qQQ','A',V,T,F)), n/4*(s6a-S(y,Y)*Q(x,z,Z,X)-S(x,X)*Q(y,z,Z,Y)+s6b/n**2))]
    return o,(V,W,T,F,S,Q)
if __name__=='__main__':
    for N in (2,3,4):
        o,_=run(N); print('N=%d'%N,' '.join('%s:%.1e'%(a,abs(b-c)/abs(b)) for a,b,c in o))
    # coincidence limits
    N=3; T,F=sun(N); x,y,z,w=[rsu(N) for _ in range(4)]
    one=np.eye(N); f=1j*F
    u=lambda v:adj(v,T)
    lim={'qgg A':(S3('qgg','A',(y,x,y),T,F),np.einsum('cik,kl,dlj,bd->jibc',T,y,T,u(x))),       # quark(1),gluon3 -> y' ; gluon 2 at x
         'qgg C':(S3('qgg','C',(x,y,y),T,F),np.einsum('nbc,ik,dkj,nd->jibc',f,x,T,u(y))),
         'gQQg A':(S3('gQQg','A',(x,y,y),T,F),np.einsum('ik,akl,lm,cmj->aijc',x,T,dag(y),T)),
         'gQQg B':(S3('gQQg','B',(x,y,x),T,F),np.einsum('cik,kl,alm,mj->aijc',T,x,T,dag(y))),
         'gQQg C':(S3('gQQg','C',(x,x,z),T,F),np.einsum('nij,adm,cd,nm->aijc',T,f,u(z),u(x))),
         'qQQ':(S3('qQQ','A',(x,y,y),T,F),np.einsum('alp,ab,ik,bkj->jilp',T,u(y),x,T)),
         'ggg A':(S3('ggg','A',(x,y,y),T,F),np.einsum('nbc,nm,idm,ad->iabc',f,u(y),f,u(x))),
         'initial qgg A':(S3('qgg','A',(w,w,w),T,F),np.einsum('cik,bkl,lj->jibc',T,T,w)),
         'initial gQQg B':(S3('gQQg','B',(w,w,w),T,F),np.einsum('cik,dkj,da->aijc',T,T,u(w))),
         'initial ggg A':(S3('ggg','A',(w,w,w),T,F),np.einsum('dan,nbc,di->iabc',f,f,u(w)))}
    print('coincidence limits:',{k:'%.0e'%abs(a-b).max() for k,(a,b) in lim.items()})
    # ggg: exact finite-N formula  W_cc' = 4 sum_{sigma,sigma'} a_c a_c' D_{sigma sigma'} with double-line (U(N)) contractions
    sg={'A':{(0,1,2):1,(0,2,1):-1,(1,2,0):-1,(2,1,0):1},'B':{(1,2,0):1,(1,0,2):-1,(2,0,1):-1,(0,2,1):1},'C':{(2,0,1):1,(2,1,0):-1,(0,1,2):-1,(1,0,2):1}}
    def D(s,t,V,W,N):
        """tr[t^i V+_s1 t^s1 V_s1 V+_s2 t^s2 V_s2 V+_s3 t^s3 V_s3] x cc(sigma', W), sum over the 4 colours with (t)_ij(t)_kl -> d_il d_jk/2"""
        # segments: after generator g comes matrix M then generator next. DA: i -> V+s1 -> s1 -> V_s1 V+_s2 -> s2 ...
        g1=['i']+list(s); m1=[dag(V[s[0]]),V[s[0]]@dag(V[s[1]]),V[s[1]]@dag(V[s[2]]),V[s[2]]]
        # conjugate trace runs backwards: tr[ (..)^+ ] = tr[t^i W+_t3 t^t3 W_t3 W+_t2 t^t2 W_t2 W+_t1 t^t1 W_t1 ]
        r=t[::-1]; g2=['i']+list(r); m2=[dag(W[r[0]]),W[r[0]]@dag(W[r[1]]),W[r[1]]@dag(W[r[2]]),W[r[2]]]
        seg1={g1[n]:(m1[n],g1[(n+1)%4]) for n in range(4)}; seg2={g2[n]:(m2[n],g2[(n+1)%4]) for n in range(4)}
        left={(1,g) for g in g1}|{(2,g) for g in g2}; val=1/16; loops=0
        while left:
            st=next(iter(left)); cur=st; M=np.eye(N)
            while cur in left:
                left.remove(cur); m_,nx=(seg1 if cur[0]==1 else seg2)[cur[1]]; M=M@m_; cur=(3-cur[0],nx)
            val=val*np.trace(M); loops+=1
        return val,loops
    N=3;T,F=sun(N);V=[rsu(N) for _ in range(3)];W=[rsu(N) for _ in range(3)]
    for c,cp in (('A','A'),('A','B'),('B','C')):
        e=np.vdot(S3('ggg',cp,W,T,F),S3('ggg',c,V,T,F)); a=4*sum(sg[c][s]*sg[cp][t]*D(s,t,V,W,N)[0] for s in sg[c] for t in sg[cp])
        print('ggg exact double-line N=3',c,cp,'%.1e'%(abs(e-a)/abs(e)))
    lp={}
    for s in itertools.permutations(range(3)):
        for t in itertools.permutations(range(3)): lp.setdefault(D(s,t,V,W,N)[1],[]).append(s==t)
    print('number of colour loops -> (pairs, all diagonal?):',{k:(len(v),all(v)) for k,v in lp.items()})
    S=lambda a,b: np.trace(a@dag(b))/N; Q=lambda a,b,c,d: np.trace(a@dag(b)@c@dag(d))/N
    s=(1,2,0); i,j,k=s
    print('diagonal = S Q Q S:','%.1e'%abs(D(s,s,V,W,N)[0]-N**4/16*S(W[i],V[i])*Q(V[i],V[j],W[j],W[i])*Q(V[j],V[k],W[k],W[j])*S(V[k],W[k])))
