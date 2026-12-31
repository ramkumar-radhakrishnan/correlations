"""Check A: one-gluon-exchange amplitude, all three time orderings, regular+instantaneous+quartic terms, vs the Feynman oracle."""
import numpy as np, itertools, sys
import feynman as fy, lcpt as lc
from feynman import T,F,N
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
cv=lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
Tad=-1j*F   # (T^d)_{ab}=-i f^{dab}
def act(kind,cd):    # generator acting on an OUTGOING colour index (out,in)
    return {'q':np.einsum('d,dij->ij',cd,T),'qb':-np.einsum('d,dij->ji',cd,T),'g':np.einsum('d,dab->ab',cd,Tad)}[kind]
def inact(kind,cd):  # generator acting on incoming index: C[..., i'] W[i',i]
    return act(kind,cd)
f3=lambda : F
# colour tensors: C1[i,a,n], C2[n,b,c]
Tq_qg=np.einsum('aij->jia',T)          # q(j)->q(i) g(a): [j,i,a]
Tq_gq=np.einsum('aij->jai',T)
Tb_bg=np.einsum('aij->jia',np.einsum('aij->aji',T))  # qbar index: n beta' -> b beta: t^a_{beta' beta}: [beta',beta,a]
Tb=np.einsum('aij->ija',T)
Tg_qb=T                                # g(a)->q(i) qb(j): t^a_ij
CF=-1j*F                               # g(A)->g(B)g(C): kappa * i f
kap=+1.
def colours(ch):
    c=kap*1j*F
    if ch=='qgg': return ['qgg',('q')],[ (Tq_gq,Tq_qg),(Tq_gq,Tq_qg),(Tq_qg,c)]
    if ch=='gqqg':return [],[ (T,Tb),(np.einsum('aij->aji',T),Tq_qg),(c,T)]
    if ch=='qqq': return [],[ (Tq_qg,T)]
    if ch=='ggg': return [],[ (c,c)]*3
KIN={'qgg':('q',('q','g','g')),'gqqg':('g',('q','qb','g')),'qqq':('q',('q','q','qb')),'ggg':('g',('g','g','g'))}
def lcamp(ch,z,k,m,M,cols,ci,cd):
    casc={'qgg':lambda:lc.ch_qgg(z,m),'gqqg':lambda:lc.ch_gqqg(z,m),'qqq':lambda:lc.ch_qqq(z,m,M),'ggg':lambda:lc.ch_ggg(z)}[ch]()
    ink,outk=KIN[ch]; q=sum(k); tot=0
    for (a,(b,c),ms,N_,inst),(C1,C2) in zip(casc,colours(ch)[1]):
        ma,mn,mb,mc,mi=ms; e,o=lc.scales(z[a],z[b],z[c],ma,mn,mb,mc,mi)
        nk={(('q','g')):'q',('g','q'):'q',('qb','g'):'qb',('g','g'):'g',('q','qb'):'g'}[(outk[b],outk[c])]
        Prel=lambda kk:(z[b]*kk[c]-z[c]*kk[b])/(z[b]+z[c])
        def Ph(K,P):
            f1,f2,g=lc.fs(z[a],z[b],z[c],e,o,K,P); Nr=N_(K,P); return Nr*f1+inst*g, Nr*f2
        ca,cb,cc=[np.conj(cols[j]) for j in(a,b,c)]
        full=lambda A,B,C,I: np.einsum('ian,nbc,a,b,c,i->',C1,C2,A,B,C,I)
        # S3
        for j in range(3):
            kk=[x.copy() for x in k]; kk[j]=kk[j]-q
            v=[ca,cb,cc]; idx=[a,b,c].index(j); v[idx]=v[idx]@act(outk[j],cd)
            tot=tot+Ph(kk[a],Prel(kk))[0]*full(*v,ci)
        # S2
        tot=tot-Ph(k[a]-q,Prel(k))[1]*full(ca@act(outk[a],cd),cb,cc,ci)
        tot=tot-Ph(k[a],Prel(k))[1]*np.einsum('ian,nm,mbc,a,b,c,i->',C1,act(nk,cd).T,C2,ca,cb,cc,ci)
        # S1
        p1,p2=Ph(k[a]-z[a]*q,Prel(k)); tot=tot+(p2-p1)*full(ca,cb,cc,act(ink,cd)@ci)
    zq=np.prod([z[j] for j in range(3) if outk[j]!='g'])
    return tot*np.sqrt(zq)
def feyn(ch,z,k,m,M,cols,ci,cd,pp=1.7):
    ink,outk=KIN[ch]; mass=lambda j:0 if outk[j]=='g' else (M if ch=='qqq' and j>0 else m)
    fl=lambda j:1 if ch=='qqq' and j>0 else 0
    p=fy.mom(pp,np.zeros(2),m if ink=='q' else 0); pk=[fy.mom(z[j]*pp,k[j],mass(j)) for j in range(3)]
    res=np.zeros((2,2,2,2),complex)
    for h0,h1,h2,h3 in itertools.product((0,1),repeat=4):
        legs=[]
        for j,h in zip(range(3),(h1,h2,h3)):
            K=outk[j]; w={'q':lambda:fy.U(z[j]*pp,k[j],mass(j),1-2*h).conj()@fy.g0,'qb':lambda:fy.Vv(z[j]*pp,k[j],mass(j),2*h-1),
              'g':lambda:fy.eps(h,z[j]*pp,k[j])}[K]()
            legs.append(dict(kind=K,p=pk[j],wf=w,col=np.conj(cols[j]),fl=fl(j),m=mass(j)))
        legs.append(dict(kind='A',p=p-sum(pk),wf=fy.nvec,col=cd))
        # A carries momentum INTO the diagram: as an outgoing leg its momentum is p - sum k = -(q)
        root=dict(kind=ink,p=p,wf=fy.U(pp,np.zeros(2),m,1-2*h0) if ink=='q' else fy.eps(h0,pp,np.zeros(2)),col=ci,fl=0,m=m)
        r=fy.tree(legs,root)
        ix=(h1,h0,h2,h3) if ink=='q' else (h0,h1,h2,h3)
        res[ix]=r
    return res/(2*pp)/2/pp*pp   # divide by 2p^+ (eikonal vertex) x 2 x ... overall constant fitted below
if __name__=='__main__':
    dim={'q':N,'qb':N,'g':N*N-1}; worst=0
    for ch,ms in [('qqq',[(0,0),(0,1.3),(.7,1.3)]),('gqqg',[(0,0),(1.3,0)]),('qgg',[(0,0),(.9,0)]),('ggg',[(0,0)])]:
        for m,M in ms:
          for t in range(2):
            z=rng.dirichlet([2,2,2]); k=[rng.normal(size=2) for _ in range(3)]
            cols=[cv(dim[x]) for x in KIN[ch][1]]; ci=cv(dim[KIN[ch][0]]); cd=rng.normal(size=N*N-1)+0j
            a=lcamp(ch,z,k,m,M,cols,ci,cd); f=feyn(ch,z,k,m,M,cols,ci,cd)
            c=np.vdot(a,f)/np.vdot(a,a); err=np.abs(f-c*a).max()/np.abs(f).max()
            worst=max(worst,err); print(ch,'m,M=',m,M,' const=',np.round(c,8),' rel.err=%.1e'%err)
    print('worst relative deviation %.1e'%worst)
