"""Check N: overall normalisation.  Dilute (one-gluon-exchange) amplitude, q_perp -> 0 and averaged over its direction, against the
textbook 2->3 matrix elements for massless partons: Parke-Taylor (ggggg), and the brute-force tree with on-shell legs."""
import numpy as np, itertools, feynman as fy, check_amplitude as ca
from feynman import N
rng=np.random.default_rng(3)
def dotp(a,b): return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]).real
def run(ch,h=1e-4,nphi=8,pp=1.7):
    z=rng.dirichlet([2,2,2]); k0=[rng.normal(size=2) for _ in range(3)]; k0[2]=-k0[0]-k0[1]
    dims={'q':N,'qb':N,'g':N*N-1}; ink,outk=ca.KIN[ch]
    acc=0
    for n in range(nphi):   # sum over colours and helicities of |M_LC|^2 / q_perp^2
        ph=2*np.pi*(n+.3)/nphi; q=h*np.array([np.cos(ph),np.sin(ph)]); k=[k0[j]+q*z[j] for j in range(3)]
        # random-colour estimator is noisy -> sum exactly over a basis for small dims through random unitary sampling
        acc=acc+lc2(ch,z,k)/h**2/nphi
    return z,k0,acc
def lc2(ch,z,k):
    """exact colour sum using colour tensors"""
    import lcpt as lc
    casc={'qgg':lambda:lc.ch_qgg(z,0),'gqqg':lambda:lc.ch_gqqg(z,0),'qqq':lambda:lc.ch_qqq(z,0,0),'ggg':lambda:lc.ch_ggg(z)}[ch]()
    ink,outk=ca.KIN[ch]; q=sum(k); T,F=fy.T,fy.F; Ad=-1j*F; tot=0
    G={'q':T,'qb':-np.transpose(T,(0,2,1)),'g':Ad}
    for (a,(b,c),ms,N_,inst),(C1,C2) in zip(casc,ca.colours(ch)[1]):
        e,o=lc.scales(z[a],z[b],z[c],*ms[:4],ms[4])
        nk={(('q','g')):'q',('qb','g'):'qb',('g','g'):'g',('q','qb'):'g'}[(outk[b],outk[c])]
        Prel=lambda kk:(z[b]*kk[c]-z[c]*kk[b])/(z[b]+z[c])
        def Ph(K,P):
            f1,f2,g=lc.fs(z[a],z[b],z[c],e,o,K,P); Nr=N_(K,P); return Nr*f1+inst*g,Nr*f2
        C=np.einsum('ian,nbc->iabc',C1,C2); perm='i'+'abc'; tgt=[None]*3; tgt[a],tgt[b],tgt[c]='a','b','c'; fin='di'+''.join(tgt)
        for j,l in zip((a,b,c),'abc'):
            kk=[x.copy() for x in k]; kk[j]=kk[j]-q
            src='iabc'.replace(l,'x'); col=np.einsum('d%sx,%s->%s'%(l,src,fin),G[outk[j]],C); tot=tot+np.multiply.outer(Ph(kk[a],Prel(kk))[0],col)
        p2=Ph(k[a]-q,Prel(k))[1]; tot=tot-np.multiply.outer(p2,np.einsum('dax,ixbc->'+fin,G[outk[a]],C))
        p2=Ph(k[a],Prel(k))[1]; tot=tot-np.multiply.outer(p2,np.einsum('ian,dnm,mbc->'+fin,C1,np.transpose(G[nk],(0,2,1)),C2) if False else np.einsum('iam,dnm,nbc->'+fin,C1,G[nk],C2))
        p1,p2=Ph(k[a]-z[a]*q,Prel(k)); tot=tot+np.multiply.outer(p2-p1,np.einsum('xabc,dxi->'+fin,C,G[ink]))
    zq=np.prod([z[j] for j in range(3) if outk[j]!='g'])
    return (np.abs(tot)**2).sum()*zq
def onshell(ch,z,k0,pp=1.7):
    ink,outk=ca.KIN[ch]; p=fy.mom(pp,np.zeros(2),0); pk=[fy.mom(z[j]*pp,k0[j],0) for j in range(3)]; pt=sum(pk)-p   # target gluon, p_t^+ =0
    s=lambda a,b:2*dotp(a,b); P=[-p,-pt]+pk
    if ch=='ggg':   # Mangano-Parke: sum|M|^2 = g^6 N^3(N^2-1) sum_hel sum_{S4/..} s_ij^4/(s12 s23 s34 s45 s51)
        num=2*sum(s(P[i],P[j])**4 for i in range(5) for j in range(i)); tot=0
        for per in itertools.permutations(range(1,5)):
            c=(0,)+per; tot+=1/np.prod([s(P[c[i]],P[c[(i+1)%5]]) for i in range(5)])
        return N**3*(N*N-1)*num*tot, pt
    if ch in('gqqg','qgg'): # q qbar g g g MHV, exact colour (Mangano-Parke)
        if ch=='gqqg': q,qb,gl=P[2],P[3],[P[0],P[1],P[4]]
        else: q,qb,gl=P[2],P[0],[P[1],P[3],P[4]]
        # helicity amplitudes via spinor products
        def sp(a,b):
            lam=lambda v:( np.sqrt((v[0]+v[3])+0j), (v[1]+1j*v[2])/np.sqrt((v[0]+v[3])+0j))
            x,y=lam(a),lam(b); return x[0]*y[1]-x[1]*y[0]
        # use a rotated frame to avoid the singular axis
        c,sn=np.cos(.7),np.sin(.7); Rm=np.array([[1,0,0,0],[0,c,0,sn],[0,0,1,0],[0,-sn,0,c]]); R=lambda v:Rm@v.real
        q,qb,gl=R(q),R(qb),[R(g) for g in gl]; T=fy.T; tot=0
        perms=list(itertools.permutations(range(3)))
        cs=[np.einsum('aij,bjk,ckl->ilabc',T,T,T).transpose((0,1)+tuple(2+p.index(i) for i in range(3))) for p in perms]
        for I in range(3):  # negative-helicity gluon, two quark helicities; + parity conj
            for a,b in ((3,1),(1,3)):
                num=sp(q,gl[I])**a*sp(qb,gl[I])**b; A=0
                for p,cc in zip(perms,cs):
                    ch_=[q]+[gl[i] for i in p]+[qb]; A=A+cc*num/(sp(qb,q)*np.prod([sp(ch_[i],ch_[i+1]) for i in range(4)]))
                tot+=2*(np.abs(A)**2).sum()
        return tot*8, pt     # (sqrt2)^{2(n-2)} = 8 with tr(tt)=1/2 generators
if __name__=='__main__':
    for ch in('ggg','gqqg','qgg'):
        for t in range(2):
            z,k0,l=run(ch); r,pt=onshell(ch,z,k0); qm=pt[0].real*np.sqrt(2)   # q^-
            # M_fey(A^-)= 2p^+ * a ; Ward: |M^+|^2 -> q_perp^2/(2 q_-^2) * sum_pol|M|^2 
            print(ch,'(2p+)^2 |a|^2 (q-)^2/q_perp^2  /  [1/2 sum |M_{2->3}|^2] = %.6f'%((2*1.7)**2*l*qm**2/(r/2)))
