"""Symbolic helicity/polarisation sums  H_{cc'} = sum Psi_c Psi_c'^*  decomposed on rotational invariants."""
import os, tempfile
import sympy as sp, numpy as np, itertools, pickle, sys
src=open('lcpt.py').read().replace('2j','(2*JI)').replace('1j','JI').replace('H=(.5,-.5)','H=(sp.Rational(1,2),-sp.Rational(1,2))')\
   .replace('return 1. if','return sp.Integer(1) if').replace('else 0.','else sp.Integer(0)').replace('[[0,1.],[-1.,0]]','[[0,1],[-1,0]]').replace('D2=np.eye(2)','D2=np.array([[sp.Integer(1),0],[0,sp.Integer(1)]],dtype=object)').replace('QS=1.','QS=sp.Integer(1)')
ns={'sp':sp,'JI':sp.I}; exec(src,ns)
z1,z2,z3,m,M=sp.symbols('z1 z2 z3 m M',positive=True)
E=[np.array([sp.Integer(1),0],dtype=object),np.array([0,sp.Integer(1)],dtype=object)]; O=np.array([sp.Integer(0),sp.Integer(0)],dtype=object)
ex=np.vectorize(lambda x: sp.expand(x) if isinstance(x,sp.Basic) else sp.Integer(0) if x==0 else sp.nsimplify(x),otypes=[object])
def paths(N,inst):
    n00=ex(N(O,O)); n10=[ex(N(e,O)-n00) for e in E]; n01=[ex(N(O,e)-n00) for e in E]
    n11=[[ex(N(a,b)-N(a,O)-N(O,b)+n00) for b in E] for a in E]
    return {'11':n11,'10':n10,'01':n01,'00':n00,'E':ex(inst)}
def S(a,b):
    r=0
    for x,y in zip(a.ravel(),b.ravel()):
        if x!=0 and y!=0: r+=x*sp.conjugate(y)
    r=sp.factor(sp.together(sp.expand(r))) if r!=0 else sp.Integer(0)
    r=sp.factor(sp.simplify(r.subs(z2,1-z1-z3))); return r
def pair(p,q):
    """vectors R,Y (DA), Rb,Yb (CCA).  phases: 10 -> i, 01 -> -i"""
    out={}
    # 11 x 11 : t1 (R.Rb)(Y.Yb)+t2 (R.Y)(Rb.Yb)+t3 (R.Yb)(Rb.Y); indices j n ; j' n'
    g=lambda j,n,jp,np_: S(p['11'][j][n],q['11'][jp][np_])
    t1=g(0,1,0,1); t2=g(0,0,1,1); t3=g(0,1,1,0)
    assert sp.simplify(g(0,0,0,0)-t1-t2-t3)==0
    # basis UU,LL,TT with LL=(R.Y)(Rb.Yb)-(R.Yb)(Rb.Y), TT=(R.Y)(Rb.Yb)+(R.Yb)(Rb.Y)-UU
    TT=(t2+t3)/2; LL=(t2-t3)/2; UU=t1+TT
    out['11','11']={k:sp.factor(sp.simplify(v)) for k,v in dict(UU=UU,LL=LL,TT=TT).items()}
    ph={'11':1,'10':sp.I,'01':-sp.I,'00':1,'E':1}; rank={'11':2,'10':1,'01':1,'00':0,'E':0}
    for a in rank:
        for b in rank:
            if (a,b)==('11','11'): continue
            A,B=p[a],q[b]; f=ph[a]*sp.conjugate(ph[b])
            if rank[a]==2 and rank[b]==0: v,w=S(A[0][0],B),S(A[0][1],B)
            elif rank[a]==0 and rank[b]==2: v,w=S(A,B[0][0]),S(A,B[0][1])
            elif rank[a]==1 and rank[b]==1: v,w=S(A[0],B[0]),S(A[0],B[1])
            elif rank[a]==0 and rank[b]==0: v,w=S(A,B),0
            else:
                l=[S(x,y) for x in (np.array(A,dtype=object).reshape((-1,)+np.shape(p['00']))) for y in (np.array(B,dtype=object).reshape((-1,)+np.shape(p['00'])))]
                assert all(x==0 for x in l),(a,b); continue
            assert sp.simplify(w)==0,(a,b,w)
            v=sp.factor(sp.simplify(f*v))
            if v!=0: out[a,b]=v
    return out
if __name__=='__main__':
    res={}
    z=[z1,z2,z3]
    CH={'qQQ':ns['ch_qqq'](z,m,M),'gQQg':ns['ch_gqqg'](z,m),'qgg':ns['ch_qgg'](z,m),'ggg':ns['ch_ggg'](z)}
    PR={'qQQ':[(0,0)],'gQQg':[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)],'qgg':[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)],'ggg':[(0,0),(0,1)]}
    for c in CH:
        P=[paths(x[3],x[4]) for x in CH[c]]
        for i,j in PR[c]:
            res[c,i,j]=pair(P[i],P[j]); print('##',c,'ABC'[i],'ABC'[j])
            for k,v in res[c,i,j].items(): print('   ',k,':',v)
            sys.stdout.flush()
    pickle.dump(res,open(os.path.join(tempfile.gettempdir(),'trijet_pp_sums.pkl'),'wb'))
