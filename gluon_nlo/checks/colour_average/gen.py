import numpy as np, itertools
from su3 import *
from ops import *
# tokens: ('U',p) ('Ud',p) ('D',p,q)=U(p)-U(q) ('Dd',p,q)=Ud(p)-Ud(q)
def tmat(tok,U):
    k=tok[0]
    if k=='U': return U[tok[1]]
    if k=='Ud': return U[tok[1]].T
    if k=='D': return U[tok[1]]-U[tok[2]]
    if k=='Dd': return (U[tok[1]]-U[tok[2]]).T
def lmat(leg,U):
    M=np.eye(8)
    for tok in leg: M=M@tmat(tok,U)
    return M
def tr_leg(leg):  # transpose
    out=[]
    for tok in reversed(leg):
        k=tok[0]; out.append({'U':('Ud',)+tok[1:],'Ud':('U',)+tok[1:],'D':('Dd',)+tok[1:],'Dd':('D',)+tok[1:]}[k])
    return out
def subst(leg,m):
    return [tuple([tok[0]]+[m.get(p,p) for p in tok[1:]]) for tok in leg]
def simp(leg):
    if any(tok[0] in('D','Dd') and tok[1]==tok[2] for tok in leg): return None
    out=[]
    for tok in leg:
        if out and ((out[-1][0]=='Ud' and tok[0]=='U') or (out[-1][0]=='U' and tok[0]=='Ud')) and out[-1][1]==tok[1]:
            out.pop(); continue
        out.append(tok)
    return out
def P(p): return r"\v "+p
def tex_tok(tok):
    k=tok[0]
    if k=='U': return "U(%s)"%P(tok[1])
    if k=='Ud': return r"U^{\dagger}(%s)"%P(tok[1])
    if k=='D': return r"\big(U(%s)-U(%s)\big)"%(P(tok[1]),P(tok[2]))
    if k=='Dd': return r"\big(U^{\dagger}(%s)-U^{\dagger}(%s)\big)"%(P(tok[1]),P(tok[2]))
def tex_leg(leg): return "".join(tex_tok(t) for t in leg)
# a three-leg term: (coef, [(leg,slot),(leg,slot),(leg,slot)]) meaning coef f^{ijk} L1^{i x_s1} L2^{j x_s2} L3^{k x_s3}; L1 orthogonal
def rebuild(terms,U):
    C=np.zeros((8,8,8))
    for c,legs in terms:
        Ms=[lmat(l,U) for l,s in legs]; sl=[s for l,s in legs]
        T=ein('ijk,il,jm,kn->lmn',f,*Ms)   # indices in leg order
        inv=np.argsort(sl)                 # put into slot order
        C+=c*np.transpose(T,inv)
    return C
def perm_sign(p):
    p=list(p); s=1
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
    return s
def trace_num(fac,O,B,Cc,U,gen):
    Om,Bm,Cm=lmat(O,U),lmat(B,U),lmat(Cc,U)
    if gen=='D': return 1j*sum(np.trace(T[h]@Om.T@Cm@D[h]@Bm.T@Om) for h in range(8))
    return sum(np.trace(T[e]@Om.T@Cm@T[e]@Bm.T@Om) for e in range(8))
def trace_tex(O,B,Cc,gen):
    G=(r"T^{h}",r"D^{h}") if gen=='D' else (r"T^{e}",r"T^{e}")
    return r"{\rm Tr}\big\{"+G[0]+tex_leg(tr_leg(O))+tex_leg(Cc)+G[1]+tex_leg(tr_leg(B))+tex_leg(O)+r"\big\}"
def sgnstr(c,first):
    if c==1: return "" if first else "+"
    if c==-1: return "-"
    raise
def sym_part(terms):
    out=[]
    for c,legs in terms:
        out.append((c,legs[0][0],legs[1][0],legs[2][0]))
    return out
def contact(terms,i,j,m):
    out=[]
    for c,legs in terms:
        sl=[s for l,s in legs]
        sg=perm_sign(sl)
        L=[simp(subst(l,m)) for l,s in legs]
        if any(x is None for x in L): continue
        out.append((c*sg,L[0],L[1],L[2]))
    return out
def num(lst,U,gen): return sum(c*trace_num(None,O,B,Cc,U,gen) for c,O,B,Cc in lst)
def tex(lst,gen):
    s=""
    for k,(c,O,B,Cc) in enumerate(lst): s+=sgnstr(c,k==0)+trace_tex(O,B,Cc,gen)
    return s
