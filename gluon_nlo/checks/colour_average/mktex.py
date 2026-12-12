import pickle
from gen import *
from quadavg import qd, qtex, qnum
R=pickle.load(open('results.pkl','rb'))
def P(p): return r"\v "+p
def simp2(seq):
    out=[]
    for tok in seq:
        if out and out[-1][0] in('U','Ud') and tok[0] in('U','Ud') and out[-1][0]!=tok[0] and out[-1][1]==tok[1]:
            out.pop(); continue
        out.append(tok)
    return out
def seq(gen,O,B,Cc):
    s1=simp2(tr_leg(O)+Cc); s2=simp2(tr_leg(B)+O)
    return s1,s2
def seq_num(gen,s1,s2,U):
    M1=lmat(s1,U); M2=lmat(s2,U)
    if gen=='D': return 1j*sum(np.trace(T[h]@M1@D[h]@M2) for h in range(8))
    return sum(np.trace(T[e]@M1@T[e]@M2) for e in range(8))
def seq_tex(gen,s1,s2):
    if gen=='T' and (not s1 or not s2):
        return r"N_{c}\,{\rm Tr}\big\{"+tex_leg(s1 or s2)+r"\big\}"
    G=(r"T^{h}",r"D^{h}") if gen=='D' else (r"T^{e}",r"T^{e}")
    return r"{\rm Tr}\big\{"+G[0]+tex_leg(s1)+G[1]+tex_leg(s2)+r"\big\}"
Uchk=[randU(s) for s in (31,32)]
def check(gen,O,B,Cc):
    s1,s2=seq(gen,O,B,Cc)
    for U in Uchk:
        a=trace_num(None,O,B,Cc,U,gen); b=seq_num(gen,s1,s2,U)
        assert abs(a-b)<1e-9,(a,b)
    return s1,s2
def lines(lst,gen,first_indent,indent):
    if all(c<0 for c,*_ in lst): flip=-1
    else: flip=1
    out=[]
    for k,(c,O,B,Cc) in enumerate(lst):
        c*=flip
        s1,s2=check(gen,O,B,Cc)
        sg=("" if (c==1 and k==0) else ("+" if c==1 else "-"))
        out.append((first_indent if k==0 else indent)+sg+seq_tex(gen,s1,s2))
    return flip,out
def rhs(k):
    typ,pos,S,cons=R[k]
    t2 = typ!='123'
    sig=r"\sigma(%s)"%",".join(P(p) for p in pos)
    flip,L=lines(S,'D',r"&\qquad",r"&\qquad")
    sgn="-" if flip<0 else ""
    out=[r"=\ &%s\frac{%sN_{c}\,%s}{(N_{c}^{2}-4)(N_{c}^{2}-1)}\,i\,\bigg["%(sgn,"2" if t2 else "",sig)]
    if len(L)==1: out[-1]+=L[0].replace(r"&\qquad","")+r"\bigg]"
    else:
        out+=L; out[-1]+=r"\bigg]"
    pre=r"\frac{i}{N_{c}^{2}-1}" if t2 else r"\frac{i}{2\,(N_{c}^{2}-1)}"
    out.append(r"&+"+pre+r"\,\bigg\{")
    for n_,(sg,a,b,na,Cl) in enumerate(cons):
        flip,L=lines(Cl,'T',"",r"&\qquad\quad")
        sg*=flip
        s=("" if (sg==1 and n_==0) else ("+" if sg==1 else "-"))
        head=r"&\quad"+s+r"\delta^{(2)}(%s-%s)\,n(%s,%s)"%(P(a),P(b),P(na[0]),P(na[1]))
        if len(L)==1: out.append(head+r"\,"+L[0])
        else:
            out.append(head+r"\Big["+L[0]); out+=L[1:]; out[-1]+=r"\Big]"
    out[-1]+=r"\bigg\}"
    return out
def qrhs(k):
    s=""
    for i,(c,ct,tk) in enumerate(qd[k]):
        sg=("" if i==0 else "+") if c>0 else "-"
        s+=sg+ct+(r"\," if ct else "")+qtex(tk)
    return s
if __name__=='__main__':
    for k in R:
        print('%%%%',k); print("\\notag\\\\\n".join(rhs(k))); print()
    for k in qd: print('%%%%',k); print(qrhs(k)); print()
