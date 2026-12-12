from gen import *
# a quadratic trace term: (coef_num, coef_tex, tokens) where tokens may contain ('Te',)
def qnum(tokens,U):
    if any(t[0]=='Te' for t in tokens):
        tot=0
        for e in range(8):
            M=np.eye(8)
            for t in tokens: M=M@(T[e] if t[0]=='Te' else tmat(t,U))
            tot+=np.trace(M)
        return tot
    M=np.eye(8)
    for t in tokens: M=M@tmat(t,U)
    return np.trace(M)
def qtex(tokens):
    return r"{\rm Tr}\big\{"+"".join(r"T^{e}" if t[0]=='Te' else tex_tok(t) for t in tokens)+r"\big\}"
Te=('Te',)
qd={}
qd['I2a']=[(1,'',[('Dd',"x'","w'"),('D','w','x')])]
qd['I5b']=[(1,'',[Te,('Ud','x'),('D',"x'","w'"),Te,('Dd','x','z'),('U','x')])]
qd['I5c']=[(1,'',[('Dd',"x'","w'"),('D','y','x')])]
qd['II1c']=[(N,'N_{c}',[('Dd',"w'",'z'),('D','w','z')]),(N,'N_{c}',[('Dd',"x'",'z'),('D','x','z')]),
            (-1,'',[Te,('Ud','z'),('D','x','z'),Te,('Dd',"w'",'z'),('U','z')]),
            (-1,'',[Te,('Ud','z'),('D',"x'",'z'),Te,('Dd','w','z'),('U','z')])]
def q14(L,Ld): return [(N,'N_{c}',[Ld,('D','x','z')]),(-1,'',[Te,('Ud','z'),('D','w','z'),Te,Ld,('U','z')])]
qd['III3by']=q14(('D',"y'","x'"),('Dd',"y'","x'"))
qd['III3bz']=q14(('D','z',"x'"),('Dd','z',"x'"))
from ops import quad
for k,lst in qd.items():
    errs=[]
    for s in (21,22,23):
        U=randU(s); v=np.trace(quad[k](U)); g=sum(c*qnum(tk,U) for c,ct,tk in lst)
        errs.append(abs(v-g))
    print(k,'max err %.2e'%max(errs))
