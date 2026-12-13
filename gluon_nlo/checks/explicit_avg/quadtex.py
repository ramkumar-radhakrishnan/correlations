from xf import nn
def Ud(p): return r"U^{\dagger}(\v %s)"%p
def Uu(p): return r"U(\v %s)"%p
def Dd(a,b): return r"\big(U^{\dagger}(\v %s)-U^{\dagger}(\v %s)\big)"%(a,b)
def Du(a,b): return r"\big(U(\v %s)-U(\v %s)\big)"%(a,b)
def tr(*x): return r"{\rm Tr}\big\{"+"".join(x)+r"\big\}"
def TT(a,b): return r"{\rm Tr}\big\{T^{e}"+a+r"T^{e}"+b+r"\big\}"
pre=lambda a,b: r"\frac{1}{N_{c}^{2}-1}\,"+nn(r"\v "+a,r"\v "+b)
Q={}
Q['qI2']=(pre("x'","x"),[tr(Dd("x'","w'"),Du("w","x"))])
Q['qI5a']=(pre("x'","y"),[r"N_{c}\,"+tr(Dd("x'","w'"),Uu("y")), "-"+TT(Ud("x")+Uu("x'"),Ud("x'")+Uu("z")), "+"+TT(Ud("x")+Uu("z"),Ud("z")+Uu("w'"))])
Q['qI5b']=(pre("x'","y"),[tr(Dd("x'","w'"),Du("y","x"))])
Q['qII1']=(pre("x'","x"),[r"N_{c}\,"+tr(Dd("w'","z"),Du("w","z")),r"+N_{c}\,"+tr(Dd("x'","z"),Du("x","z")),
          "-"+TT(Ud("z")+Du("x","z"),Dd("w'","z")+Uu("z")),"-"+TT(Ud("z")+Du("x'","z"),Dd("w","z")+Uu("z"))])
Q['qII4y']=(pre("x'","x"),[tr(Dd("y'","x'"),Du("y","x"))])
Q['qII4z']=(pre("x'","x"),[tr(Dd("z","x'"),Du("z","x"))])
Q['qIII3y']=(pre("x'","x"),[r"N_{c}\,"+tr(Dd("y'","x'"),Du("x","z")),"-"+TT(Ud("z")+Du("w","z"),Dd("y'","x'")+Uu("z"))])
Q['qIII3z']=(pre("x'","x"),[r"N_{c}\,"+tr(Dd("z","x'"),Du("x","z")),"-"+TT(Ud("z")+Du("w","z"),Dd("z","x'")+Uu("z"))])
def qtex(k,sep=""):
    p,l=Q[k]
    NL=r"\notag\\"+"\n"
    if len(l)==1: return p+NL+r"&\quad\times"+l[0]
    return p+NL+r"&\quad\times\Big["+(NL+"&\\quad ").join(l)+r"\Big]"
