from xf import sig, nn
from quadtex import Ud,Uu,Dd,Du,tr,TT
def fd(a,b): return r"f^{hmn}\,d^{hst}\,\big[%s\big]^{ns}\big[%s\big]^{tm}"%(a,b)
v=lambda p:r"\v "+p
SG=r"\frac{2N_{c}}{(N_{c}^{2}-4)(N_{c}^{2}-1)}\,"+sig(v("x'"),v("y"),v("x"))
def OA():
    def Phi(u): return [r"N_{c}\,"+tr(Dd("w'",u),Uu("w")),"-"+TT(Ud("x")+Uu("z"),Dd("w'",u)+Uu("x"))]
    Q=[TT(Ud("w")+Uu("x'"),Dd("x'","z")+Uu("w")),"-"+TT(Uu("x'")+Ud("x"),Uu("z")+Dd("x'","z"))]
    L=["&-"+SG+r"\notag\\",
       r"&\qquad\times\,"+fd(Ud("x")+Uu("z"),Dd("w'","x'")+Uu("x"))+r"\notag\\",
       r"&+\frac{i}{N_{c}^{2}-1}\bigg[\delta^{(2)}(\v y-\v x)\,"+nn(v("x'"),v("x"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Phi("x'")[0]+r"\notag\\",
       r"&\qquad"+Phi("x'")[1]+r"\Big]\notag\\",
       r"&\quad-\delta^{(2)}(\v x'-\v x)\,"+nn(v("x"),v("y"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Phi("x")[0]+r"\notag\\",
       r"&\qquad"+Phi("x")[1]+r"\Big]\notag\\",
       r"&\quad+\delta^{(2)}(\v x'-\v y)\,"+nn(v("x'"),v("x"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Q[0]+r"\notag\\",
       r"&\qquad"+Q[1]+r"\Big]\bigg]"]
    return "\n".join(L)
def OB(V):
    Ld=Dd(V,"x'")   # L^dagger
    def Phi(u,Ld_): return [TT(Ud(u)+Du("z","x"),Ld_+Uu(u)),"-"+TT(Ud("w")+Du("z","x"),Ld_+Uu("w"))]
    Q=[TT(Ud("x")+Uu("z"),Ld+Uu("x")),"-"+TT(Ud("w")+Uu("x"),Ld+Uu("w"))]
    L=["&"+SG+r"\notag\\",
       r"&\qquad\times\Big["+fd(Ud("w")+Du("z","x"),Ld+Uu("w"))+r"\notag\\",
       r"&\qquad-"+fd(Ud("y")+Du("z","x"),Ld+Uu("y"))+r"\Big]\notag\\",
       r"&+\frac{i}{N_{c}^{2}-1}\bigg[\delta^{(2)}(\v x'-\v y)\,"+nn(v("x'"),v("x"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Phi("x'",Ld)[0]+r"\notag\\",
       r"&\qquad"+Phi("x'",Ld)[1]+r"\Big]\notag\\",
       r"&\quad-\delta^{(2)}(\v x'-\v x)\,"+nn(v("x"),v("y"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Phi("y",Dd(V,"x"))[0]+r"\notag\\",
       r"&\qquad"+Phi("y",Dd(V,"x"))[1]+r"\Big]\notag\\",
       r"&\quad+\delta^{(2)}(\v y-\v x)\,"+nn(v("x'"),v("x"))+r"\notag\\"+"\n"+r"&\qquad\times\Big["+Q[0]+r"\notag\\",
       r"&\qquad"+Q[1]+r"\Big]\bigg]"]
    return "\n".join(L)
