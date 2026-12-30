# Builds explicit_terms.tex: the twelve coordinate-space terms for gamma + quark (antiquark integrated, ybar = y)
# from ../../trijet/paper/sections/crosssection.tex by gluon -> photon substitution. Every replacement is asserted.
import re,os
here=os.path.dirname(os.path.abspath(__file__))
s=open(here+"/../../trijet/paper/sections/crosssection.tex").read()
b=lambda c,p='':r"\bm{%s}%s"%(c,p); B=lambda c,p='':r"\bar{\bm{%s}}%s"%(c,p)
def W(a,c,cb,ab):     # pairs (a,c) in the amplitude and (ab,cb) in the conjugate
    q=r"S(%s,%s)"%(a,ab) if c==cb else r"\mathcal{Q}(%s,%s,%s,%s)"%(a,c,cb,ab)
    return r"\Big[%s-S(%s,%s)-S(%s,%s)+1\Big]"%(q,a,c,cb,ab)
x,y,xp,yp,X,Xp,Yp=b('x'),b('y'),b('x',"'"),b('y',"'"),B('x'),B('x',"'"),B('y',"'")
col={'xs-qbar':[(x,y,y,X),(x,yp,y,X),(x,y,Yp,X),(x,yp,Yp,X)],'xs-q':[(x,y,y,X),(xp,y,y,X),(x,y,y,Xp),(xp,y,y,Xp)],
     'xs-int':[(x,y,y,X),(xp,y,y,X),(x,y,Yp,X),(xp,y,Yp,X)]}
title={'xs-qbar':r"Photon emitted by the antiquark in the DA and in the CCA",'xs-q':r"Photon emitted by the quark in the DA and in the CCA",
       'xs-int':r"Photon emitted by the quark in the DA and by the antiquark in the CCA, plus complex conjugate"}
def sub(o,n,t,cnt=1):
    assert t.count(o)==cnt,(t.count(o),o); return t.replace(o,n)
out=[]; when=["before, before","after, before","before, after","after, after"]
for ch in('xs-qbar','xs-q','xs-int'):
    out.append("\\subsection{%s}\n"%title[ch])
    for n in range(4):
        i=s.index(r"\label{eq:%s-%d}"%(ch,n+1)); t=s[s.rfind(r"\begin{align}",0,i):s.index(r"\end{align}",i)+11]+"\n"
        t=sub(r"{\rm d}^3k_1\,{\rm d}^3k_2\,{\rm d}^3k_3",r"{\rm d}^3k_1\,{\rm d}^3k_3",t)
        t=sub(r"\alpha_{\rm em}\,\alpha_s\,C_F N_c}{2(2\pi)^{10}}",r"\alpha_{\rm em}^2\,N_c}{2(2\pi)^{8}}",t)
        t=sub(r"\;\delta\big(q^+-k_1^+-k_2^+-k_3^+\big)\sum_fe_f^2",r"\;\sum_fe_f^4",t)
        t=sub(r"\int_{\bm{x},\bm{y},\bm{z},\bar{\bm{x}},\bar{\bm{y}},\bar{\bm{z}}}",r"\int_{\bm{x},\bm{y},\bm{z},\bar{\bm{x}},\bar{\bm{z}}}",t)
        t=sub(r"-i\bm{k}_2\cdot(\bm{y}-\bar{\bm{y}})","",t)
        t,k=re.subn(r"\\;\\mathcal\{W\}\([^)]*\)\\;\\Bigg\[",lambda m:"\n\\nonumber\\\\\n&\\times"+W(*col[ch][n])+r"\;\Bigg[",t); assert k==1
        t=sub(r"\label{eq:%s-"%ch,r"\label{eq:%s-"%ch.replace('xs','ph'),t)
        assert "alpha_s" not in t and "C_F" not in t and "mathcal{W}" not in t and B('y')+")" not in t
        out.append("\\paragraph{Emission times (DA, CCA): %s.}\n%s"%(when[n],t))
open(here+"/../explicit_terms.tex","w").write("\n".join(out)); print("12 terms written,",sum(o.count("\n") for o in out),"lines")
