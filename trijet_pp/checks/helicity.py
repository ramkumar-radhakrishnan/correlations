"""Helicity-basis form of all effective vertices (every entry a monomial in z_i, s_i=1-z_i), helicity sums built from it,
and comparison with the brute-force tensor sums of sums.py."""
import os, tempfile
import sympy as sp, itertools, pickle, sys
z1,z2,z3,s1,s2,s3,m,M=sp.symbols('z1 z2 z3 s1 s2 s3 m M',positive=True); r2=sp.sqrt(2)
Zs=(z1,z2,z3); Ss=(s1,s2,s3); k1,k2,k3=sp.symbols('kappa1 kappa2 kappa3'); Ks=(k1,k2,k3)   # kappa_a=(1+z_a)(z_c-z_b)/s_a^2, (a,b,c) cyclic
kfull={k1:(1+z1)*(z3-z2)/s1**2,k2:(1+z2)*(z1-z3)/s2**2,k3:(1+z3)*(z2-z1)/s3**2}
full={s1:1-z1,s2:1-z2,s3:1-z3}
# each vertex returns (coef_P, sign of the P component P_sign, mass coef)
def Vq(sg,sgp,h,b,c,s,m):      # q(sg)->q(sgp,b) g(h,c)
    if sg==sgp: return (r2*(s if h==sg else b),-h,0)
    return (0,0,-r2*sg*c**2*m/s if h==sg else 0)
def Va(sg,sg2,h,b,c,s,m):      # qbar(label sg)->qbar(label sg2,b) g(h,c)
    if sg==sg2: return (r2*(b if h==sg else s),-h,0)
    return (0,0,r2*sg*c**2*m/s if h==-sg else 0)
def Vg(h,a1,a2,q,qb,s,m):      # g(h)->Q(a1,q) Qb(a2,qb), momentum k of Q ; u=q/s
    if a1==a2: return (r2*q/s if h==a1 else -r2*qb/s,h,0)
    return (0,0,r2*a1*m if h==a1 else 0)
def V3(h,h1,h2,b,c,s):         # g(h)->g(h1,b) g(h2,c)
    if h1==h and h2==h: return (s**2/(b*c)/r2,-h,0)
    if h1==h: return (b/c/r2,h,0)
    if h2==h: return (c/b/r2,h,0)
    return (0,0,0)
PM=(1,-1)
def comb(v1,v2,pre,sK=1,sP=1):
    """product of two vertices -> dict path -> (coef, signR, signY)"""
    a,al,am=v1; b,be,bm=v2; o={}
    a*=sK; b*=sP
    if a!=0 and b!=0: o['11']=(pre*a*b,al,be)
    if a!=0 and bm!=0: o['10']=(pre*a*bm,al,0)
    if am!=0 and b!=0: o['01']=(pre*am*b,0,be)
    if am!=0 and bm!=0: o['00']=(pre*am*bm,0,0)
    return o
def add(L):
    """path -> list of (coef, signR, signY); an intermediate gluon gives two terms (its two helicities)"""
    o={}
    for d in L:
        for k,(c,a,b) in d.items():
            l=o.setdefault(k,[])
            for i,t in enumerate(l):
                if t[1:]==(a,b): l[i]=(sp.factor(t[0]+c),a,b); break
            else: l.append((c,a,b))
    return o
# the instantaneous coefficients below multiply F_E (i.e. they contain the factor 1/(1-z_a))
def qgg(c,cfg):    # cfg = (sg, sg1, h2, h3)
    sg,sf,h2,h3=cfg
    if c=='A':
        o=add([comb(Vq(sg,x,h2,s2,z2,1,m),Vq(x,sf,h3,z1,z3,s2,m),z2) for x in PM])
        if sg==sf and h2==sg and h3==-sg: o['E']=[(-2*z1*z2*z3/s2,0,0)]
    if c=='B':
        o=add([comb(Vq(sg,x,h3,s3,z3,1,m),Vq(x,sf,h2,z1,z2,s3,m),z3) for x in PM])
        if sg==sf and h3==sg and h2==-sg: o['E']=[(-2*z1*z2*z3/s3,0,0)]
    if c=='C':
        o=add([comb(Vq(sg,sf,h,z1,s1,1,m),V3(h,h2,h3,z2,z3,s1),2*z1*z2*z3/s1,sK=-1) for h in PM])
        if sg==sf and h2==-h3: o['E']=[(-2*z1*z2*z3*(z3-z2)/s1**2,0,0)]
    return o
def gQQ(c,cfg):    # cfg=(h,a1,a2,h3)
    h,a1,a2,h3=cfg
    if c=='A':
        o=add([comb(Vg(h,a1,x,z1,s1,1,m),Va(x,a2,h3,z2,z3,s1,m),-z1) for x in PM])
        if a1==a2 and h==h3 and h==a1: o['E']=[(2*z1*z2*z3/s1,0,0)]
    if c=='B':
        o=add([comb(Vg(h,x,a2,s2,z2,1,m),Vq(x,a1,h3,z1,z3,s2,m),z2,sK=-1) for x in PM])
        if a1==a2 and h==h3 and h==-a1: o['E']=[(-2*z1*z2*z3/s2,0,0)]
    if c=='C':
        o=add([comb(V3(h,h3,x,z3,s3,1),Vg(x,a1,a2,z1,z2,s3,m),2*z3**2*s3,sK=-1,sP=-1) for x in PM])
        if a1==a2 and h==h3: o['E']=[(-2*z1*z2*z3*(1+z3)/s3**2,0,0)]
    return o
def qQQ(c,cfg):    # cfg=(sg,sg1,a2,a3)
    sg,sf,a2,a3=cfg
    o=add([comb(Vq(sg,sf,h,z1,s1,1,m),Vg(h,a2,a3,z2,z3,s1,M),z1,sK=-1,sP=-1) for h in PM])
    if sg==sf and a2==a3: o['E']=[(-4*z1*z2*z3/s1**2,0,0)]
    return o
def ggg(c,cfg):    # cfg=(h,h1,h2,h3)
    a,b,d={'A':(0,1,2),'B':(1,2,0),'C':(2,0,1)}[c]; h=cfg[0]; ha,hb,hd=cfg[1+a],cfg[1+b],cfg[1+d]
    za,zb,zd,sa=Zs[a],Zs[b],Zs[d],Ss[a]
    o=add([comb(V3(h,ha,x,za,sa,1),V3(x,hb,hd,zb,zd,sa),4*za**2*zb*zd,sK=-1) for x in PM])
    e=0
    if h==ha and hb==-hd: e+=-za*zb*zd*Ks[a]
    if h==hb and ha==-hd: e+=za*zb*zd
    if h==hd and ha==-hb: e-=za*zb*zd
    if e!=0: o['E']=[(sp.factor(e),0,0)]
    return o
CH={'qgg':qgg,'gQQg':gQQ,'qQQ':qQQ,'ggg':ggg}
norm=sp.Rational(1,1)
def hsum(ch,c,cp):
    """returns {('11','11'):{-,+,T}, ...}: coefficients of I_-, I_+, I_T and of the scalar products"""
    out={}; ph={'11':1,'10':sp.I,'01':-sp.I,'00':1,'E':1}
    for cfg in itertools.product(PM,repeat=4):
        A,B=CH[ch](c,cfg),CH[ch](cp,cfg)
        for p,(x,al,be) in ((p,t) for p,l in A.items() for t in l):
            for q,(y,alp,bep) in ((q,t) for q,l in B.items() for t in l):
                w=x*y*ph[p]*sp.conjugate(ph[q])
                if p==q=='11':
                    t='-' if (al,be)==(alp,bep) and al==be else '+' if (al,be)==(alp,bep) else 'T' if al==-be and (alp,bep)==(-al,-be) else None
                    assert t,(cfg,al,be,alp,bep)
                    d=out.setdefault((p,q),{}); d.setdefault(t,[]).append(w)
                else:
                    sg=[v for v in(al,be) if v]; sgp=[v for v in(alp,bep) if v]
                    # V_a W_b with a=-b -> V.W ; V_a conj(W_a) -> V.W ; otherwise must cancel/vanish
                    if len(sg)+len(sgp)==0: pass
                    elif len(sg)==2 and not sgp: 
                        if sg[0]!=-sg[1]: out.setdefault('BAD',[]).append((cfg,p,q,w)); continue
                    elif len(sgp)==2 and not sg:
                        if sgp[0]!=-sgp[1]: out.setdefault('BAD',[]).append((cfg,p,q,w)); continue
                    elif len(sg)==1 and len(sgp)==1: 
                        if sg!=sgp: out.setdefault('BAD',[]).append((cfg,p,q,w)); continue
                    else: out.setdefault('BAD',[]).append((cfg,p,q,w)); continue
                    out.setdefault((p,q),[]).append(w)
    return out
def collect(l):
    """each parity pair appears twice: merge identical monomials"""
    d={}
    for x in l:
        x=sp.powsimp(sp.expand_mul(x)) if not isinstance(x,sp.Mul) else x
        d[x]=d.get(x,0)+1
    return sum(n*x for x,n in d.items())
if __name__=='__main__':
    res=pickle.load(open(os.path.join(tempfile.gettempdir(),'trijet_pp_sums.pkl'),'rb')); ok=True
    E2={'qgg':{'A':s2,'B':s3,'C':s1},'gQQg':{'A':s1,'B':s2,'C':s3},'qQQ':{'A':s1},'ggg':{'A':s1,'B':s2,'C':s3}}
    out={}
    for (ch,i,j),R in res.items():
        c,cp='ABC'[i],'ABC'[j]; H=hsum(ch,c,cp); assert 'BAD' not in H,(ch,c,cp,H['BAD'])
        red=lambda x: sp.simplify(x.subs(kfull).subs(full).subs(z2,1-z1-z3))
        fe=lambda p,q:(E2[ch][c] if p=='E' else 1)*(E2[ch][cp] if q=='E' else 1)
        keys=set(k for k in R if k==('11','11') or R[k]!=0)|set(H)
        for k in keys:
            if k==('11','11'):
                h={t:collect(H[k].get(t,[])) for t in '-+T'}; r=R[k]
                tst=[ (r['UU']-r['LL'])/2-h['-'], (r['UU']+r['LL'])/2-h['+'], r['TT']-h['T'] ]
            else: h=collect(H.get(k,[])); tst=[R.get(k,0)-h*fe(*k)]
            for t in tst:
                if red(sp.sympify(t))!=0: ok=False; print('MISMATCH',ch,c,cp,k,sp.factor(red(sp.sympify(t))))
            out[ch,c,cp,k]=h
        print('##',ch,c,cp)
        for k in sorted(keys): print('   ',k,out[ch,c,cp,k])
    print('ALL HELICITY SUMS AGREE WITH TENSOR SUMS:',ok)
    pickle.dump(out,open(os.path.join(tempfile.gettempdir(),'trijet_pp_hel.pkl'),'wb'))
