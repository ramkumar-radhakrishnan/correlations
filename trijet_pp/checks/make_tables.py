"""Writes the LaTeX tables of helicity sums (generated/*.tex) directly from the verified sympy expressions, then re-evaluates every
printed coefficient numerically from the brute-force tensor vertices (check T)."""
import sympy as sp, itertools, numpy as np, helicity as hl
z1,z2,z3,s1,s2,s3,m,M=hl.z1,hl.z2,hl.z3,hl.s1,hl.s2,hl.s3,hl.m,hl.M
def exch():
    sw={z1:z2,z2:z1,s1:s2,s2:s1}
    old=hl.CH['qQQ']
    def f(c,cfg):
        if c=='A': o=old('A',cfg)
        else:
            sg,a,b,t=cfg; o={k:[(sp.sympify(x[0]).subs(sw,simultaneous=True),x[1],x[2]) for x in l] for k,l in old('A',(sg,b,a,t)).items()}
        return {k:[(sp.sympify(x[0]).subs(M,m),x[1],x[2]) for x in l] for k,l in o.items()}
    hl.CH['ex']=f; return hl.hsum('ex','A','B')
def tex(e):
    e=sp.factor(sp.sympify(e)); num,den=sp.fraction(e)
    c,rest=num.as_coeff_Mul(); fs=sp.Mul.make_args(rest); sg='-' if c<0 else ''; c=abs(c)
    order=[m,M,z1,z2,z3,s1,s2,s3]
    def key(f): b=f.as_base_exp()[0]; return (order.index(b) if b in order else 99, str(f))
    # pull signs out of sums, homogenise printing of sums
    out=[]; 
    for f in sorted(fs,key=key):
        if f==1: continue
        b,p=f.as_base_exp()
        if b.is_Add:
            ts=sorted(b.args,key=lambda t:(t.could_extract_minus_sign(),str(t)))
            s=''
            for i,t in enumerate(ts):
                n=t.could_extract_minus_sign(); s+=(' - ' if n else (' + ' if i else ''))+mono(-t if n else t)
            ks=[k for k in hl.Ks if b.has(k)]
            if ks and p==1 and len(ts)>3:
                k=ks[0]; A,B=sp.factor(b.coeff(k,1)),sp.factor(b.coeff(k,0)); tb=tex(B)
                out.append(r'\bigl[%s\,%s %s\bigr]'%(mono(k),tex(A),tb if tb.startswith('-') else '+ '+tb)); continue
            out.append('(%s)'%s+('^{%s}'%p if p!=1 else ''))
        else: out.append(mono(f))
    n=('' if c==1 and out else str(c))+' '.join(out)
    return sg+(n if den==1 else r'\dfrac{%s}{%s}'%(n,mono(den)))
def mono(t):
    order=[m,M,z1,z2,z3,s1,s2,s3]; c,r=sp.sympify(t).as_coeff_Mul(); o='' if c==1 and r!=1 else str(c)
    fs=[f.as_base_exp() for f in sp.Mul.make_args(r) if f!=1]
    for b,p in sorted(fs,key=lambda x:order.index(x[0]) if x[0] in order else 99):
        nm={m:'m',M:'M'}.get(b) or (r'\varkappa_%s'%str(b)[-1] if str(b).startswith('kappa') else str(b)[0]+'_'+str(b)[-1]) if not b.is_Add else '('+sp.latex(b)+')'
        o+=' '+nm+('^{%s}'%p if p!=1 else '')
    return o.strip()
def rows(H,diag):
    r=[]; O=['11','10','01','00','E']; F=lambda p,bar:(r'\bar F' if bar else 'F')+('^{(%s)}'%p if p!='E' else '_E')
    vec={'11':('R','Y'),'10':('R',),'01':('Y',),'00':(),'E':()}
    d=H[('11','11')]; names={'-':r'\mathcal I_-','+':r'\mathcal I_+','T':r'\mathcal I_T'}
    for t in '-+T':
        e=hl.collect(d.get(t,[]))
        if sp.simplify(e)!=0: r.append((names[t]+' '+F('11',0)+F('11',1),tex(e)))
    for p in O:
        for q in O:
            if (p,q)==('11','11') or (p,q) not in H: continue
            if diag and O.index(p)>O.index(q): continue
            e=hl.collect(H[p,q])
            if sp.simplify(e)==0: continue
            v=[r'\boldsymbol{%s}'%x for x in vec[p]]+[r'\bar{\boldsymbol{%s}}'%x for x in vec[q]]
            st=('(%s\\cdot%s)\\,'%tuple(v) if v else '')+F(p,0)+F(q,1)
            if diag and p!=q:
                w=[r'\boldsymbol{%s}'%x for x in vec[q]]+[r'\bar{\boldsymbol{%s}}'%x for x in vec[p]]
                st+=' + '+('(%s\\cdot%s)\\,'%tuple(w) if w else '')+F(q,0)+F(p,1)
            r.append((st,tex(e)))
    return r
def evalH(H,val,mm,MM,R,Y,Rb,Yb,F,Fb):
    cr=lambda a,b:a[0]*b[1]-a[1]*b[0]; U=(R@Rb)*(Y@Yb); L=cr(R,Rb)*cr(Y,Yb); T=(R@Y)*(Rb@Yb)+(R@Yb)*(Rb@Y)-U
    I={'-':U-L,'+':U+L,'T':T}; vec={'11':(1,1),'10':(1,0),'01':(0,1),'00':(0,0),'E':(0,0)}; tot=0
    num=lambda l: complex(sp.sympify(hl.collect(l)).subs(val).subs({m:mm,M:MM}))
    for k,l in H.items():
        if k==('11','11'): tot+=F['11']*Fb['11']*sum(num(x)*I[t] for t,x in l.items()); continue
        p,q=k; vs=[x for x,u in zip((R,Y),vec[p]) if u]+[x for x,u in zip((Rb,Yb),vec[q]) if u]
        tot+=num(l)*(vs[0]@vs[1] if vs else 1)*F[p]*Fb[q]
    return tot
def table(fn,items):
    s='\\begin{longtable}{@{}>{$\\displaystyle}l<{$}@{\\qquad}>{$\\displaystyle}l<{$}@{}}\n\\toprule\n\\text{structure} & \\text{coefficient}\\\\\n\\midrule\\endhead\n'
    for i,(name,H,diag) in enumerate(items):
        s+=('\\midrule\n' if i else '')+'\\multicolumn{2}{@{}l}{%s}\\\\*[2pt]\n'%name
        s+=''.join('%s & %s\\\\[%s]\n'%(a,b,'10pt' if 'frac' in b else '2pt') for a,b in rows(H,diag))
    open('../generated/%s.tex'%fn,'w').write(s+'\\bottomrule\n\\end{longtable}\n')
P=[('A','A'),('B','B'),('C','C'),('A','B'),('A','C'),('B','C')]
lab=lambda ch:{'qgg':dict(A='2|13',B='3|12',C='1|23'),'gQQg':dict(A='1|23',B='2|13',C='3|12'),'ggg':dict(A='1|23',B='2|31',C='3|12')}[ch]
if __name__=='__main__':
    for ch,ps in(('gQQg',P),('qgg',P),('ggg',[('A','A'),('A','B')])):
        table(ch,[('$\\mathcal H_{(%s)(%s)}$'%(lab(ch)[a],lab(ch)[b]),hl.hsum(ch,a,b),a==b) for a,b in ps])
    X=exch(); assert 'BAD' not in X
    table('qQQ',[('$\\mathcal H_{(1|23)(1|23)}$, projectile mass $m$, pair mass $M$',hl.hsum('qQQ','A','A'),True)])
    table('qQQex',[('$\\mathcal H_{(1|23)(2|13)}$, identical flavours, common mass $m$',X,False)])
    # check T : numerical evaluation of full sums from brute-force tensors, incl. the exchange term
    import lcpt as lc; rng=np.random.default_rng(4); worst=0
    for tr in range(3):
        z=rng.dirichlet([2,2,2]); mm,MM=.7,1.2; v=lambda:rng.normal(size=2); Fv=lambda:dict(zip(['11','10','01','00','E'],rng.normal(size=5)))
        val=dict(zip((z1,z2,z3,s1,s2,s3),list(z)+[1-a for a in z])); 
        for q,e in hl.kfull.items(): val[q]=float(e.subs(val))
        def psi(N,I,za,R,Y,F):
            O=np.zeros(2); E=np.eye(2); n0=N(O,O); r=n0*F['00']+I/(1-za)*F['E']
            for j in(0,1):
                r=r+1j*(N(E[j],O)-n0)*R[j]*F['10']-1j*(N(O,E[j])-n0)*Y[j]*F['01']
                for n in(0,1): r=r+(N(E[j],E[n])-N(E[j],O)-N(O,E[n])+n0)*R[j]*Y[n]*F['11']
            return r
        chs={'qgg':lc.ch_qgg(z,mm),'gQQg':lc.ch_gqqg(z,mm),'ggg':lc.ch_ggg(z),'qQQ':lc.ch_qqq(z,mm,MM)}
        for ch,cs in chs.items():
            for a,b in itertools.product(range(len(cs)),repeat=2):
                A,B=cs[a],cs[b]; R,Y,Rb,Yb=v(),v(),v(),v(); F,Fb=Fv(),Fv(); ex=(psi(A[3],A[4],z[A[0]],R,Y,F)*np.conj(psi(B[3],B[4],z[B[0]],Rb,Yb,Fb))).sum()
                r=evalH(hl.hsum(ch,'ABC'[a],'ABC'[b]),val,mm,MM,R,Y,Rb,Yb,F,Fb); worst=max(worst,abs(r-ex)/abs(ex))
        A=lc.ch_qqq(z,mm,mm)[0]; zs=(z[1],z[0],z[2]); B=lc.ch_qqq(zs,mm,mm)[0]; R,Y,Rb,Yb=v(),v(),v(),v(); F,Fb=Fv(),Fv()
        pb=psi(B[3],B[4],zs[0],Rb,Yb,Fb).transpose(2,1,0,3); ex=(psi(A[3],A[4],z[0],R,Y,F)*np.conj(pb)).sum()
        r=evalH(X,val,mm,mm,R,Y,Rb,Yb,F,Fb); worst=max(worst,abs(r-ex)/abs(ex)); 
    print('T: all H_cc\' incl. exchange vs brute force, worst rel. deviation %.1e'%worst)
