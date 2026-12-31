"""Analytic derivation of the one-loop vertex: numerators from the Clifford algebra in d transverse dimensions, exact beta
integral, integrand in xi compared with the printed one, exact xi integral (mpmath) vs the closed form.
argument 0: emission before the shock wave (W=0); 1: after it (W=P^2/(z(1-z)))."""
import sympy as sp, mpmath as mp, sys
z,xi,b=sp.symbols('z xi beta',positive=True); y=1-z; w=1-xi; eta=y-xi; a=xi-y
s0=sp.eye(2); s1=sp.Matrix([[0,1],[1,0]]); s2=sp.Matrix([[0,-sp.I],[sp.I,0]]); s3=sp.diag(1,-1); Kr=sp.kronecker_product
S=[sp.Matrix(m) for m in(Kr(s1,s0),Kr(s2,s0),Kr(s3,s1),Kr(s3,s2),Kr(s3,s3))]; one=sp.eye(4)
def dot(v):
    r=sp.zeros(4,4)
    for i,c in enumerate(v):
        if c!=0: r+=S[i]*c
    return r
k=[sp.Integer(1),0,0,0,0]; plus=lambda u,v:[p+q for p,q in zip(u,v)]; sq=lambda v:sum(c*c for c in v)
proj=lambda M,lam:M[0][0,0]-lam*sp.I*M[1][0,0]
born=lambda lam:proj([one*(2*k[i]/z)+dot(k)*S[i]/y for i in(0,1)],lam)
def num_B(L,dd,W):
    lk=plus(k,L); D1=W-sq(L)/(xi*w); D3=W-(1/z+sq(L)/xi+sq(lk)/eta); out=[]
    for i in(0,1):
        V=one*(2*k[i]/z)+dot(lk)*S[i]/eta+S[i]*dot(L)/w; r=sp.zeros(4,4)
        for j in range(dd):
            e=one*(2*L[j]/xi)+dot(L)*S[j]/w; A=one*(2*L[j]/xi)+S[j]*dot(lk)/eta+dot(k)*S[j]/y
            r+=A*V*e+A*S[i]*S[j]*D1/w+S[j]*S[i]*e*D3/eta
        out.append(r)
    return out
def num_D(L,dd,W):
    qb=plus(k,L); D1=W-sq(L)/(xi*w); Dp=W-(sq(L)/w+1/y+sq(qb)/a); out=[]
    for i in(0,1):
        A=one*(2*k[i]/z)-dot(qb)*S[i]/a+S[i]*dot(L)/w; r=A*4*D1/xi
        for j in range(dd):
            e=one*(2*L[j]/xi)+dot(L)*S[j]/w; C=one*(2*L[j]/xi)+dot(k)*S[j]/y-S[j]*dot(qb)/a
            r+=C*A*e+S[j]*S[i]*e*Dp/a
        out.append(-r)
    return out
LE,LA,LW,LX,LY,LZ=syms=sp.symbols('LE LA LW LX LY LZ')
def intrat(P,A,B,lA,lB):
    q,r=sp.div(sp.Poly(P,b),sp.Poly(A+(B-A)*b,b)); return sp.integrate(q.as_expr(),(b,0,1))+r.as_expr()*(lB-lA)/(B-A)
def intlog(P,A,B,lA,lB):
    return sum(c*(lB/(n+1)-(B-A)/(n+1)*intrat(b**(n+1),A,B,lA,lB)) for (n,),c in sp.Poly(sp.expand(P),b).terms())
printed={('B',1):{'LE':-1/xi,'LW':2-xi-1/xi,'LX':2-xi-2/xi,'LY':xi-2+3/xi,'LZ':xi-2+2/xi,'1':-xi/y},
 ('D',1):{'LA':1/xi,'LW':2-xi-1/xi,'LX':2-xi-2/xi,'LY':xi-2+1/xi,'LZ':xi-2,'1':-1},
 ('B',-1):{'LE':-xi/y**2+2/y-1/xi,'LW':-1/xi,'LX':-xi/y**2+2/y-2/xi,'LY':2*xi/y**2-4/y+3/xi,'LZ':xi/y**2-2/y+2/xi,'1':-xi/y},
 ('D',-1):{'LA':xi/y**2-2/y+1/xi,'LW':-1/xi,'LX':-xi/y**2+2/y-2/xi,'LY':1/xi,'LZ':-xi/y**2+2/y,'1':(1-xi)/y}}
if __name__=='__main__':
    tl=len(sys.argv)>1 and sys.argv[1]=='1'; W=1/(z*y) if tl else 0; e=sp.symbols('e0:5'); z0={x:0 for x in e}
    for n in('B','D'):
        num,c,pref=(num_B,-xi/y,xi**2*w*eta/y) if n=='B' else (num_D,-w/z,xi*w*w*a/z); R={}
        for dd in(2,3,4):
            L=([b*c+e[0]]+list(e[1:dd])+[0]*5)[:5]; M=num(L,dd,W)
            for lam in(1,-1):
                P=proj(M,lam); R[lam,dd]=sp.cancel(sp.together(sum(sp.diff(P,e[m],2) for m in range(dd)).subs(z0)/4/born(lam)))
                if dd==2: R[lam,'n']=sp.cancel(sp.together(P.subs(z0)/born(lam)))
        # Delta = var * dl * (A+(B-A)beta), var = beta (before) or -(1-beta) (after)
        if n=='B': dl,lp,A,B,lA,lB=xi/(y**2*z),LX-2*LY-LZ,y*w,eta,LY+LW,LE
        else: dl,lp,A,B,lA,lB=w/(z**2*y),LW-2*LZ-LY,z*xi,a,LZ+LX,LA
        var=b if not tl else b-1; lvar=sp.log(b) if not tl else sp.log(1-b)
        for lam in(1,-1):
            l2,l3,l4=[R[lam,q] for q in(2,3,4)]; dd_=-sp.Rational(3,2)*l2+2*l3-l4/2; f=lambda X:sp.expand(sp.cancel(sp.together(X*pref/2/xi)))
            p=f(l2); pole=sp.integrate(p,(b,0,1)); r=-lp*pole-sp.integrate(p*lvar,(b,0,1))-intlog(p,A,B,lA,lB)-2*sp.integrate(f(dd_),(b,0,1))
            r=sp.expand(r+intrat(sp.cancel(f(R[lam,'n'])/dl/var),A,B,lA,lB)); co={str(s):r.coeff(s) for s in syms}; co['1']=r.subs({s:0 for s in syms})
            ok=all(sp.simplify(co[q]-printed[n,lam].get(q,0))==0 for q in co)
            print('after ' if tl else 'before',n,'photon helicity',lam,'pole',sp.apart(sp.factor(pole),xi),'| integrand = printed one:',ok, '' if ok else {q:sp.apart(sp.factor(v),xi) for q,v in co.items()})
    if not tl:
        mp.mp.dps=20
        for zz in(.2,.65):
            for lam in(1,-1):
                yy=1-mp.mpf(zz); al=mp.mpf(10)**-9
                def g(n,x):
                    lg=dict(LE=mp.log(abs(yy-x)),LA=mp.log(abs(x-yy)),LW=mp.log(1-x),LX=mp.log(x),LY=mp.log(yy),LZ=mp.log(1-yy)); lg['1']=1
                    return sum(fn[n,q](zz,x)*lg[q] for q in printed[n,lam])
                fn={(n,q):sp.lambdify((z,xi),v,'mpmath') for n in('B','D') for q,v in printed[n,lam].items()}
                I=mp.quad(lambda t:g('B',mp.e**t)*mp.e**t,[mp.log(al),mp.log(al)/2,-5,-2,mp.log(yy)])+mp.quad(lambda x:g('D',x),[yy,(1+yy)/2,1])
                c_=-2*mp.log(al)-1.5+mp.log(yy); C=c_*mp.log(zz*yy)+mp.log(al)**2-mp.log(yy)**2/2-mp.polylog(2,zz)+mp.pi**2/3-3.5-(zz/2 if lam==1 else 0)
                print('z=%.2f lam=%+d: integral - closed form = %s (alpha=1e-9)'%(zz,lam,mp.nstr(I-C,3)))
