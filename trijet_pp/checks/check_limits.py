"""Check R: radial functions (integral representation, closed forms, differential equations).
Check S: soft-gluon limit of every channel with random Wilson lines.   Check K: collinear limits and splitting functions (symbolic)."""
import numpy as np, sympy as sp, itertools
from scipy.integrate import quad
from scipy.special import kv
import helicity as hl, check_colour as cc
from feynman import sun
rng=np.random.default_rng(11)
def G(al,be,R,Y,za,zb,zc,e2,o2):
    a=zb*zc/(za*(1-za)**2)
    def f(t):
        u=np.exp(-t); A=e2+u*o2/a; D=R*R+a*Y*Y/u; x=np.sqrt(A*D)
        return u**(-be)*(A/D)**((al+be)/2)*kv(al+be,x)
    t0=max(0,np.log(R*R/(a*Y*Y)))
    return a**be/(2*za*(1-za))*sum(quad(f,l,h,epsabs=0,epsrel=1e-11,limit=200)[0] for l,h in ((0,t0+1),(t0+1,t0+6),(t0+6,t0+16),(t0+16,t0+40)))
def radial():
    za,zb,zc=.25,.45,.3; s=1-za; R,Y=1.1,.7; a=zb*zc/(za*s*s); D=np.sqrt(za*s*R*R+zb*zc/s*Y*Y); cY=np.sqrt(Y*Y+R*R/a); cR=np.sqrt(R*R+a*Y*Y)
    e2,o2=.8,.5; E=np.sqrt((e2+o2/a)/(za*s)); GE=E*kv(1,E*D)/D; g=lambda al,be,R=R,Y=Y:G(al,be,R,Y,za,zb,zc,e2,o2); h=1e-3
    lap=(g(0,0,R+h)-2*g(0,0)+g(0,0,R-h))/h**2+(g(0,0,R+h)-g(0,0,R-h))/(2*h*R)
    print('R: (-lap_R+eps^2)G00=G_E: %.1e ; G10,G01,G11 from derivatives: %.1e %.1e %.1e'%((-lap+e2*g(0,0))/GE-1,
      -(g(0,0,R+h)-g(0,0,R-h))/(2*h*R)/g(1,0)-1, -(g(0,0,R,Y+h)-g(0,0,R,Y-h))/(2*h*Y)/g(0,1)-1, -(g(0,1,R+h)-g(0,1,R-h))/(2*h*R)/g(1,1)-1))
    m=.9; g=lambda al,be:G(al,be,R,Y,za,zb,zc,0,m*m); c=1/(za*s*R*R)
    print('R: eps=0 closed forms  G11 %.1e  G10 %.1e'%(c*(m*kv(1,m*Y)/Y-m*kv(1,m*cY)/cY)/g(1,1)-1, c*(kv(0,m*Y)-kv(0,m*cY))/g(1,0)-1))
    g=lambda al,be:G(al,be,R,Y,za,zb,zc,m*m,0); c=1/(za*s*Y*Y)
    print('R: omega=0 closed forms G11 %.1e  G01 %.1e'%(c*m*kv(1,m*cR)/cR/g(1,1)-1, c*kv(0,m*cR)/g(0,1)-1))
    g=G(1,1,R,Y,za,zb,zc,1e-10,1e-10); print('R: massless G11=1/(Y^2 D^2): %.1e'%(1/(Y*Y*D*D)/g-1))
cp=lambda V,s:V[0]+1j*s*V[1] if s else 1.
CAS={'qgg':((1,0,2),(2,0,1),(0,1,2)),'gQQg':((0,1,2),(1,0,2),(2,0,1)),'ggg':((0,1,2),(1,2,0),(2,0,1))}
def amp(ch,z,X,Vf,cfg,T,F):
    """massless coordinate-space amplitude: sum_c Psi1 (S3-S1)-Psi2 (S2-S1), Wilson lines Vf(x)"""
    val=dict(zip((hl.z1,hl.z2,hl.z3,hl.s1,hl.s2,hl.s3),list(z)+[1-a for a in z])); val.update({hl.m:0,hl.M:0})
    for q,v in hl.kfull.items(): val[q]=v.subs(val)
    D2=sum(z[i]*z[j]*(X[i]-X[j])@(X[i]-X[j]) for i in range(3) for j in range(i)); w=sum(a*b for a,b in zip(z,X)); tot=0
    for c,(a,b,e) in zip('ABC',CAS[ch]):
        s=1-z[a]; xn=(z[b]*X[b]+z[e]*X[e])/s; R=X[a]-xn; Y=X[b]-X[e]; o=hl.CH[ch](c,cfg)
        N=sum(float(sp.N(t[0].subs(val)))*cp(R,t[1])*cp(Y,t[2]) for t in o.get('11',[])); I=sum(float(sp.N(t[0].subs(val))) for t in o.get('E',[]))
        p1=N/(Y@Y*D2)+I/D2; p2=N/(Y@Y*z[a]*s*(R@R))
        if p1==0 and p2==0: continue
        P2=[None]*3; P2[a]=X[a]; P2[b]=P2[e]=xn; S=lambda P:cc.S3(ch,c,[Vf(p) for p in P],T,F); S1=S([w]*3)
        tot=tot+p1*(S(X)-S1)-p2*(S(P2)-S1)
    return tot
def soft():
    T,F=sun(3); Ad=-1j*F; H=[(lambda h:(h+h.conj().T)/3)(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))) for _ in range(6)]
    from scipy.linalg import expm
    H=[h-np.trace(h)/3*np.eye(3) for h in H]
    def Vf(x):  # smooth random field
        c=[np.sin(x[0]+.3),np.cos(1.3*x[1]),np.sin(x[0]*x[1]),np.cos(x[0]-x[1]),x[0]*.5,x[1]*.4]; return expm(1j*sum(a*h for a,h in zip(c,H)))
    KK=lambda a,b:(a-b)/((a-b)@(a-b)); eps=lambda h:np.array([1,-1j*h])/np.sqrt(2)
    for ch in('qgg','gQQg','ggg'):
        z3=1e-6; z1=.37*(1-z3); z=(z1,1-z1-z3,z3); X=[rng.normal(size=2) for _ in range(3)]; x,y,g=X; r=x-y; w=(z1*x+z[1]*y)/(1-z3); u=lambda v:cc.adj(v,T)
        V=Vf; err=0; f=1j*F
        # LO operators:  S_LO(x,y) [..] and emission operators.  LO vertex in helicity form, 2 -> psi_LO
        for cfg in itertools.product((1,-1),repeat=4):
            M=amp(ch,z,X,V,cfg,T,F); h3=cfg[3]; K=lambda p:2*KK(p,g)@eps(h3)
            if ch=='qgg':    # q -> q g ; colour out [j,i,b,c]
                sg,sf,h2=cfg[:3]; co=hl.Vq(sg,sf,h2,hl.z1,hl.z2,1,0); psi=float(sp.N(sp.sympify(co[0]).subs({hl.z1:z1,hl.z2:1-z1})))*cp(-r,co[1])/(r@r)
                L=lambda a,b:np.einsum('ik,bd,dkj->jib',a,u(b),T)     # V(a) t^d U^{bd}
                B1=np.einsum('ik,bd,ce,ekl,dlj->jibc',V(x),u(V(y)),u(V(g)),T,T); B2=np.einsum('ik,bd,ce,edf,fkj->jibc',V(x),u(V(y)),u(V(g)),Ad,T)
                A1=np.einsum('cik,jkb->jibc',T,L(V(x),V(y))); A2=np.einsum('cbd,jid->jibc',Ad,L(V(x),V(y)))
                Bw=np.einsum('ce,bil,lk,ekj->jibc',u(V(g)),T,V(w),T); Aw=np.einsum('bik,ckl,lj->jibc',T,T,V(w))
            if ch=='gQQg':
                h,a1,a2=cfg[:3]; co=hl.Vg(h,a1,a2,hl.z1,hl.z2,1,0); psi=float(sp.N(sp.sympify(co[0]).subs({hl.z1:z1,hl.z2:1-z1})))*cp(r,co[1])/(r@r)
                dd=lambda M:M.conj().T
                B1=np.einsum('ik,ekl,alm,mj,ce->aijc',V(x),T,T,dd(V(y)),u(V(g))); B2=-np.einsum('ik,akl,elm,mj,ce->aijc',V(x),T,T,dd(V(y)),u(V(g)))
                A0=np.einsum('ik,akl,lj->aij',V(x),T,dd(V(y))); A1=np.einsum('cik,akj->aijc',T,A0); A2=-np.einsum('aik,ckj->aijc',A0,T)
                Bw=np.einsum('dij,db,ce,eba->aijc',T,u(V(w)),u(V(g)),Ad); Aw=np.einsum('dij,cdb,ba->aijc',T,Ad,u(V(w)))
            if ch=='ggg':
                h,h1,h2=cfg[:3]; co=hl.V3(h,h1,h2,hl.z1,hl.z2,1); psi=float(sp.N(sp.sympify(co[0]).subs({hl.z1:z1,hl.z2:1-z1})))*2*z1*(1-z1)*cp(-r,co[1])/(r@r)
                U1,U2,U3,Uw=[u(V(p)) for p in(x,y,g,w)]
                B1=np.einsum('ad,be,cg,gdk,ike->iabc',U1,U2,U3,Ad,f); B2=np.einsum('ad,be,cg,gek,idk->iabc',U1,U2,U3,Ad,f)
                A0=np.einsum('ad,be,ide->iab',U1,U2,f); A1=np.einsum('cad,idb->iabc',Ad,A0); A2=np.einsum('cbd,iad->iabc',Ad,A0)
                Bw=np.einsum('dab,de,cg,gei->iabc',f,Uw,U3,Ad); Aw=np.einsum('dab,cde,ei->iabc',f,Ad,Uw)
            So=psi*(K(x)*(B1-A1)+K(y)*(B2-A2)-K(w)*(Bw-Aw))
            nM=np.abs(M).max(); nS=np.abs(So).max()
            if max(nM,nS)>1e-3: err=max(err,np.abs(M-So).max()/nS)
        print('S: soft gluon limit',ch,' max rel. deviation at z3=1e-6: %.1e'%err)
def coll():
    z1,z2,z3,s1,s2,s3=hl.z1,hl.z2,hl.z3,hl.s1,hl.s2,hl.s3; CF,Nc,TR=sp.symbols('C_F N_c T_R')
    red=lambda e:sp.simplify(sp.sympify(e).subs(hl.kfull).subs(hl.full).subs(z2,1-z1-z3))
    P={'q>g':lambda u:(1+(1-u)**2)/u,'q>q':lambda u:(1+u**2)/(1-u),'g>q':lambda u:u**2+(1-u)**2,'g>g':lambda u:2*(u/(1-u)+(1-u)/u+u*(1-u))}  # colour stripped
    # kappa * UU/(z_a^2 s_a^2) must equal  N_split:  [LO(i->a n) kappa_LO sum VV] x [splitting n->b c]/(...)
    kap={'qgg':1/(z2*z3),'gQQg':1/z3,'qQQ':sp.Integer(1),'ggg':1/(z1*z2*z3)}
    split={('qgg','A'):('q>g',z2,s2,'q>q',z1),('qgg','B'):('q>g',z3,s3,'q>q',z1),('qgg','C'):('q>q',z1,s1,'g>g',z2),('gQQg','A'):('g>q',z1,s1,'q>q',z2),
           ('gQQg','B'):('g>q',z2,s2,'q>q',z1),('gQQg','C'):('g>g',z3,s3,'g>q',z1),('qQQ','A'):('q>q',z1,s1,'g>q',z2),('ggg','A'):('g>g',z1,s1,'g>g',z2)}
    r=set()
    for (ch,c),(p1,za,sa,p2,zb) in split.items():
        H=hl.hsum(ch,c,c)[('11','11')]; cf=lambda t:hl.collect(H.get(t,[])); UU=cf('-')+cf('+')
        # P1(z_a) P2(z_b/s_a)/s_a  is the product of leading-order emission probabilities
        r.add((ch,c,sp.simplify(red(kap[ch]*UU/(za**2*sa**2))/red(P[p1](za)*P[p2](zb/sa)/sa))))
    for x in sorted(r,key=str): print('K: kappa*UU/(z_a s_a)^2 / [P(z_a) P(z_b/s_a)/s_a] =',x)
    # massive: q>q g and g>Q Qb quasi-collinear functions from the emission-after paths of H
    PP,m=sp.symbols('P2 m',positive=True)
    o=hl.hsum('gQQg','C','C'); g=lambda k:hl.collect(o[k]); u=z1/(1-z3); X=(hl.collect(o['11','11']['-'])+hl.collect(o['11','11']['+']))*PP+g(('10','10'))
    ref=(u**2+(1-u)**2)+2*u*(1-u)*m**2/(PP+m**2); print('K: g>QQb quasi-collinear, ratio (should be P-independent):',sp.factor(sp.simplify(red(X)/(PP+m**2)/red(ref))))
    o=hl.hsum('qgg','A','A'); g=lambda k:hl.collect(o[k]); u=z3/(1-z2); w2=(u*m)**2; X=(hl.collect(o['11','11']['-'])+hl.collect(o['11','11']['+']))*PP+g(('10','10'))
    ref=(1+(1-u)**2)/(2*u)-u*(1-u)*m**2/(PP+w2); print('K: q>qg quasi-collinear, ratio:',sp.factor(sp.simplify(red(X)/(PP+w2)/red(ref))))
if __name__=='__main__': radial(); soft(); coll()
