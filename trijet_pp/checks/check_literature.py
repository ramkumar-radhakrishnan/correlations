"""Check L: massless limit of the gluon-initiated amplitudes against arXiv:2604.07509 (covariant perturbation theory)."""
import numpy as np, itertools, sympy as sp, helicity as hl
rng=np.random.default_rng(8); PM=(1,-1); d=lambda a,b:1.*(a==b)
z=rng.dirichlet([2,2,2]); x,y,w=[rng.normal(size=2) for _ in range(3)]; X=(x,y,w)
val={hl.z1:z[0],hl.z2:z[1],hl.z3:z[2],hl.s1:1-z[0],hl.s2:1-z[1],hl.s3:1-z[2],hl.m:0,hl.M:0}
for q_,v_ in hl.kfull.items(): val[q_]=float(v_.subs(val))
D2=sum(z[i]*z[j]*(X[i]-X[j])@(X[i]-X[j]) for i in range(3) for j in range(i))
cp=lambda V,s:V[0]+1j*s*V[1] if s else 1.
def mine(ch,c,cfg,part):
    a,b,e={'A':(0,1,2),'B':(1,0,2),'C':(2,0,1)}[c] if ch!='ggg' else {'A':(0,1,2),'B':(1,2,0),'C':(2,0,1)}[c]
    s=1-z[a]; R=X[a]-(z[b]*X[b]+z[e]*X[e])/s; Y=X[b]-X[e]; o=hl.CH[ch](c,cfg); r=0
    if part=='E': return sum(float(t[0].subs(val)) for t in o.get('E',[]))/D2
    return sum(float(sp.N(t[0].subs(val)))*cp(R,t[1])*cp(Y,t[2]) for t in o.get('11',[]))/(z[a]*s*(R@R)*(Y@Y))   # A^(11)
ep=lambda h:np.array([1,1j*h])/np.sqrt(2)
Gq=lambda s,l,xi:xi*d(s,l)+d(s,-l); Gg=lambda s,l,xi:(1-xi)*d(s,l)-xi*d(s,-l)
Gt=lambda lb,l,e,xi:(1-xi)*d(l,lb)*ep(e).conj()+xi*d(lb,e)*ep(l).conj()-xi*(1-xi)*d(l,-e)*ep(lb)
z1,z2,z3=z; R12=(z1*x+z2*y)/(z1+z2); R13=(z1*x+z3*w)/(z1+z3); R23=(z2*y+z3*w)/(z2+z3); rr=lambda a,b:(a-b)/((a-b)@(a-b))
rat=[]
def cmp(name,a,b):
    if abs(b)>1e-12 or abs(a)>1e-12: rat.append((name,a/b if abs(b)>1e-12 else np.inf))
for lb,l,s in itertools.product(PM,repeat=3):      # theirs: sigma ; ours: sigma1=-sigma.  overall factor (g^2 p/pi^2) sqrt(zq zqb) removed
    cfg=(lb,-s,-s,l)
    cmp('q reg',mine('gQQg','B',cfg,'11'),2*Gq(s,l,z1/(z1+z3))*Gg(s,lb,z1+z3)*(ep(l).conj()@rr(w,x))*(ep(lb)@rr(R13,y)))
    cmp('qb reg',mine('gQQg','A',cfg,'11'),-2*Gq(-s,l,z2/(z2+z3))*Gg(-s,lb,z2+z3)*(ep(l).conj()@rr(w,y))*(ep(lb)@rr(R23,x)))
    cmp('g reg',mine('gQQg','C',cfg,'11'),-2/(z1+z2)*sum(Gg(s,e,z1/(z1+z2))*(ep(e)@rr(y,x))*(Gt(lb,l,e,z1+z2)@rr(R12,w)) for e in PM))
    cmp('q inst',mine('gQQg','B',cfg,'E'),-z3*z1*z2/(z1+z3)*d(s,l)*d(l,lb)/D2)
    cmp('qb inst',mine('gQQg','A',cfg,'E'),z3*z1*z2/(z2+z3)*d(-s,l)*d(l,lb)/D2)
    cmp('g inst',mine('gQQg','C',cfg,'E'),-z3*(1+z3)*z1*z2/(z1+z2)**2*d(l,lb)/D2)
def th(lb,l,xb,xi,x1,x2,x3,q1,q2,q3):   # regular topology A of the reference: pair (1:xi,2:xib), gluon 3: lambda
    W=(q1*x1+q2*x2)/(q1+q2)
    return -2*sum((Gt(e,xb,xi,q1/(q1+q2))@rr(x2,x1))*(Gt(lb,l,e,q1+q2)@rr(W,x3)) for e in PM)
for lb,l,xb,xi in itertools.product(PM,repeat=4):   # gluon1: xi, gluon2: xib, gluon3: lambda
    cfg=(lb,xi,xb,l); e=[mine('ggg',c,cfg,'E') for c in 'ABC']
    cmp('ggg reg A',mine('ggg','C',cfg,'11'),th(lb,l,xb,xi,x,y,w,z1,z2,z3))
    cmp('ggg reg B',-mine('ggg','A',cfg,'11'),th(lb,xi,xb,l,w,y,x,z3,z2,z1))
    cmp('ggg reg C',-mine('ggg','B',cfg,'11'),th(lb,xb,l,xi,x,w,y,z1,z3,z2))
    K=lambda a,b,c:(b-a)*(1+c)/(a+b)**2+1
    p=-z1*z2*z3/2/D2
    cmp('ggg inst A',e[2]-e[1],p*(K(z1,z2,z3)*d(lb,l)*d(xi,-xb)+K(z1,z3,z2)*d(lb,xb)*d(xi,-l)-2*d(lb,xi)*d(l,-xb)))
    cmp('ggg inst B',-(e[0]-e[1]),p*(K(z3,z2,z1)*d(lb,xi)*d(l,-xb)+K(z3,z1,z2)*d(lb,xb)*d(xi,-l)-2*d(lb,l)*d(xi,-xb)))
out={}
for n,r in rat: out.setdefault(n,set()).add(complex(np.round(r,8)))
for n,r in out.items(): print('%-11s ratio ours/theirs ='%n,r)
