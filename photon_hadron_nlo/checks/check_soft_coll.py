"""soft and collinear limits of q->q gamma g"""
from lcpt import *
rng=np.random.default_rng(4); z=.35
k,q,g_,l1=rng.normal(size=(4,2)); x=1e-6; l2=k+q+g_-l1; G=g_-l2; w=0
for hk in(1,-1):
  for hg in(1,-1):
    e=pol(hg).conj(); r=REAL(z,x,k,q,g_,l1,l2,1,hk,hg); pb,pv=LO(z,k,q,1,hk); B=-2*(e@G)/(G@G); A=2*(e@g_)/(g_@g_)
    pred=dict(UVt_1=pb*B,UVt_2=pv*B,tV_1=pb*A,tV_2=pv*A)
    w=max(w,max(abs(r[m]-pred[m])/abs(pred[m]) for m in pred))
print('soft limit xi=1e-6, four structures vs LO x eikonal: max rel dev %.1e'%w)
def sq(z,x,k,q,g_,l1,l2,names): return .5*sum(abs(sum(REAL(z,x,k,q,g_,l1,l2,h,a,b)[n] for n in names))**2 for h in(1,-1) for a in(1,-1) for b in(1,-1))
lo2=lambda z,k,q,i:.5*sum(abs(sum(LO(z,k,q,h,a)[j] for j in i))**2 for h in(1,-1) for a in(1,-1))
# final-state: gluon || quark, only "gluon after" operators tV; LO with parent quark K=q+g
x=.2; K=rng.normal(size=2); X=x/(1-z); n=np.array([.6,.8])
for d in(1e-3,1e-5):
    g1=X*K+d*n; q1=K-g1; s=sq(z,x,k,q1,g1,ZERO,ZERO,['tV_1','tV_2'])/(1-z-x)
    print('gluon||final quark   ',d,s*d*d/(lo2(z,k,K,(0,1))/(1-z)*2*(1+(1-X)**2)))
# initial-state: gluon || incoming quark: gluon crosses first; LO with incoming fraction 1-x
def LOf(f,z,k,q): return .5*sum(abs(sum(LO(z/f,k,q,h,a)))**2 for h in(1,-1) for a in(1,-1))
for d in(1e-3,1e-5):
    G=d*n; l1=np.array([.7,-.4]); q1=l1-k-G; s=sq(z,x,k,q1,G,l1,ZERO,['UVt_1','UVt_2'])/(1-z-x)
    f=1-x; print('gluon||incoming quark',d,s*d*d/(LOf(f,z,k,q1)/(1-z/f)*2*(1+f*f)))
