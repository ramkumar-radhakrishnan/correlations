"""UV cancellation: kap^2 x integrand at large kap (relative to the LO amplitude) vs the analytic coefficients, and exact
cancellation of the mass-subtracted self-energy against the coincidence limit of the crossing graph."""
import warnings; warnings.filterwarnings('ignore')
from lcpt import *
import sympy as sp
rng=np.random.default_rng(3); z=.35; k,q=rng.normal(size=(2,2)); K=3e3; n=8; worst=0
ring=[K*np.array([np.cos(t),np.sin(t)]) for t in np.arange(n)*2*np.pi/n+.1]
for hk in(1,-1):
  b,a=LO(z,k,q,1,hk)
  for xi in(.1,.3,.5,.62,.68,.8,.95):
    R=[VIRT(z,xi,k,q,p,1,hk,Pin=1e-300) for p in ring]; f=lambda m:sum(r.get(m,0) for r in R)*K*K/n
    X=xi/(1-z); ana=(2*(1+(1-xi)**2) if X<1 else 2*(1-xi)**2) if hk==1 else (2*(1+(1-X)**2) if X<1 else 2.)
    worst=max(worst,abs((f('EGA_3')+f('PAIR_3'))/b-ana),abs((f('EGA_0')+f('PAIR_0'))/a-ana))
print('vertex UV coefficient vs analytic profile, both photon helicities: max dev %.1e'%worst)
y,al,x=sp.symbols('y alpha x',positive=True)
F=lambda e:sp.integrate(sp.expand(e),x)
G=lambda e,lo,hi:F(e).subs(x,hi)-F(e).subs(x,lo)
vert=G(2*(1+(1-x)**2)/x,al,y)+G(2*(1-x)**2/x,y,1); legs=G((1+(1-x)**2)/x,al,1)+G((1+(1-x/y)**2)/x,al,y)
vert2=G(2*(1+(1-x/y)**2)/x,al,y)+G(2/x,y,1)
print('second helicity:',sp.limit(sp.simplify(sp.expand_log(vert2-legs,force=True)),al,0))
print('vertex + external legs, cutoff alpha->0:',sp.limit(sp.simplify(sp.expand_log(vert-legs,force=True)),al,0))
mx=0
for xi in(.1,.4,.6):
  for hk in(1,-1):
    y_=1-z; lam=rng.normal(size=2); l=k+q; Db=-mi(z,k)-mi(y_,-k); Dl=mi(z,k)+mi(y_,q)-l@l; ek=eps(pol(hk).conj(),k,z)
    av=lambda f:sum(f(R*np.array([np.cos(t),np.sin(t)])) for t in np.arange(32)*np.pi/16)/32
    R=1.7; bb=bar(u(y_,-k,1)); fb=bar(u(y_,q,1))
    s=av(lambda p:bb@(SE(y_,-k,xi,p-xi/y_*k,Db)-SE(y_,-k,xi,p-xi/y_*k,0.))@on(y_,-k)/y_/Db@ek@u(1.,ZERO,1)/Db)
    c=av(lambda p:VIRT(z,xi,k,-k+l*0+q+k,p-xi/y_*k,1,hk,kg=xi/y_*l,Pin=1e-300)['GEA_2']); mx=max(mx,abs(s+c)/abs(c))
    s=av(lambda p:fb@ek@on(1.,l)/Dl@(SE(1.,l,xi,p+xi*l,Dl)-SE(1.,l,xi,p+xi*l,0.))@u(1.,l,1)/Dl)
    c=av(lambda p:VIRT(z,xi,k,q,p,1,hk,kg=xi*l,Pin=1e-300)['EAG_1']); mx=max(mx,abs(s+c)/abs(c))
print('self-energy + crossing graph at coincident points (gluon kick = momentum fraction x total kick): %.1e'%mx)
