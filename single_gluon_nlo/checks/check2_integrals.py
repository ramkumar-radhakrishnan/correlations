"""Fourier/collinear integrals and one-loop constants."""
import sympy as sp, numpy as np
a,b,c,d,u=sp.symbols('a b c d u',positive=True)  # R0=(a,b), r=(c,d), u=xi xibar
D=a*a+b*b+u*(c*c+d*d)
lap=lambda g: sp.simplify(u*(sp.diff(g,a,2)+sp.diff(g,b,2))+sp.diff(g,c,2)+sp.diff(g,d,2))
print('2a (u Lap_R + Lap_r)(1/D) =',lap(1/D),';  on R_m r_j/(r^2 D):',[lap(R*q/((c*c+d*d)*D)) for R in(a,b) for q in(c,d)])
print('2b dR_m contraction identity  :',[sp.simplify(sp.diff(a*q/((c*c+d*d)*D),a)+sp.diff(b*q/((c*c+d*d)*D),b)+sp.diff(1/D,q)) for q in(c,d)])
# J_ij(R)= int d^2r r_i (r-R)_j/(r^2 (r-R)^2) = delta_ij pi ln(L/R)... - pi (Rhat Rhat - delta/2)
def J(R,L=400.):
    # polar grid around r=0, difference regulated by disc |r|<L ; angular average analytic by FFT-like sum
    n=2048; ph=(np.arange(n)+.5)*2*np.pi/n
    s=np.concatenate([np.linspace(0,1,4001)[:-1],np.linspace(1,2,4001)[:-1],np.exp(np.linspace(np.log(2),np.log(L/R),6001))])
    m=.5*(s[1:]+s[:-1]); w=np.diff(s)
    x=m[:,None]*np.cos(ph); y=m[:,None]*np.sin(ph); q2=(x-1)**2+y**2
    g=2*np.pi/n
    f=lambda A,B: ((A*B/(m[:,None]**2*q2)).sum(1)*g*m*w).sum()
    return np.array([[f(x,x-1),f(x,y)],[f(y,x-1),f(y,y)]])
j=J(1.0)
print('2c trace/(2 pi ln L/R)        :',np.trace(j)/(2*np.pi*np.log(400)),'  traceless xx (-pi/2 expected):',(j[0,0]-j[1,1])/2,' xy:',j[0,1])
x=sp.symbols('x',positive=True); U=x*(1-x)
g1=sp.integrate(sp.expand((U-2)*(-1))*sp.log(x)*2,(x,0,1))
print('2d gluon const  int (u-2)(-ln u) =',sp.nsimplify(sp.simplify(g1)),' (LM: -67/18)')
q=sp.integrate(sp.expand(-(1-2*U))*sp.log(x)*2,(x,0,1)); print('2e quark const int (1-2u)(-ln u) =',sp.simplify(q),' minus O(eps) 1/3 ->',sp.simplify(q-sp.Rational(1,3)),'(LM: 10/9)')
dl=sp.symbols('dl',positive=True)
print('2f int (1-u)^2/u -> 2 ln(1/dl) +',sp.integrate(U-2,(x,0,1)),';  int (1-2u) =',sp.integrate(1-2*U,(x,0,1)))
