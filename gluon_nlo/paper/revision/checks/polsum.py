import sympy as sp
eps,xi,g,L=sp.symbols('epsilon xi gamma L')
# M^{mm'} = A delta + B uhat uhat (exact d-dim result of the momentum-space integral)
A=-sp.pi/eps*sp.gamma(1-eps/2)*sp.exp(eps/2*(L+2*g))/sp.exp(g*eps/2)  # (mu^2 u^2 e^g/4)^{eps/2}, L=log(mu^2u^2/4)
B=-sp.pi*sp.gamma(1-eps/2)*sp.exp(eps/2*(L+2*g))/sp.exp(g*eps/2)
d=2-eps; R=xi/(1-xi)+(1-xi)/xi
# T.M = d*xi(1-xi)*(A delta_kk' + B uu) + R*(d*A+B) delta_kk'
coef_delta=sp.series(d*xi*(1-xi)*A+R*(d*A+B),eps,0,1).removeO()
coef_uu=sp.series(d*xi*(1-xi)*B,eps,0,1).removeO()
# draft Eq. 6.4 (per N_c, in units where Phat/N_c=2(xi(1-xi)+R)): -(pi/2){Phat[2/eps+2g+L]+4xi(1-xi)[uu-delta/2]}
draft_delta=-(sp.pi/2)*(2*(xi*(1-xi)+R)*(2/eps+2*g+L)-2*xi*(1-xi))
draft_uu=-(sp.pi/2)*4*xi*(1-xi)
print(sp.simplify(sp.expand(coef_delta-draft_delta)), sp.simplify(sp.expand(coef_uu-draft_uu)))
