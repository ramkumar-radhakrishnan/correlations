"""H_BFKL of the draft (eq:HBFKL) acting on the charge correlator of a q-qbar dipole,
<rho^f(x) rho^f(y)> = C_F [d(x-x0)-d(x-x1)][d(y-x0)-d(y-x1)], smeared with a test function phi(x,y).
Compare the integrand in the emission point z with the dipole (Mueller) BFKL kernel."""
import numpy as np
rng=np.random.default_rng(3)
CF=4/3
K=lambda a,b,z: np.dot(a-z,b-z)/(np.dot(a-z,a-z)*np.dot(b-z,b-z))
KD=lambda a,b,z: K(a,a,z)-2*K(a,b,z)+K(b,b,z)
P=[rng.normal(size=2) for _ in range(2)]
c={(0,0):CF,(1,1):CF,(0,1):-CF,(1,0):-CF}
A=rng.normal(size=(2,2)); B=rng.normal(size=2)
phi=lambda x,y: np.exp(-0.3*(x@x+y@y))*(1+0.4*x@A@y+B@x-0.7*B@y)   # not symmetric
worst=0
for _ in range(2000):
    z=rng.normal(size=2)*2
    Iu=sum(cv*phi(P[a],P[b])*KD(P[a],P[b],z) for (a,b),cv in c.items())
    Iu+=-2*phi(z,z)*sum(cv*K(P[a],P[b],z) for (a,b),cv in c.items())
    Iu+=sum(cv*phi(z,P[a])*(2*K(P[a],P[b],z)-K(P[b],P[b],z)) for (a,b),cv in c.items())
    Iu+=sum(cv*phi(P[a],z)*(2*K(P[a],P[b],z)-K(P[b],P[b],z)) for (a,b),cv in c.items())
    M=KD(P[0],P[1],z)
    D=lambda u,v: phi(u,u)+phi(v,v)-phi(u,v)-phi(v,u)
    Id=-CF*M*(D(P[0],z)+D(z,P[1])-D(P[0],P[1]))
    worst=max(worst,abs(Iu-Id)/(abs(Id)+1e-12))
print('max relative difference between H_BFKL integrand and -C_F M [D(x0,z)+D(z,x1)-D(x0,x1)]: %.2e'%worst)
