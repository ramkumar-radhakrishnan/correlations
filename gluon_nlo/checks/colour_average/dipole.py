# test of the averaged formulas for ordered and anticommutator products, quark-antiquark singlet
import numpy as np, itertools
from su3 import *
I3=np.eye(3)
rhoP=[np.kron(t[a],I3) for a in range(8)]
rhoQ=[np.kron(I3,-t[a].T) for a in range(8)]
psi=np.zeros(9,complex)
for i in range(3): psi[3*i+i]=1/np.sqrt(3)
rho={'P':rhoP,'Q':rhoQ}
ev=lambda M: psi.conj()@M@psi
def n(u,v): return np.real(sum(ev(rho[u][a]@rho[v][a]) for a in range(8)))
def sym3(a,b,c,u1,u2,u3):
    ops=[(rho[u1][a]),(rho[u2][b]),(rho[u3][c])]
    return sum(ops[p[0]]@ops[p[1]]@ops[p[2]] for p in itertools.permutations(range(3)))/6
def sigma(u1,u2,u3):
    return sum(d[e,f_,g]*ev(sym3(e,f_,g,u1,u2,u3)) for e,f_,g in itertools.product(range(8),repeat=3) if d[e,f_,g]!=0)
rng=np.random.default_rng(1)
C=rng.normal(size=(8,8,8))
Phi=np.einsum('abc,abc',C,f); Cd=np.einsum('abc,abc',C,d)
den=(N**2-4)*(N**2-1)
dl=lambda u,v: 1.0 if u==v else 0.0
worst=0
for u1,u2,u3 in itertools.product('PQ',repeat=3):
    s=sigma(u1,u2,u3)
    lhs_o=sum(C[a,b,c]*ev(rho[u1][a]@rho[u2][b]@rho[u3][c]) for a,b,c in itertools.product(range(8),repeat=3))
    rhs_o=N*Cd/den*s+1j/(2*(N**2-1))*(Phi*dl(u1,u2)*n(u1,u3)+Phi*dl(u2,u3)*n(u1,u2)-Phi*dl(u1,u3)*n(u1,u2))
    lhs_a=sum(C[a,b,c]*ev(rho[u1][a]@(rho[u2][b]@rho[u3][c]+rho[u3][c]@rho[u2][b])) for a,b,c in itertools.product(range(8),repeat=3))
    rhs_a=2*N*Cd/den*s+1j/(N**2-1)*(Phi*dl(u1,u2)*n(u1,u3)-Phi*dl(u1,u3)*n(u1,u2))
    lhs_b=sum(C[a,b,c]*ev((rho[u1][a]@rho[u2][b]+rho[u2][b]@rho[u1][a])@rho[u3][c]) for a,b,c in itertools.product(range(8),repeat=3))
    rhs_b=2*N*Cd/den*s+1j/(N**2-1)*(Phi*dl(u2,u3)*n(u1,u2)-Phi*dl(u1,u3)*n(u1,u2))
    e=max(abs(lhs_o-rhs_o),abs(lhs_a-rhs_a),abs(lhs_b-rhs_b)); worst=max(worst,e)
    print(u1+u2+u3, f'{lhs_o:.4f} {rhs_o:.4f} | {lhs_a:.4f} {rhs_a:.4f} | {lhs_b:.4f} {rhs_b:.4f}')
print('worst',worst)
