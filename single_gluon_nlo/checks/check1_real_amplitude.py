"""Real g g amplitude: colour covariance, S=1 zero, agreement with LM (3.94), soft and hard limits, P_gg."""
from common import *
F=lambda Su,Sv: np.einsum('aBC,Bb,Cc->abc',f,Su,Sv)
def psi(x,z1,z2,xi):
    xb=1-xi; X1=x-z1; X2=x-z2; r=z1-z2; D=xi*X1@X1+xb*X2@X2; d=np.eye(2)
    tt=(0.5*(X2@X2-X1@X1)*d-np.outer(r,X2)/xi-np.outer(X1,r)/xb)/(r@r)+0.5*np.outer(X1,X2)*(1/(xb*X2@X2)-1/(xi*X1@X1))
    return xi*xb*tt/D
def phi(x,z1,z2,xi):
    r=z1-z2; R0=x-xi*z1-(1-xi)*z2
    return -xi*(1-xi)*np.einsum('mnl,m->nl',T(r,xi),R0)/(r@r)/(R0@R0)
def amp(x,z1,z2,xi,S1,S2,S0,Sx):   # in units i g^2/4pi^3, index [a,b,c,n,l]
    X1=x-z1;X2=x-z2
    o=lambda C,M: np.einsum('abc,nl->abcnl',C,M)
    C=-0.5*np.outer(K(X1),K(X2))
    return o(F(S1,S2)-F(Sx,Sx),psi(x,z1,z2,xi))+o(F(S0,S0)-F(Sx,Sx),phi(x,z1,z2,xi))+o(F(S1,Sx)-F(Sx,S2),C)
x,z1,z2=[rng.normal(size=2) for _ in range(3)]; xi=.37
S1,S2,S0,Sx=[randS()[1] for _ in range(4)]
A=amp(x,z1,z2,xi,S1,S2,S0,Sx)
print('1a S=const amplitude max        ',abs(amp(x,z1,z2,xi,Sx,Sx,Sx,Sx)).max())
G=randS()[1]
print('1b left/right covariance        ',abs(amp(x,z1,z2,xi,S1@G,S2@G,S0@G,Sx@G)-np.einsum('abcnl,bB,cC->aBCnl',A,G,G)).max(),
      abs(amp(x,z1,z2,xi,G@S1,G@S2,G@S0,G@Sx)-np.einsum('ab,bcdnl->acdnl',G,A)).max())
print('1c Bose symmetry                ',abs(A-np.einsum('abcnl->acbln',amp(x,z2,z1,1-xi,S2,S1,S0,Sx))).max())
# LM (3.94), one-rho wave function: gluon l at z (xi), gluon j at z' ; factor 2 for symmetric counting, sqrt(xi xib) -> xi xib in rapidity norm
X=x-z1;Xp=x-z2;Z=z1-z2;xb=1-xi;d=np.eye(2)
X_=X@X;Xp_=Xp@Xp;Z_=Z@Z
Zl=z1-z2
for sgn in (1,-1):
    Zv=sgn*Zl
    LM=-(d*(X_-Xp_)/(2*Z_)+np.outer(Zv,Xp)/(xi*Z_)+np.outer(X,Zv)/(xb*Z_)+np.outer(X,Xp)/(2*xi*X_)-np.outer(X,Xp)/(2*xb*Xp_))*xi*xb/(xb*Xp_+xi*X_)
    print('1d vs LM (3.94), Z=%+d(z-z\')      '%sgn,abs(LM-psi(x,z1,z2,xi)).max())
# soft second gluon: eikonal emission from charge at x and from gluon 1
def eik(x,z1,z2,S1,S2,Sx):
    o=lambda C,k: np.einsum('abc,n,l->abcnl',C,K(x-z1),k)
    return o(F(S1,S1)-F(S1,S2),K(z1-z2))+0.5*o(F(S1,S2)-F(Sx,Sx)-F(S1,Sx)+F(Sx,S2),K(x-z2))
for e in (1e-2,1e-4,1e-6):
    print('1e soft-2 limit, xibar=%.0e    '%e,abs(amp(x,z1,z2,1-e,S1,S2,S1,Sx)-eik(x,z1,z2,S1,S2,Sx)).max(),
          ' hard-2 (xi->0)', abs(amp(x,z1,z2,e,S1,S2,S2,Sx)-np.einsum('abcnl->acbln',eik(x,z2,z1,S2,S1,Sx))).max())
P=rng.normal(size=2);Q=rng.normal(size=2);u=xi*xb
TT=np.einsum('mnl,Mnl->mM',T(P,xi),T(P,xi))
print('1f P_gg: sum T T/2 / [P^2 (1-u)^2/u^2] =',np.trace(TT)/2/(P@P*(1-u)**2/u**2))
TQ=np.einsum('mnl,Mnl->mM',T(P,xi),T(Q,xi))
th=2*np.outer(P,Q)-2/u*(np.outer(P,Q)-np.outer(Q,P))+np.eye(2)*(P@Q)*(1/xi**2+1/xb**2)
print('1g off-forward tensor identity   ',abs(TQ-th).max())
