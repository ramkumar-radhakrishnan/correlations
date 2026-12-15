"""Colour checks for the comparison with the literature.
1. Charge correlators of a quark, a q-qbar singlet and a q-qbar-g singlet.
2. The target operator of the three-charge terms is C-odd and starts at
   third order in the target field (three-gluon exchange)."""
import numpy as np
rng=np.random.default_rng(1)
N=3
# Gell-Mann / 2
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j; l[6][2,1]=1j; l[7]=np.diag([1,1,-2])/np.sqrt(3)
t=l/2
f=np.zeros((8,8,8)); d=np.zeros((8,8,8))
for a in range(8):
  for b in range(8):
    c=t[a]@t[b]-t[b]@t[a]; ac=t[a]@t[b]+t[b]@t[a]
    for e in range(8):
      f[a,b,e]=np.real(-2j*np.trace(c@t[e])); d[a,b,e]=np.real(2*np.trace(ac@t[e]))
T=np.array([-1j*f[a] for a in range(8)])   # adjoint generators (T^a)_{bc}=-i f^{abc}
CF=(N*N-1)/(2*N)
# 1. charge correlators --------------------------------------------------
# quark: rho^a = t^a, average over colour = tr/N
print('quark <rho^a rho^a> =',np.real(sum(np.trace(t[a]@t[a]) for a in range(8))/N),' C_F =',CF)
# q-qbar singlet |s> = delta_ij/sqrt(N); antiquark generator -t^{aT}
s=np.eye(N).reshape(N*N)/np.sqrt(N)
Q1=[np.kron(t[a],np.eye(N)) for a in range(8)]; Q2=[np.kron(np.eye(N),-t[a].T) for a in range(8)]
ev=lambda A,B: np.real(s.conj()@(sum(A[a]@B[a] for a in range(8)))@s)
print('dipole: <Q0.Q0>=%.4f <Q1.Q1>=%.4f <Q0.Q1>=%.4f (C_F=%.4f)'%(ev(Q1,Q1),ev(Q2,Q2),ev(Q1,Q2),CF))
# q-qbar-g singlet: state psi_{i j e} = (t^e)_{ij} normalised
psi=np.array([t[e] for e in range(8)]).transpose(1,2,0).reshape(N*N*8); psi/=np.linalg.norm(psi)
Qq=[np.kron(np.kron(t[a],np.eye(N)),np.eye(8)) for a in range(8)]
Qb=[np.kron(np.kron(np.eye(N),-t[a].T),np.eye(8)) for a in range(8)]
Qg=[np.kron(np.kron(np.eye(N),np.eye(N)),T[a]) for a in range(8)]
e3=lambda A,B: np.real(psi.conj()@(sum(A[a]@B[a] for a in range(8)))@psi)
tot=[Qq[a]+Qb[a]+Qg[a] for a in range(8)]
print('qqbar-g: total charge^2 = %.2e (singlet)'%e3(tot,tot))
print('  <Qq^2>=%.4f <Qg^2>=%.4f <Qqb^2>=%.4f <Qq.Qg>=%.4f <Qqb.Qg>=%.4f <Qq.Qqb>=%.4f'%(
      e3(Qq,Qq),e3(Qg,Qg),e3(Qb,Qb),e3(Qq,Qg),e3(Qb,Qg),e3(Qq,Qb)))
print('  expected: C_F, N_c, C_F, -N_c/2, -N_c/2, 1/(2N_c) =',CF,N,CF,-N/2,-N/2,1/(2*N))
# 2. C-oddness of the target operator ----------------------------------
def V_of(alpha):  # fundamental Wilson line exp(i alpha^a t^a)
    w,v=np.linalg.eigh(np.einsum('a,aij->ij',alpha,t)); return v@np.diag(np.exp(1j*w))@v.conj().T
def adj(V): return np.real(np.array([[2*np.trace(t[a]@V@t[b]@V.conj().T) for b in range(8)] for a in range(8)]))
def O(Vx,Vy,Vxp):
    Ux,Uy,Uxp=adj(Vx),adj(Vy),adj(Vxp)
    A=Ux.T@Uy; B=Uxp.T@Ux
    return np.einsum('hmn,hst,ns,tm->',f,d,A,B)
for trial in range(3):
    al=[rng.normal(size=8)*1.5 for _ in range(3)]
    Vs=[V_of(a) for a in al]
    print('O[V] = %+.6f   O[V*] = %+.6f'%(O(*Vs),O(*[v.conj() for v in Vs])))
print('scaling with target field strength lambda (alpha -> lambda alpha):')
al=[rng.normal(size=8) for _ in range(3)]
for lam in [0.2,0.1,0.05,0.025]:
    print('  lambda=%.3f  O=%.3e  O/lambda^3=%.5f'%(lam,O(*[V_of(lam*a) for a in al]),O(*[V_of(lam*a) for a in al])/lam**3))
# lowest order: three-gluon exchange in the d-coupling
def O3(a):
    # expand U = 1 + i a.T - (a.T)^2/2 - i (a.T)^3/6 ; keep terms cubic in fields
    import itertools
    def U(alpha,order):
        X=np.einsum('a,abc->bc',alpha,T); out=[np.eye(8)]
        for n in range(1,4): out.append(out[-1]@(1j*X)/n)
        return out
    Ux,Uy,Uxp=U(a[0],3),U(a[1],3),U(a[2],3)
    Ud=lambda L: [m.conj().T for m in L]
    tot=0
    for i,j,k,m in itertools.product(range(4),repeat=4):
        if i+j+k+m==3:
            A=Ud(Ux)[i]@Uy[j]; B=Ud(Uxp)[k]@Ux[m]
            tot+=np.einsum('hmn,hst,ns,tm->',f,d,A,B)
    return np.real(tot)
print('  cubic term from the expansion: %.5f'%O3(al))
