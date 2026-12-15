import numpy as np, itertools
N=3
# Gell-Mann/2
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j; l[6][2,1]=1j; l[7]=np.diag([1,1,-2])/np.sqrt(3)
t=l/2
f=np.zeros((8,8,8)); d=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((t[a]@t[b]-t[b]@t[a])@t[c]))
    d[a,b,c]=np.real(2*np.trace((t[a]@t[b]+t[b]@t[a])@t[c]))
eps=np.zeros((3,3,3))
for p in itertools.permutations(range(3)):
    eps[p]=np.linalg.det(np.eye(3)[list(p)])
psi=eps.reshape(-1)/np.sqrt(6)
I=np.eye(3)
def op(a,i):
    m=[I,I,I]; m[i]=t[a]; return np.kron(np.kron(m[0],m[1]),m[2])
T=np.zeros((8,8,8),complex)
for a,b,c in itertools.product(range(8),repeat=3):
    T[a,b,c]=psi@op(a,0)@op(b,1)@op(c,2)@psi
print('baryon: f.T =',np.einsum('abc,abc',f,T).real,' d.T =',np.einsum('abc,abc',d,T).real)
# qqbar g singlet: quark, antiquark, gluon at three sites; state (t^a)_{ij}/norm
ta=np.zeros((8,3,3,8),complex)
for a in range(8): ta[a]=0
# state |i, jbar, a> with amplitude t^a_{ij}
amp=np.einsum('aij->ija',t); amp=amp/np.linalg.norm(amp)
# generators: quark t^a, antiquark -t^a^T, gluon adjoint (T^a)_{bc}=-i f^{abc}
Tq=t; Ta=np.array([-t[a].T for a in range(8)]); Tg=np.array([-1j*f[a] for a in range(8)])
def apply(state,M,slot):
    return np.moveaxis(np.tensordot(M,state,axes=([1],[slot])),0,slot)
T2=np.zeros((8,8,8),complex)
for a,b,c in itertools.product(range(8),repeat=3):
    s=apply(amp,Tg[c],2); s=apply(s,Ta[b],1); s=apply(s,Tq[a],0)
    T2[a,b,c]=np.vdot(amp,s)
print('q qbar g: f.T =',np.einsum('abc,abc',f,T2).real,' imag',np.einsum('abc,abc',f,T2).imag,' d.T =',np.einsum('abc,abc',d,T2).real)
for a in range(3):
    s=apply(amp,Tq[a],0)+apply(amp,Ta[a],1)+apply(amp,Tg[a],2)
    print('singlet check',a,np.linalg.norm(s))
# alternative amplitude transpose
amp2=np.einsum('aji->ija',t); amp2/=np.linalg.norm(amp2)
for a in range(2):
    s=apply(amp2,Tq[a],0)+apply(amp2,Ta[a],1)+apply(amp2,Tg[a],2)
    print('singlet check amp2',a,np.linalg.norm(s))
T3=np.zeros((8,8,8),complex)
for a,b,c in itertools.product(range(8),repeat=3):
    s=apply(amp2,Tg[c],2); s=apply(s,Ta[b],1); s=apply(s,Tq[a],0)
    T3[a,b,c]=np.vdot(amp2,s)
print('amp2 f.T=',np.einsum('abc,abc',f,T3),' d.T=',np.einsum('abc,abc',d,T3))
