import numpy as np, itertools
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1
l[1][0,1]=-1j;l[1][1,0]=1j
l[2][0,0]=1;l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1
l[4][0,2]=-1j;l[4][2,0]=1j
l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j;l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/np.sqrt(3)
t=l/2; N=3; NA=8
f=np.zeros((8,8,8)); d=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((t[a]@t[b]-t[b]@t[a])@t[c]))
    d[a,b,c]=np.real(2*np.trace((t[a]@t[b]+t[b]@t[a])@t[c]))
T=-1j*f   # (T^e)_{bc}=-i f^{ebc}
D=d.copy()
def randV(rng):
    H=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); H=H+H.conj().T
    w,v=np.linalg.eigh(H); return v@np.diag(np.exp(1j*w))@v.conj().T
def adj(V): return np.real(np.einsum('aij,jk,bkl,li->ab',t,V,t,V.conj().T))*2
