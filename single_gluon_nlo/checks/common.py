import numpy as np
from itertools import permutations
rng=np.random.default_rng(7)
def su3_f():
    l=np.zeros((8,3,3),complex)
    l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
    l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1
    l[6][1,2]=-1j; l[6][2,1]=1j; l[7]=np.diag([1,1,-2])/np.sqrt(3)
    t=l/2
    f=np.real(np.einsum('aij,bjk,cki->abc',t,t,t)-np.einsum('bij,ajk,cki->abc',t,t,t))
    # tr([ta,tb]tc)= i f/2
    f=np.real(-2j*(np.einsum('aij,bjk,cki->abc',t,t,t)-np.einsum('bij,ajk,cki->abc',t,t,t)))
    return t,f
t,f=su3_f(); Nc=3
def expm(A):
    w,v=np.linalg.eig(A); return (v*np.exp(w))@np.linalg.inv(v)
def randS(s=1.0):
    th=s*rng.normal(size=8); V=expm(1j*np.einsum('a,aij->ij',th,t))
    # V t^a V^+ = S^{ab} t^b  (row = incoming colour)
    return V, np.real(2*np.einsum('ij,ajk,kl,bli->ab',V,t,V.conj().T,t))
def T(P,xi):
    d=np.eye(2)          # T[m,n,l]
    return np.einsum('m,nl->mnl',P,d)-np.einsum('n,ml->mnl',P,d)/xi-np.einsum('l,mn->mnl',P,d)/(1-xi)
K=lambda r: r/np.dot(r,r)
