"""one-loop vertex: d-dimensional numerical integration vs the closed form (|P|^2=mu^2=1); timelike = spacelike + i pi c"""
import warnings; warnings.filterwarnings('ignore')
from vertex import *
from scipy.special import spence
from multiprocessing import Pool
def closed(z,hk,tl,al):
    y=1-z; c=.5*(-4*np.log(al)-3+2*np.log(y))
    return c*np.log(z*y)+np.log(al)**2-.5*np.log(y)**2-spence(1-z)+np.pi**2/3-3.5-(z/2 if hk==1 else 0)+1j*np.pi*c*tl
def job(a): z,hk,tl,al,n=a; return f(z,hk,tl,al,n=n)[1]
if __name__=='__main__':
    J=[(z,h,t,al,30) for z in(.2,.5,.8) for h in(1,-1) for t in(0,1) for al in(1e-5,)]
    with Pool() as p: R=p.map(job,J)
    for a,r in zip(J,R): print(a[:4],np.round(r,5),np.round(closed(*a[:4]),5),'diff %.1e'%abs(r-closed(*a[:4])))
