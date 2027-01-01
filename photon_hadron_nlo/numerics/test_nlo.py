import sys,time; sys.path.insert(0,'../checks')
from nlo import *; import check_formulas as cf
rng=np.random.default_rng(1); vec=lambda a:np.array([a.real,a.imag])
z=.4; k=2.1+.4j; q=-1.3+1.1j; D=GBW(2.); eps={1:np.array([1,-1j])/2**.5,-1:np.array([1,1j])/2**.5}
g=.7-.5j; G=.3+.9j; xi=.25; L=k+q+g
R=cf.real(z,xi,vec(k),vec(q),vec(g),vec(L-(g-G)),vec(g-G),1); a=R12(z,xi,k,q,np.array([G])); b=R34(z,xi,k,q,np.array([g]))
print('real amplitudes vs verified:',max(max(abs(a[m,s][0]-eps[m]@(R['UVt_1']+R['UVt_2'])@eps[s]),abs(b[m,s][0]-eps[m]@(R['tV_1']+R['tV_2'])@eps[s])) for m in HEL for s in HEL))
for xi in(1e-4,.05,.25,.55,.63,.8,.95):
    t=time.time(); A=V2(z,xi,k,q,D); dt=time.time()-t; B=V2(z,xi,k,q,D,16,96); print('V2 xi=%g  %.7g  fine %.7g  log %.6g (%.2fs)'%(xi,A,B,Vlog(z,xi,k,q,D,4.),dt))
for xi in(1e-5,1e-3,.05,.25,.5,.59):
    t=time.time(); A=real(z,xi,k,q,D,4.); dt=time.time()-t; B=real(z,xi,k,q,D,4.,16,96); print('R xi=%g %.7g fine %.7g const %.4g (%.2fs)'%(xi,A[0],B[0],A[1],dt))
for D in(GBW(2.),MV(2.)):
    x=1e-6; v=V2(z,x,k,q,D)+Vlog(z,x,k,q,D,4.); r=real(z,x,k,q,D,4.)[0]; print('xi->0: virtual %.6g real %.6g sum/LO %.6f  BK %.6f  F %.5g'%(v,r,(v+r)/sLO(z,k,q,D.F),bk(D,k+q),D.F(abs(k+q)**2)))
