"""xi->0 limit of virtual+real for the running-coupling dipoles used in production, against the LO BK kernel acting on the same dipole."""
from bkevol import *; from nlo import *
class B: pass
e=Evol(8.,dY=.05); k=5+0j; z=.4
for Y in(0.,2.,4.,6.,8.):
    i=int(round(Y/.05)); D=e.at(Y); b=B(); b.S=lambda r,i=i:e.S(r,i); b.F=D.F; b.Q=D.Q
    for l in(.7,2.,5.,10.):
        q=-k+l*np.exp(.7j); x=1e-7; r=(V2(z,x,k,q,D,12,64)+Vlog(z,x,k,q,D,20.)+real(z,x,k,q,D,20.,12,64)[0])/sLO(z,k,q,D.F); print('Y=%g l=%4.1f  kernel %.4f  V+R %.4f'%(Y,l,bk(b,l),r))
