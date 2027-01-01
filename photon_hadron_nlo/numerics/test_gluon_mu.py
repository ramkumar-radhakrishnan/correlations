"""End-to-end test of prefactors, flavour sum and Jacobians: with PDFs, FFs and alpha_s frozen, the change of the gluon channel with the factorisation
scale must be -alpha_s/(2 pi) ln(mu2^2/mu1^2) times the LO cross-section of scan.py with x q(x) -> int dX P_qg(X) (x/X) g(x/X)  (no isolation cone)."""
import gluon, scan; from gluon import *
from multiprocessing import Pool
M0=6.4; e=Evol(3.,dY=.05)
class One:
    def at(s,Y): return e.at(1.5)
class Frozen:
    def __init__(s,o): s.o=o
    def xf(s,f,x,mu): return s.o.xf(f,x,M0)
    def alphas(s,mu): return s.o.alphas(M0)
class Conv(Frozen):
    def xf(s,f,x,mu):
        x=np.atleast_1d(x); X,w=comp(np.linspace(0,1,7),10); return np.array([np.sum((1-v)*w*Pqg(v+(1-v)*X)*s.o.xf(21,np.minimum(v/(v+(1-v)*X),.9999999),M0)) for v in x]).reshape(x.shape)[0 if x.size==1 else ...]
def g(a): dp,mu,sd=a; gluon.PDF=Frozen(PDF0); gluon.FF=Frozen(FF0); return gluon.point((5,4,dp,4,4,8800,mu,5.,0.,One(),17,sd))[0]
PDF0,FF0=gluon.PDF,gluon.FF
if __name__=='__main__':
    with Pool(4) as p:
        for dp in(np.pi,2.4,1.2):
            a=np.array(p.map(g,[(dp,mu,s) for mu in(6.,18.) for s in range(8)])).reshape(2,8); d=a[1]-a[0]
            scan.PDF=Conv(PDF0); scan.FF=Frozen(FF0); k=5+0j; ph=4*np.exp(1j*dp); lo=0; zz,wz=lxi(.05,1.,64)
            for zh,wh in zip(zz,wz):
                q=ph/zh; xg_=5*np.exp(4)/8800; x0=xg_+4*np.exp(4)/8800/zh; z=xg_/x0
                if x0<.9995: lo+=sum(c*scan.PDF.xf(f,x0,M0)*FF0.xf(f,zh,M0)/zh for f,c in FL)*AEM*wh/zh**2*z*(1-z)*sLO(z,k,q,One().at(0).F)
            pred=-PDF0.alphas(M0)/(2*np.pi)*np.log(9.)*lo; print('dphi=%.2f  change %.4e +- %.0e   predicted %.4e   ratio %.4f +- %.4f'%(dp,d.mean(),d.std(ddof=1)/8**.5,pred,d.mean()/pred,d.std(ddof=1)/8**.5/abs(pred)))
