"""dsigma/(dy_gamma dy_h d^2k d^2p_h)/S_perp for the observed-quark channel (q and qbar initiated), eq. (finalq)."""
from nlo import *; from pdfs import Set
AEM=1/137.036; FL=[(2,4/9),(1,1/9),(3,1/9),(4,4/9),(-2,4/9),(-1,1/9),(-3,1/9),(-4,4/9)]
PDF=Set('CT18NLO'); FF=Set('NNFF10_PIsum_nlo')
def Qs2(xA,c=.5*208**(1/3)): return c*(3.04e-4/xA)**.288      # Golec-Biernat--Wusthoff, scaled for lead
def lxi(a,b,n):  # nodes in [a,b] clustered at both ends (t^2(3-2t)), measure dxi
    t,w=seg(0,1,n); return a+(b-a)*t*t*(3-2*t),(b-a)*6*t*(1-t)*w
def sigma(kt,pt,dphi,yg,yh,rs,mu,dip=GBW,xf=1.,nz=12,nx=10,Q2=None,nr=8,nt=32,order=1):
    k=complex(kt); ph=pt*np.exp(1j*dphi); xg=kt*np.exp(yg)/rs; als=PDF.alphas(mu); mu2=mu*mu
    xA=(kt*np.exp(-yg)+pt*np.exp(-yh))/rs; D=dip(Q2 or Qs2(xA)); zm=max(pt*np.exp(yh)/rs/(1-xg),.01); xmin=1e-5; out=dict(LO=0.,V=0.,R=0.,C=0.,BK=0.)
    if zm>=1: return out
    zz,wz=lxi(zm,1.,nz)
    for zh,wh in zip(zz,wz):
        q=ph/zh; x0=xg+pt*np.exp(yh)/rs/zh; z=xg/x0; y=1-z
        if x0>=.999: continue
        W=lambda x: sum(e*PDF.xf(f,x,mu)*FF.xf(f,zh,mu)/zh for f,e in FL)*AEM*wh/zh**2     # sets store z D(z)
        lo=sLO(z,k,q,D.F); w0=W(x0)*z*y; out['LO']+=w0*lo
        if not order: continue
        v0=V2(z,xmin,k,q,D,nr,nt)+Vlog(z,xmin,k,q,D,mu2); r0=real(z,xmin,k,q,D,mu2,nr,nt)[0]; out['BK']+=als*w0*(v0+r0)
        v=V1(z,k,q,D,mu2,xf)
        # virtual: d ln xi below xs, pieces above
        xs=min(.1*y,.5*xf); br=sorted({xs,y,1.}|({xf} if xs<xf<1 else set()))
        L,w=comp(np.linspace(np.log(xmin),np.log(xs),4),5); pts=[(np.exp(a),b) for a,b in zip(L,w)]
        for a,b in zip(br[:-1],br[1:]): X_,w_=lxi(a,b,nx); pts+=[(p,c/p) for p,c in zip(X_,w_)]
        for p,c in pts:
            t=V2(z,p,k,q,D,nr,nt)
            if p<xf: t+=Vlog(z,p,k,q,D,mu2)-v0
            v+=c*t
        out['V']+=als*w0*v
        # real
        xm=1-x0; xs=min(.1*xm,.5*xf); br=sorted({xs,xm}|({xf} if xs<xf<xm else set())); pts=[]
        L,w=comp(np.linspace(np.log(xmin),np.log(xs),4),5); pts=[(np.exp(a),b) for a,b in zip(L,w)]
        for a,b in zip(br[:-1],br[1:]): X_,w_=lxi(a,b,nx); pts+=[(p,c/p) for p,c in zip(X_,w_)]
        for p,c in pts:
            x=x0/(1-p); zz_=xg/x; wt=W(min(x,.9999999))*zz_*(1-p-zz_)/(1-p); r,cst=real(zz_,p,k,q,D,mu2,nr,nt)
            out['R']+=als*c*(wt*r-(w0*r0 if p<xf else 0)); out['C']+=als*c*wt*cst
        if xf>xm: out['R']-=als*w0*r0*np.log(xf/max(xm,1e-12))
    return out
if __name__=='__main__':
    import time
    for a in (dict(),dict(nz=18,nx=16,nr=12,nt=64)):
        for dp in(np.pi,2.2,1.2):
            t=time.time(); o=sigma(5,4,dp,4,4,8800,6.4,**a); print('%.1f'%dp,{k:'%.4g'%v for k,v in o.items()},'K=%.4f'%((o['LO']+o['V']+o['R']+o['C'])/o['LO']),'%.1fs'%(time.time()-t))
