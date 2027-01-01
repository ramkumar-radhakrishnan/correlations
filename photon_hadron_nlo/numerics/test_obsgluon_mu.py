"""As test_gluon_mu.py, for D_{h/g}: with frozen PDFs, FFs, alpha_s the change with the factorisation scale of C_g must be -alpha_s/(2 pi) ln(mu2^2/mu1^2) x LO with
D_{h/q}(z_h) -> int dX/X P_gq(X) D_{h/g}(z_h/X), P_gq = C_F (1+(1-X)^2)/X, LO computed with the code of the quark channel."""
import obsgluon as o; from obsgluon import *
M0=6.4; e=Evol(3.,dY=.05); D=quad_at(e,1.5); P0,F0=o.PDF,o.FF; kt,pt,rs=5,4,8800
n=2**20; U=qmc.Sobol(2,seed=1).random(n).T
for dp in(np.pi,2.4,1.2):
    k=kt+0j; phh=pt*np.exp(1j*dp); xga=kt*np.exp(4)/rs; zm=pt*np.exp(4)/rs/(1-xga); t=U[0]; zh=zm+(1-zm)*t*t*(3-2*t); wz=(1-zm)*6*t*(1-t); g=phh/zh; xg=pt*np.exp(4)/rs/zh; x0=xga+xg; t=U[1]; ee=(1-x0)*t*t*(3-2*t); we=(1-x0)*6*t*(1-t)
    x=x0/(1-ee); z=xga/x; xi=xg/x; X=xi/(1-z); K=CF/(2*np.pi**2)*(1+(1-X)**2)/X/(1-z)*sLOv(z,k,g/X,D.F)/X**2; W=wz/zh**2*we/(1-ee)*z*xi*sum(c*P0.xf(f,np.minimum(x,.9999999),M0) for f,c in FL)*F0.xf(21,zh,M0)/zh
    a=-2*np.pi*np.log(3.)*np.nanmean(W*K); zz,wq=lxi(zm,1.,96); lo=0
    for zq,w_ in zip(zz,wq):
        q=phh/zq; xx=xga+pt*np.exp(4)/rs/zq; z_=xga/xx
        if xx>.9999: continue
        Xs,wX=lxi(zq,1.,60); conv=np.sum(wX/Xs*CF*(1+(1-Xs)**2)/Xs*F0.xf(21,zq/Xs,M0)/(zq/Xs)); lo+=w_/zq**2*z_*(1-z_)*sum(c*P0.xf(f,xx,M0) for f,c in FL)*sLO(z_,k,q,D.F)*conv
    b=-np.log(9.)/(2*np.pi)*lo; print('dphi=%.2f  from C_g %.5e  from LO %.5e  ratio %.5f'%(dp,a,b,a/b))
