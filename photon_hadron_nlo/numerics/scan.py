"""Unsubtracted form of the rapidity integral: LO with the dipole at X0=0.01 plus int_{xi>xA/X0} dxi/xi K(xi) with the dipole at x=xA/xi.
Returned per S_perp: LO (dipole at xA), NLO, and the pieces."""
import sys
from hadron import *; from bkevol import Evol,X0
def point(a):
    kt,pt,dphi,yg,yh,rs,mu,ev,mode,g=a; nz,nx,nr,nt=g; als=.1 if mode=='fix' else PDF.alphas(mu); mu2=mu*mu; k=complex(kt); ph=pt*np.exp(1j*dphi); xg=kt*np.exp(yg)/rs
    zm=pt*np.exp(yh)/rs/(1-xg); o=dict(LO=0.,LO0=0.,V=0.,R=0.,BK=0.); zz,wz=lxi(max(zm,.01),1.,nz)
    for zh,wh in zip(zz,wz):
        q=ph/zh; x0=xg+pt*np.exp(yh)/rs/zh; z=xg/x0; y=1-z
        if x0>=.9999: continue
        xA=(kt*np.exp(-yg)+abs(q)*np.exp(-yh))/rs; xmin=min(xA/X0,1.); D=lambda xi: ev.at(np.log(X0*xi/xA))
        W=lambda x: sum(e*PDF.xf(f,x,mu)*FF.xf(f,zh,mu)/zh for f,e in FL)*AEM*wh/zh**2; w0=W(x0)*z*y; DA=D(1.)
        o['LO']+=w0*sLO(z,k,q,DA.F); o['LO0']+=w0*sLO(z,k,q,D(xmin).F); o['V']+=als*w0*V1(z,k,q,DA,mu2,1.)
        def grid(top,brk):
            s=max(min(.1*top,.1*y),xmin); P=[]
            if s>xmin*1.0001: L,w=comp(np.linspace(np.log(xmin),np.log(s),3),6); P=[(np.exp(a),b) for a,b in zip(L,w)]
            br=[s]+[b for b in brk if s<b<top]+[top]
            for a,b in zip(br[:-1],br[1:]): X_,w_=lxi(a,b,nx); P+=[(p,c/p) for p,c in zip(X_,w_)]
            return P
        for p,c in grid(1.,[y]): d=D(p); o['V']+=als*w0*c*(V2(z,p,k,q,d,nr,nt)+Vlog(z,p,k,q,d,mu2))
        for p,c in (grid(1-x0,[]) if 1-x0>xmin else []):
            x=x0/(1-p); u=xg/x; r=real(u,p,k,q,D(p),mu2,nr,nt); o['R']+=als*c*W(min(x,.9999999))*u*(1-p-u)/(1-p)*sum(r)
        if mode=='fix':
            L,w=comp(np.linspace(np.log(xmin),0,3),6)
            for a,b in zip(L,w): p=1e-6; d=D(np.exp(a)); o['BK']+=als*w0*b*(V2(z,p,k,q,d,12,nt)+Vlog(z,p,k,q,d,mu2)+real(z,p,k,q,d,mu2,12,nt)[0])
    o['NLO']=o['LO0']+o['V']+o['R']; o['K']=o['NLO']/o['LO']; return o
G0=(24,10,10,48)   # nodes: z_h, xi (per segment), radial (per segment), angle
if __name__=='__main__':       # usage: scan.py {dphi|pt|rap|closure}; writes JSON next to this file
    import json; from multiprocessing import Pool
    w=sys.argv[1]; J=[]; lab=[]
    def add(l,*a,ev=None,mode='rc',g=G0): lab.append(l); J.append(a+(ev,mode,g))
    if w=='closure':
        for dY in(.05,):
            e=Evol(8.,dY=dY,fix=.1)
            for dp in(np.pi,2.4): add([dY,dp],5,4,dp,4,4,8800,6.4,ev=e,mode='fix',g=(16,8,10,48))
    else: e=Evol(9.,dY=.05)
    if w=='dphi':
        for dp in np.linspace(.8,np.pi,12):
            for m in(.5,1,2): add([float(dp),m],5,4,dp,4,4,8800,m*41**.5,ev=e)
    if w=='pt':
        for kt in(3,4,6,8,11,15):
            for dp in(np.pi,2.4):
                for m in(.5,1,2): add([kt,float(dp),m],kt,.8*kt,dp,4,4,8800,m*kt*1.64**.5,ev=e,g=(24 if kt<8 else 48,8,10,48))   # narrow peak in z_h at large kt
    if w=='rap':                    # x = f xA/xi, f=1/2,1,2 : ambiguity of the target rapidity; implemented as a shift of the evolution
        class Sh:
            def __init__(s,e,f): s.e=e; s.f=f
            def at(s,Y): return s.e.at(Y-np.log(s.f))
        for dp in(np.pi,2.4,1.5):
            for f in(.5,1,2): add([float(dp),f],5,4,dp,4,4,8800,41**.5,ev=Sh(e,f))
    with Pool(4) as p: R=p.map(point,J,chunksize=1)
    json.dump([dict(label=l,**{k:float(v) for k,v in o.items()}) for l,o in zip(lab,R)],open('out_%s.json'%w,'w'),indent=0)
    for l,o in zip(lab,R): print(l,'LO %.4g NLO %.4g K %.3f  LO0 %.3g V %.3g R %.3g'%tuple(o[x] for x in('LO','NLO','K','LO0','V','R')),'| LO-LO0 %.4g BK %.4g'%(o['LO']-o['LO0'],o['BK']) if w=='closure' else '')
