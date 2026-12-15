import sys; sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks/explicit_avg')
import numpy as np, ev, direct
from ev import f,d,N,E2,E3,ein
# --- user's unaveraged operators, transcribed
def F2(U): return direct.F2(U)
def OA_user(U,site):
    D=U["w'"]-U["x'"]
    main=ein('ap,abr->pbr',D,F2(U))  # {rho^p(x'),rho^b(y)} rho^r(x)
    E=E3(site("x'"),site('y'),site('x'))+E3(site('y'),site("x'"),site('x')).transpose(1,0,2)
    v=ein('pbr,pbr',main,E)
    if site("x'")==site('y'):
        C=1j*ein('ach,hg,cb,abr->gr',f,U["x'"],U["x'"]-U['z'],F2(U))
        v+=ein('gr,gr',C,E2(site("x'"),site('x')))
    return v
def OB_user(L):
    def g(U,site):
        L_=L(U)
        main=ein('kja,kp,aq,jr->pqr',f,L_,U['w']-U['y'],U['z']-U['x'])
        E=E3(site("x'"),site('y'),site('x'))+E3(site("x'"),site('x'),site('y')).transpose(0,2,1)
        v=ein('pqr,pqr',main,E)
        if site('y')==site('x'):
            C=1j*(ein('kja,kp,deg,ad,je->pg',f,L_,f,U['w'],U['x'])-ein('kja,kp,dbg,ad,jb->pg',f,L_,f,U['x'],U['z']))
            v+=ein('pg,pg',C,E2(site("x'"),site('x')))
        return v
    return g
tests=[('OA',OA_user,'OAavg.tex'),('OBy',OB_user(lambda U:U["y'"]-U["x'"]),'OByavg.tex'),('OBz',OB_user(lambda U:U['z']-U["x'"]),'OBzavg.tex')]
for key,user,texf in tests:
    pts,tg=direct.target(key)
    fn=ev.compile_expr(open(texf).read())
    wo=wa=sc=0
    for sd in (0,1,2):
        for smap,Ud,env in ev.placements(pts,sd):
            ref=tg(Ud,env['site']); sc=max(sc,abs(ref))
            wo=max(wo,abs(user(Ud,env['site'])-ref)); wa=max(wa,abs(fn(env)-ref))
    print(f'{key}: |ref|max={sc:.3f}  operator form diff={wo:.2e}  averaged form diff={wa:.2e}')
