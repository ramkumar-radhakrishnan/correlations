exec(open('combined_opcheck.py').read())
# units of 1/8pi^4: III.III (coef 1) + III.V (coef 2) + III.VI (coef 2)
for coinc in (False,True):
    sites={"x'":'s1','y':'s2','x':'s2' if coinc else 's3'}
    rho,D=charges(None,sites)
    U=Ws(["x'","y'","w","x","y","z"], same=[("y","x")] if coinc else None)
    rxp,ry,rx=rho["x'"],rho['y'],rho['x']
    L=U["y'"]-U["x'"]
    P=ein('kja,kp,pIJ->jaIJ',f,L,rxp)            # f^{c'd'a} L^{c'e'} rho^{e'}(x')  -> [d',a]
    anti=ein('cIJ,bJK->cbIK',ry,rx)+ein('bIJ,cJK->cbIK',rx,ry)   # {rho^c(y),rho^b(x)}
    YX=ein('cIJ,bJK->cbIK',ry,rx); XY=ein('bIJ,cJK->cbIK',rx,ry)  # rho^c(y)rho^b(x), rho^b(x)rho^c(y)
    # III.III: P^{d'a} U^{d'b}(z)[U^{ac}(w){rho^c(y),rho^b(x)} - U^{cb}(z)U^{ad}(y)U^{ce}(x){rho^d(y),rho^e(x)}]
    III3=ein('jaIJ,jb,ac,cbJK->IK',P,U['z'],U['w'],anti)-ein('jaIJ,jb,cb,ad,ce,deJK->IK',P,U['z'],U['z'],U['y'],U['x'],anti)
    # III.V: f^{c'ca}L rho(x') U^{ce}(x)[U^{ad}(y)-U^{ad}(w)] rho^e(x) rho^d(y)    (c -> d')
    III5=ein('jaIJ,je,ad,deJK->IK',P,U['x'],U['y']-U['w'],XY)
    # III.VI: P^{d'a}U^{d'b}(z) U^{ad}(y) rho^d(y)[U^{cb}(z)U^{ce}(x) rho^e(x) - rho^b(x)]
    III6=ein('jaIJ,jb,ad,cb,ce,deJK->IK',P,U['z'],U['y'],U['z'],U['x'],YX)-ein('jaIJ,jb,ad,dbJK->IK',P,U['z'],U['y'],YX)
    lhs=III3+2*III5+2*III6
    rhs=ein('jaIJ,ac,jb,cbJK->IK',P,U['w']-U['y'],U['z']-U['x'],anti)
    if coinc:   # [U^{d'e}(x)U^{ad}(w) - U^{ad}(y)U^{d'b}(z)] [rho^d(y),rho^{e/b}(x)] = i f^{d e g} rho^g(x)
        rx_=rx
        rhs=rhs+1j*(ein('jaIJ,je,ad,deg,gJK->IK',P,U['x'],U['w'],f,rx_)-ein('jaIJ,ad,jb,dbg,gJK->IK',P,U['y'],U['z'],f,rx_))
    check(f'III.III+2III.V+2III.VI, coincident y=x: {coinc}',lhs,rhs)
