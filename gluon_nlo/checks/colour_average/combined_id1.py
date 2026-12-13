exec(open('combined_opcheck.py').read())
# Identity 1: C1 + 2 C2 = [U(w')-U(x')]{rho(x'),rho(y)} B2 + i delta_{x'y} f^{ac'h}U^{hg}(x')[U^{c'b}(x')-U^{c'b}(z)] rho^g(x') B2
for coinc in (False,True):
    sites={"x'":'s1','y':'s1' if coinc else 's2','x':'s3'}
    rho,D=charges(None,sites)
    U=Ws(["x'","w'","w","x","y","z"], same=[("x'","y")] if coinc else None)
    rxp,ry,rx=rho["x'"],rho['y'],rho['x']
    # B2^{ab} operator: f^{cbd}U^{ac}(w) rho^d(x) - f^{acd}U^{cb}(z)U^{de}(x) rho^e(x)
    B2=ein('cbd,ac,dij->abij',f,U['w'],rx)-ein('acd,cb,de,eij->abij',f,U['z'],U['x'],rx)
    anti=lambda A,B: ein('pij,qjk->pqik',A,B)+ein('qij,pjk->pqik',B,A)
    # C1 first bracket: U^{ac'}(w'){rho^{c'}(x'),rho^b(y)} - U^{c'b}(z)U^{ad'}(x')U^{c'e'}(y){rho^{d'}(x'),rho^{e'}(y)}
    AB=anti(rxp,ry)                       # [p,q] = {rho^p(x'),rho^q(y)}
    F1=ein('ap,pbij->abij',U["w'"],AB)-ein('cb,ap,cq,pqij->abij',U['z'],U["x'"],U['y'],AB)
    # C2 first bracket: U^{c'd'}(y)U^{ab'}(x')U^{c'b}(z) rho^{d'}(y)rho^{b'}(x') - U^{ab'}(x') rho^b(y) rho^{b'}(x')
    YX=ein('qij,pjk->pqik',ry,rxp)        # [p,q] = rho^q(y) rho^p(x')
    F2=ein('cq,ap,cb,pqij->abij',U['y'],U["x'"],U['z'],YX)-ein('ap,pbij->abij',U["x'"],YX)
    lhs=ein('abij,abjk->ik',F1+2*F2,B2)
    R1=ein('ap,pbij->abij',U["w'"]-U["x'"],AB)
    cont=0
    if coinc:
        cont=1j*ein('ach,hg,cb,gij->abij',f,U["x'"],U["x'"]-U['z'],rxp)
    rhs=ein('abij,abjk->ik',R1+cont,B2)
    check(f'II.I(1a)+2 III.II, coincident x\'=y: {coinc}',lhs,rhs)
