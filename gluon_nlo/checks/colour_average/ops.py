import numpy as np, itertools
from su3 import *
PTS=["x","x'","w","w'","y","y'","z"]
def randU(seed):
    rng=np.random.default_rng(seed); return {p:adj(randV(rng)) for p in PTS}
E=np.eye(8)
ein=np.einsum
# ---------- direct colour tensors, transcribed from finite_section.tex (charge order = slots)
def A(U): return U["x'"]-U["w'"]
def F2(U):  # [f^{cbd}U^{ac}(w) delta^{dr} - f^{acd}U^{cb}(z)U^{dr}(x)] as tensor (a,b,r)
    return ein('cbr,ac->abr',f,U['w'])-ein('acd,cb,dr->abr',f,U['z'],U['x'])
direct={}
# I.II cubic: rho(x'){rho(x),rho(y)}
direct['I2']=lambda U: ein('ap,hqr,ah->pqr',A(U),f,U['w'])-ein('ap,abc,bq,cr->pqr',A(U),f,U['x'],U['y'])
# I.III ordered x',x,y
direct['I3z']=lambda U: ein('abd,ap,dq,br->pqr',f,A(U),U['x'],U['z']-U['y'])
direct['I3w']=lambda U: ein('abd,ap,dq,br->pqr',f,A(U),U['x'],U['w']-U['y'])
# I.V cubic rho(x'){rho(y),rho(y')}: f^{adc}U^{db}(x)U^{ce}(z){rho^e(y),rho^b(y')} - f^{abc}U^{cd}(y)U^{be}(y'){rho^d(y),rho^e(y')}
direct['I5']=lambda U: ein('ap,adc,dr,cq->pqr',A(U),f,U['x'],U['z'])-ein('ap,abc,cq,br->pqr',A(U),f,U['y'],U["y'"])
# II.I 1a: {rho(x'),rho(y)}rho(x)
def F1a(U): return ein('ap,bq->abpq',U["w'"],E)-ein('ap,cb,cq->abpq',U["x'"],U['z'],U['y'])
direct['II1a']=lambda U: ein('abpq,abr->pqr',F1a(U),F2(U))
# II.I 1b: rho(x){rho(x'),rho(y)} ; G1^{abr}=f^{c'br}U^{ac'}(w') - f^{ac'd'}U^{c'b}(z)U^{d'r}(x); G2^{abpq}=U^{ap}(w)d^{bq}-U^{ap}(x')(U^T(z)U(y))^{bq}
def G1(U): return ein('cbr,ac->abr',f,U["w'"])-ein('acd,cb,dr->abr',f,U['z'],U['x'])
def G2(U): return ein('ap,bq->abpq',U['w'],E)-ein('ap,cb,cq->abpq',U["x'"],U['z'],U['y'])
direct['II1b']=lambda U: ein('abr,abpq->rpq',G1(U),G2(U))
# III.II ordered y,x',x : F1^{ab;q p} = U^{ap}(x')[(U^T(z)U(y))^{bq}-delta^{bq}]
def F1III2(U): return ein('ap,cb,cq->abqp',U["x'"],U['z'],U['y'])-ein('ap,bq->abqp',U["x'"],E)
direct['III2']=lambda U: ein('abqp,abr->qpr',F1III2(U),F2(U))
# III.III cubic rho(x'){rho(y),rho(x)}: f^{c'd'a}U^{d'b}(z)L^{c'p}[U^{ac}(w){rho^c(y),rho^b(x)} - U^{cb}(z)U^{ad}(y)U^{ce}(x){rho^d(y),rho^e(x)}]
def III3(U,L):
    return ein("kja,jr,kp,aq->pqr",f,U['z'],L,U['w'])-ein("kja,jb,kp,cb,aq,cr->pqr",f,U['z'],L,U['z'],U['y'],U['x'])
direct['III3y']=lambda U: III3(U,U["y'"]-U["x'"])
direct['III3z']=lambda U: III3(U,U['z']-U["x'"])
# III.V ordered x',x,y: f^{c'ca} L^{c'p} U^{cq}(x) [U(y)-U(w)]^{ar}
direct['III5y']=lambda U: ein('kca,kp,cq,ar->pqr',f,U["y'"]-U["x'"],U['x'],U['y']-U['w'])
direct['III5z']=lambda U: ein('kca,kp,cq,ar->pqr',f,U['z']-U["x'"],U['x'],U['y']-U['w'])
# III.VI ordered x',y,x: f^{c'd'a}U^{d'b}(z)L^{c'p} U^{aq}(y)[U^{cb}(z)U^{cr}(x)-delta^{br}]
def III6(U,L): return ein('kja,jb,kp,aq,cb,cr->pqr',f,U['z'],L,U['y'],U['z'],U['x'])-ein('kja,jr,kp,aq->pqr',f,U['z'],L,U['y'])
direct['III6y']=lambda U: III6(U,U["y'"]-U["x'"])
direct['III6z']=lambda U: III6(U,U['z']-U["x'"])
# ---------- quadratic operators (matrix C^{pq}, charges in order)
quad={}
quad['I2a']=lambda U: ein('ap,aq->pq',A(U),U['w']-U['x'])
quad['I5b']=lambda U: ein('ap,aq->pq',A(U),N*U['x'])-ein('ap,adc,qbe,db,ce->pq',A(U),f,f,U['x'],U['z'])
quad['I5c']=lambda U: ein('ap,aq->pq',A(U),U['y']-U['x'])
def CII(U):
    return (ein('kbp,cbd,ak,ac->pd',f,f,U["w'"],U['w'])
            -ein('kbp,acd,ak,cb,dr->pr',f,f,U["w'"],U['z'],U['x'])
            -ein('akd,cbe,ac,kb,dp->pe',f,f,U['w'],U['z'],U["x'"])
            +N*ein('dp,dr->pr',U["x'"],U['x']))
quad['II1c']=CII
quad['II4']=lambda U: ein('cp,cr->pr',U['z']-U["x'"],U['z']-U['x'])   # LO-type, z' -> generic label z
def Q14(U,L):  # f^{c'd'a}U^{d'b}(z)L^{c'p}[f^{cbd}U^{ac}(w)delta^{dr} - f^{acd}U^{cb}(z)U^{dr}(x)]
    return ein("kja,jb,kp,cbr,ac->pr",f,U['z'],L,f,U['w'])-ein("kja,jb,kp,acd,cb,dr->pr",f,U['z'],L,f,U['z'],U['x'])
quad['III3by']=lambda U: Q14(U,U["y'"]-U["x'"])
quad['III3bz']=lambda U: Q14(U,U['z']-U["x'"])
