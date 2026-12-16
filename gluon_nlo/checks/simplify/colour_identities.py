import numpy as np
rng=np.random.default_rng(3)
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j; l[1][1,0]=1j; l[2][0,0]=1; l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j; l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1; l[6][1,2]=-1j; l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/np.sqrt(3); t=l/2
f=np.real(np.einsum('aij,bjk,cki->abc',t,t,t)-np.einsum('bij,ajk,cki->abc',t,t,t))*(-2j).imag*0
f=-2j*(np.einsum('aij,bjk,cki->abc',t,t,t)-np.einsum('bij,ajk,cki->abc',t,t,t)); f=f.real
def su3():
    A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); H=(A+A.conj().T)/2
    w,v=np.linalg.eigh(H); return v@np.diag(np.exp(1j*w))@v.conj().T
def adj(V): return 2*np.einsum('aij,jk,bkl,li->ab',t,V,t,V.conj().T).real
U={k:adj(su3()) for k in ['w',"w'",'z','x',"x'","y'"]}
e=np.einsum
# 1. N identity: coefficient tensor N^{ab}_d (rho^d(x))
def N_orig(x,w): return e('cbd,ac->abd',f,U[w])-e('acd,cb,de->abe',f,U['z'],U[x])
def N_new(x,w): return e('ahg,hb,gd->abd',f,U[w],U[w])-e('ahg,hb,gd->abd',f,U['z'],U[x])
print('N identity', abs(N_orig('x','w')-N_new('x','w')).max())
# 2. II.1 quadratic operator: coefficient of rho^{d'}(x') rho^{d}(x)
O=(e("cbp,qbd,ac,aq->pd",f,f,U["w'"],U['w'])*0)
O = e("qbp,cbd,aq,ac->pd",f,f,U["w'"],U['w']) \
  - e("qbp,acd,aq,cb,de->pe",f,f,U["w'"],U['z'],U['x']) \
  - e("aqp,cbd,ac,qb,pr->rd",f,f,U['w'],U['z'],U["x'"]) \
  + 3*e("dr,de->re",U["x'"],U['x'])
O2=e('abp,abd->pd',N_new("x'","w'"),N_new('x','w'))
print('II.1 quadratic = N(x\',w\')N(x,w):', abs(O-O2).max())
# 3. f^{c'd'a}U^{c'e'}(z)U^{d'b}(z) = f^{e'bh}U^{ah}(z)
print('III.3b z identity', abs(e('cda,ce,db->eba',f,U['z'],U['z'])-e('ebh,ah->eba',f,U['z'])).max())
# 4. III.3b bracket: f^{c'd'a}U^{d'b}(z)[U(y')-U(x')]^{c'e'} = f^{agh}U^{hb}(z)[U(y')-U(x')]^{ge}
D=U["y'"]-U["x'"]
print('III.3b bracket', abs(e('cda,db,ce->abe',f,U['z'],D)-e('agh,hb,ge->abe',f,U['z'],D)).max())
