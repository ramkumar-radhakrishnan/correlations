import numpy as np
rng=np.random.default_rng(2); d=np.eye(2)
def residue(xi,k,p,branch):
    # coefficient of i g^2 f rho/k+ * 1/(p^2 - xi k^2) in Eq. (3.90)
    q=p-xi*k; r=k-p
    br=np.array([[q[i]*r[j]-q[j]*r[i]/xi-d[i,j]*(q@r)/(1-xi) for j in range(2)] for i in range(2)])
    w = 1/(r@r) if branch==1 else xi/(q@q)
    R = -np.sqrt(xi)*(1+xi)/(1-xi)**2*d + 2*np.sqrt(xi)/(1-xi)*br*w + 2*np.outer(k,p)/(np.sqrt(xi)*(k@k))
    return R
for xi,branch in [(2.5,1),(1.7,1),(0.3,2),(0.6,2)]:
    k=rng.normal(size=2); th=rng.random()*2*np.pi
    p=np.sqrt(xi*(k@k))*np.array([np.cos(th),np.sin(th)])
    R=residue(xi,k,p,branch)
    print(xi, np.round(R.ravel(),4), ' trace', round(np.trace(R),4))
