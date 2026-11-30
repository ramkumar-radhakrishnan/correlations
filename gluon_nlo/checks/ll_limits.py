"""Check the leading-log limits of B2 and B3 used in the rho^3 analysis (momentum space, from the PDF formulas).
B2 f-part (verified form, coeff_B2.py::user) for p+ << k+:
   ig^2 f rho(-k-p)/sqrt(k+p+) * [ -1/2 k^i p^j/(k^2 p^2) + (k+p)^i p^j/((k+p)^2 p^2) ]
B3 (xi-form, Eq. B3coeffM) for xi = p+/k+ >> 1 and << 1 (two-rho + triple-gluon parts)."""
import numpy as np, importlib.util, sys
spec=importlib.util.spec_from_file_location('b2','coeff_B2.py'); b2=importlib.util.module_from_spec(spec)
sys.argv=['x']; 
src=open('coeff_B2.py').read().split('for t in range')[0]; exec(src, b2.__dict__)
rng=np.random.default_rng(11); d=np.eye(2)
k,p=rng.normal(size=(2,2)); kp=1.0
for pp in [1e-3,1e-5]:
    u=b2.user(kp,k,pp,p)   # [i,j], strip i g^2 f rho(-k-p)
    lim=np.array([[(-0.5*k[i]*p[j]/(k@k*p@p)+(k+p)[i]*p[j]/((k+p)@(k+p)*p@p))/np.sqrt(kp*pp) for j in range(2)] for i in range(2)])
    print("B2 p+/k+=%g  ratio:"%pp, np.round(u/lim,4).ravel())
# B3: f-part pieces (strip i g^2 f rho(k-p)), and the commutator part of the two-rho term
def T(xi,i,j,l,m): return d[i,l]*d[j,m]-d[j,l]*d[i,m]/xi-d[i,j]*d[l,m]/(1-xi)
def B3f(xi):  # triple-gluon + commutator part (coefficient of i g^2 f rho^c(k-p)), times sqrt(xi) k+ to compare
    out=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            s=0
            for l in range(2):
                for m in range(2):
                    reg=1/((k-p)@(k-p)) if xi>1 else xi/((p-xi*k)@(p-xi*k))
                    s+=2*np.sqrt(xi)/(1-xi)*(k-p)[m]*(p-xi*k)[l]/(p@p-xi*k@k)*T(xi,i,j,l,m)*reg
            R=(p@p+xi*k@k)/(p@p-xi*k@k)
            s+= k[i]*p[j]/(k@k*p@p)*R/np.sqrt(xi)     # from -g^2/(k+ sqrt xi)[... - i f rho R]
            out[i,j]=s*np.sqrt(xi)                     # k+=1
    return out
for xi in [1e4,1e6]:
    lim=np.array([[ -2*k[i]*(k-p)[j]/(k@k*(k-p)@(k-p)) - k[i]*p[j]/(k@k*p@p) for j in range(2)] for i in range(2)])
    print("B3 xi=%g ratio:"%xi, np.round(B3f(xi)/lim,4).ravel())
for xi in [1e-4,1e-6]:
    lim=np.array([[ k[i]*p[j]/(k@k*p@p) for j in range(2)] for i in range(2)])
    print("B3 xi=%g ratio:"%xi, np.round(B3f(xi)/lim,4).ravel())
