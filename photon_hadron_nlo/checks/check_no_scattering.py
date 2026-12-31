"""LO normalisation vs eq. (48) of arXiv:1101.0715, and vanishing of the sum over shock-wave positions without scattering."""
import warnings; warnings.filterwarnings('ignore')
from lcpt import *
rng=np.random.default_rng(1); m=dict(LO=0,real=0,EAG=0,GEA=0,EGA=0,PAIR=0)
for z in(.3,.6):
    k,q=rng.normal(size=(2,2)); l=k+q; P=k-z*l
    s=.5*sum(abs(sum(LO(z,k,q,h,p)))**2 for h in(1,-1) for p in(1,-1))/(1-z)*4*np.pi/(2*z*(2*np.pi)**3)
    m['LO']=max(m['LO'],abs(s/((1+(1-z)**2)/z/(2*np.pi**2)*z*z*(l@l)/((k@k)*(P@P)))-1))
    lam,g_=rng.normal(size=(2,2)); d=1e-7
    for hk in(1,-1):
        for hg in(1,-1): r=list(REAL(z,.2,k,-k-g_,g_,ZERO,ZERO,1,hk,hg).values()); m['real']=max(m['real'],abs(sum(r))/max(map(abs,r)))
        for xi in(.15,.8):
            for n,kw in(('EAG',dict(Pin=d)),('GEA',dict(Pshift=d)),('EGA',dict(Pshift=d)),('PAIR',dict(Pshift=d))):
                r=[v for a,v in VIRT(z,xi,k,-k,lam,1,hk,**kw).items() if a.startswith(n)]
                if r: m[n]=max(m[n],abs(sum(r))/max(map(abs,r)))
print({a:'%.0e'%v for a,v in m.items()},'(degenerate self-energy states regulated by 1e-7)')
