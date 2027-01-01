"""(1) Hankel tables; (2) sum rule: for the q-independent amplitude R1, int d^2q of the sum of squares = int d^2G |R1|^2 F_2(g-G);
(3) no scattering: R12(G=g)+R34=0 at L=0; (4) collinear limit q||g against C_g."""
from obsgluon import *; from multiprocessing import Pool; import time
e=Evol(3.,dY=.05); D=quad_at(e,2.); O=e.at(2.)
K=2.+0j; 
def sr(a):
    sd,gg,dl=a; n=2**14; u=qmc.Sobol(13,seed=sd).random_base2(14).T; z=np.full(n,.3); xi=np.full(n,.25); g=np.full(n,gg+0j); el=0;inn=0
    for j in range(0,n,256):
        s=slice(j,j+256); inn+=inelastic(z[s],xi[s],K,g[s],D,dl,0.,u[:9,s],"1","c").sum()
        p=np.where(u[9,s]<.5,sph(u[10,s],u[11,s],D.Q)-g[s],sph(u[10,s],u[11,s],D.Q)); den=.5*ph(p+g[s],D.Q)+.5*ph(p,D.Q)
        A=Gint(amp12(z[s],xi[s],K,p-K,dl,'1'),[0*p,-xi[s]/.7*K+0*p,-p],lambda G:D.F(ab2(p[:,None]+G)),1e2); el+=(D.F(ab2(p+g[s]))*ab2(A).sum(0)/den).sum()
    return el/n, inn/n/(1/(4*np.pi**2*.3)/(4*np.pi**2*.25)/.45*CF)
if __name__=='__main__':
    for l in(.1,1.,3.,10.,30.): print('(1) l=%g F: %.5e  old table %.5e   w*l^4 %.4f'%(l,D.F(np.array(l*l)),O.F(np.array(l*l)),D.w(np.array(l*l))*l**4))
    l=np.exp(np.linspace(-9,7,4001)); 
    for v in(1.,2.,.3,.01): H=D.nu(v); print('    int F_%g = %.5f'%(v,np.trapezoid(2*np.pi*l*l*H(l*l),np.log(l))))
    print('    int w(1-J0(r l)) vs Gamma(r=1): %.5f %.5f;  min w l^4 %.3g'%(np.trapezoid(2*np.pi*l*l*D.w(l*l)*(1-j0(l)),np.log(l)),np.interp(0.,D.L,D.G),(D.w(l*l)*l**4).min()),' Q=%.3f'%D.Q)
    z,xi=.3,.25; k=1.2+.3j; g=np.array([-.7+1.1j]); a=R12(z,xi,k,-k-g,g); b=R34(z,xi,k,-k-g,g); print('(3) %.0e'%max(abs(a[m]+b[m])[0]/abs(b[m])[0] for m in a))
    k=5+0j; g=np.array([-3.+1.5j]); X=xi/(1-z); K0=CF/(2*np.pi**2)*(1+(1-X)**2)/X/(1-z)*sLOv(z,k,g/X,D.F); pre=1/(4*np.pi**2*z)/(4*np.pi**2*xi)/(1-z-xi)*CF
    for d in(1e-1,1e-3):
        q=(1-X)/X*g[0]+d/X*np.exp(2j*np.pi*(np.arange(16)+.5)/16); B=R34(z,xi,k,q,g[0]); print('(4) kappa=%.0e: |R34|^2 F/C_g = %.5f'%(d,np.mean(pre*sum(ab2(B[m]) for m in B)*D.F(ab2(k+q+g[0])))*d*d/K0[0]))
    w=1-xi; f=np.array([-.5+.2j]); 
    for d in(1e-1,1e-3):          # splitting singularity: |R12|^2 -> P(xi)/G^2 x LO(z/(1-xi))
        q=1.5-2.2j; G=d*np.exp(2j*np.pi*(np.arange(16)+.5)/16); A=R12(z,xi,k,q,G); print('(5) G=%.0e: |R12|^2 F/C_DPS = %.5f'%(d,np.mean(pre*sum(ab2(A[m]) for m in A)*D.F(ab2(k+q)))*d*d/(CF/(2*np.pi**2)*(1+w*w)/xi/w*sLO(z/w,k,q,D.F))))
    with Pool(4) as P:
        for gg in(2.,5.):
            for dl in(.3,):
                t=time.time(); r=np.array(P.map(sr,[(s,gg,dl) for s in range(16)])); G0=np.array([0j,-.25/.7*K,gg+0j]); F_=D.F2; R=amp12(np.array([.3]),np.array([.25]),K,np.array([0j]),dl,'1')
                # right-hand side by fine polar quadrature
                tot=0; Ln=np.log(3e3/1e-3); tt,wt=comp(np.linspace(0,1,13),10); rr=1e-3*np.exp(Ln*tt); th=np.exp(2j*np.pi*(np.arange(64)+.5)/64)
                for i in range(3):
                    G=G0[i]+rr[:,None]*th; dd=[1/(ab2(G-c)**2+1e-300) for c in G0]; a=R(G.ravel()[None,:]); tot+=np.sum(sum(ab2(a[m]) for m in a).reshape(G.shape)*F_(ab2(gg-G))*dd[i]/sum(dd)*(wt*rr*rr*Ln)[:,None])*2*np.pi/64
                m=r.mean(0); print('(2) g=%g del=%g: elastic %.4e + inelastic %.4e = %.4e +- %.0e   exact %.4e  (%.0fs)'%(gg,dl,*m,m.sum(),r.sum(1).std(ddof=1)/4,tot,time.time()-t))
