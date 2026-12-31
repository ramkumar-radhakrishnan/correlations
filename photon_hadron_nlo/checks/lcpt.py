"""Numerical light-cone perturbation theory for q(p) -> q + photon (+ gluon), massless quarks, in a shock wave.
p^+=1, p_perp=0, a^pm=a^0 pm a^3, minus momenta k^-=k_perp^2/k^+.
Rules (relative to elastic scattering): vertices ubar eps* u; 1/k^+ per internal line; state denominators
  1/(P^-_in - sum k^-) before the shock wave and 1/(P^-_out - sum k^-) after it; plus instantaneous gamma^+/(2k^+)."""
import numpy as np
I=1j; s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-I],[I,0]]); s3=np.diag([1,-1]).astype(complex); Z=np.zeros((2,2)); E=np.eye(2)
g0=np.block([[E,Z],[Z,-E]]).astype(complex); g=[np.block([[Z,s],[-s,Z]]) for s in (s1,s2,s3)]
gp,gm=g0+g[2],g0-g[2]; al=[g0@x for x in g]
chi={1:np.array([1,0,1,0])/2**.5,-1:np.array([0,1,0,-1])/2**.5}
def u(p,k,h): return (p*np.eye(4)+al[0]*k[0]+al[1]*k[1])@chi[h]/p**.5
bar=lambda s:s.conj()@g0
def sl(ap,am,a): return .5*(gp*am+gm*ap)-g[0]*a[0]-g[1]*a[1]
on=lambda p,k:sl(p,k@k/p,k)                         # on-shell slash
pol=lambda h:np.array([1,h*I])/2**.5*(-h)           # e_perp for helicity h
def eps(e,k,x): return .5*gp*(2*(e[0]*k[0]+e[1]*k[1])/x)-g[0]*e[0]-g[1]*e[1]
mi=lambda x,k:k@k/x
def prop(x,k,D): return on(x,k)/(x*D)+gp/(2*x)      # propagating + instantaneous
v2=lambda *a:np.array(a,float)

def LO(z,k,q,hq,hg):
    """returns (psi_b, psi_v): coefficients of V(b) [photon before] and V(v) [photon after]; l=k+q."""
    e=pol(hg).conj(); y=1-z
    b=bar(u(y,-k,hq))@eps(e,k,z)@u(1.,v2(0,0),hq)/(0-mi(z,k)-mi(y,-k))
    l=k+q; a=bar(u(y,q,hq))@eps(e,k,z)@u(1.,l,hq)/(mi(z,k)+mi(y,q)-l@l)
    return b,a

def REAL(z,x,k,q,g_,l1,l2,hq,hk,hg):
    """q->q gamma(z,k) g(x,g_). l1,l2: kicks of quark and gluon when both cross the shock wave (l1+l2=total);
    returns dict of coefficients:
      UVt_1: shock last, both emissions before (incl. instantaneous);  UVt_2: gluon before, photon after;
      tV_1 : photon before, gluon after;                               tV_2 : both after (incl. instantaneous)."""
    ek,eg=pol(hk).conj(),pol(hg).conj(); y=1-z-x; L=k+q+g_; zero=v2(0,0); O=u(1.,zero,hq); r={}
    G=g_-l2; Q=q-l1                                   # before the kick; Q+G+k=0
    D3=0-mi(z,k)-mi(x,G)-mi(y,Q); Ek,Eg=eps(ek,k,z),eps(eg,G,x)
    r['UVt_1']=bar(u(y,Q,hq))@(Ek@prop(1-x,-G,0-mi(x,G)-mi(1-x,-G))@Eg+Eg@prop(1-z,-k,0-mi(z,k)-mi(1-z,-k))@Ek)@O/D3
    Pm=mi(z,k)+mi(x,g_)+mi(y,q); Eg2=eps(eg,g_,x)
    # gluon before, photon after: quark after shock = k+q with fraction 1-x
    a=bar(u(1-x,-G,hq))@Eg@O/(0-mi(x,G)-mi(1-x,-G)); qa=k+q
    r['UVt_2']=(bar(u(y,q,hq))@Ek@u(1-x,qa,hq))/(1-x)*a/(Pm-mi(x,g_)-mi(1-x,qa))
    a=bar(u(1-z,-k,hq))@Ek@O/(0-mi(z,k)-mi(1-z,-k)); qa=g_+q
    r['tV_1']=(bar(u(y,q,hq))@Eg2@u(1-z,qa,hq))/(1-z)*a/(Pm-mi(z,k)-mi(1-z,qa))
    r['tV_2']=bar(u(y,q,hq))@(Ek@prop(1-x,k+q,Pm-mi(x,g_)-mi(1-x,k+q))@Eg2+Eg2@prop(1-z,g_+q,Pm-mi(z,k)-mi(1-z,g_+q))@Ek)@u(1.,L,hq)/(Pm-L@L)
    return r

# ------------------------------------------------------------------ one-loop amplitudes (external self-energies handled apart)
ZERO=v2(0,0)
def _dots(k,x):          # the two physical gluon polarisations: list of (eps*, eps) slashes
    return [(eps(e,k,x),eps(e,k,x)) for e in np.eye(2)]
def VIRT(z,xi,k,q,lam,hq,hk,kq=ZERO,kg=ZERO,ka=ZERO,Pin=0.,Pshift=0.):
    """Coefficients (integrand d^2lam dxi, without g^2, 1/(2 xi (2pi)^3) etc.) of the one-loop amplitude at fixed loop
    momentum.  Names: <line order>_<shock position>, line orders  EAG: gluon loop on the incoming quark,
    EGA: vertex correction, GEA: loop on the outgoing quark; shock position n = number of vertices before the shock wave.
    'PAIR' = EGA with an antiquark (1-z<xi<1), time order emission, pair creation, annihilation into the photon.
    lam = gluon momentum BEFORE the shock wave if it is emitted before it, else after emission.
    kq, kg, ka = kicks of quark(s) (final-line quark), gluon, antiquark; the total kick l=k+q is imposed on the quark
    that is left over."""
    l=k+q; ek=pol(hk).conj(); Ek=eps(ek,k,z); y=1-z; U0=u(1.,ZERO,hq); Ul=u(1.,l,hq); fb=bar(u(y,q,hq)); r={}
    Pout=mi(z,k)+mi(y,q)+Pshift; bb=bar(u(y,-k,hq))
    def line(ops,out,in_):
        t=in_
        for o in ops: t=o@t
        return out@t
    # ---------- EAG  (xi<1)
    if xi<1:
        w=1-xi
        for Ea,Ee in _dots(lam,xi):
            # n=3: all before, state after absorption degenerate with the incoming one (Pin regulates)
            Dqg=Pin-mi(xi,lam)-mi(w,-lam)
            add(r,'EAG_3',bb@Ek@prop(1.,ZERO,Pin)@Ea@prop(w,-lam,Dqg)@Ee@U0/(Pin-mi(z,k)-mi(y,-k)))
            # n=2: shock between absorption and photon
            add(r,'EAG_2',(fb@Ek@u(1.,l,hq))*(bar(u(1.,ZERO,hq))@Ea@prop(w,-lam,Dqg)@Ee@U0)/Pin/(Pout-l@l))
            # n=1: quark and gluon cross the shock wave
            g2=lam+kg; Q2=l-g2; Ea2=eps_like(Ee,lam,g2,xi)
            a=[bar(u(w,-lam,h))@Ee@U0 for h in(1,-1)]
            add(r,'EAG_1',sum((fb@Ek@prop(1.,l,Pout-l@l)@Ea2@u(w,Q2,h))*a[i] for i,h in enumerate((1,-1)))/w/Dqg/(Pout-mi(xi,g2)-mi(w,Q2)))
            # n=0
            lm=lam+xi*l; Ea3=eps_like(Ee,lam,lm,xi); Q=l-lm
            add(r,'EAG_0',fb@Ek@prop(1.,l,Pout-l@l)@Ea3@prop(w,Q,Pout-mi(xi,lm)-mi(w,Q))@Ea3@Ul/(Pout-l@l))
    # ---------- GEA  (xi<1-z)
    if xi<y:
        w=y-xi
        for Ea,Ee in _dots(lam,xi):
            Db=Pin-mi(z,k)-mi(y,-k); D3=Pin-mi(z,k)-mi(xi,lam)-mi(w,-k-lam)
            add(r,'GEA_3',bb@Ea@prop(w,-k-lam,D3)@Ee@prop(y,-k,Db)@Ek@U0/Db)
            g2=lam+kg; Q2=q-g2; Ea2=eps_like(Ee,lam,g2,xi)
            a=[bar(u(w,-k-lam,h))@Ee@prop(y,-k,Db)@Ek@U0 for h in(1,-1)]
            add(r,'GEA_2',sum((fb@Ea2@u(w,Q2,h))*a[i] for i,h in enumerate((1,-1)))/w/D3/(Pout-mi(z,k)-mi(xi,g2)-mi(w,Q2)))
            lm=lam+xi/y*(q+k); Ea3=eps_like(Ee,lam,lm,xi); Q=q-lm; D3p=Pout-mi(z,k)-mi(xi,lm)-mi(w,Q); Dd=Pout-mi(z,k)-mi(y,q)
            if Dd!=0:
                add(r,'GEA_1',(fb@Ea3@prop(w,Q,D3p)@Ea3@u(y,q,hq))/y/Dd*(bb@Ek@U0)/Db)
                add(r,'GEA_0',fb@Ea3@prop(w,Q,D3p)@Ea3@prop(y,q,Dd)@Ek@Ul/(Pout-l@l))
    # ---------- EGA  (xi<1-z)
    if xi<y:
        w1,w2=1-xi,1-z-xi
        for Ea,Ee in _dots(lam,xi):
            D1=Pin-mi(xi,lam)-mi(w1,-lam); D2=Pin-mi(z,k)-mi(xi,lam)-mi(w2,-k-lam)
            add(r,'EGA_3',bb@Ea@prop(w2,-k-lam,D2)@Ek@prop(w1,-lam,D1)@Ee@U0/(Pin-mi(z,k)-mi(y,-k)))
            g2=lam+kg; Ea2=eps_like(Ee,lam,g2,xi); Q2=q-g2
            a=[bar(u(w2,-k-lam,h))@Ek@prop(w1,-lam,D1)@Ee@U0 for h in(1,-1)]
            add(r,'EGA_2',sum((fb@Ea2@u(w2,Q2,h))*a[i] for i,h in enumerate((1,-1)))/w2/D2/(Pout-mi(z,k)-mi(xi,g2)-mi(w2,Q2)))
            a=[bar(u(w1,-lam,h))@Ee@U0 for h in(1,-1)]; q1=l-g2; D2p=Pout-mi(z,k)-mi(xi,g2)-mi(w2,Q2)
            add(r,'EGA_1',sum((fb@Ea2@prop(w2,Q2,D2p)@Ek@u(w1,q1,h))*a[i] for i,h in enumerate((1,-1)))/w1/D1/(Pout-mi(xi,g2)-mi(w1,q1)))
            lm=lam+xi*l; Ea3=eps_like(Ee,lam,lm,xi)
            add(r,'EGA_0',fb@Ea3@prop(w2,q-lm,Pout-mi(z,k)-mi(xi,lm)-mi(w2,q-lm))@Ek@prop(w1,l-lm,Pout-mi(xi,lm)-mi(w1,l-lm))@Ea3@Ul/(Pout-l@l))
    # ---------- PAIR (1-z<xi<1): time order e(gluon), a(g->q qbar), annihilation q qbar->photon
    if y<xi<1:
        w1=1-xi; ab=xi-y                                  # antiquark fraction ab; line momentum fraction -ab
        for Ea,Ee in _dots(lam,xi):
            # shock last (n=3) : states qg, q qf qbar ; final photon annihilation before shock
            Dg=Pin-mi(xi,lam)-mi(w1,-lam); qb=lam+k      # qf=-k, qbar=lam+k
            Dp=Pin-mi(w1,-lam)-mi(y,-k)-mi(ab,qb); D0=Pin-mi(z,k)-mi(y,-k)
            add(r,'PAIR_3',pairchain(bb,Ea,Ek,Ee,U0,w1,-lam,ab,qb,xi,Dg,Dp)/D0)
            # n=0 : all after
            lm=lam+xi*l; Ea3=eps_like(Ee,lam,lm,xi); qb=lm-q
            Dg=Pout-mi(xi,lm)-mi(w1,l-lm); Dp=Pout-mi(w1,l-lm)-mi(y,q)-mi(ab,qb)
            add(r,'PAIR_0',pairchain(fb,Ea3,Ek,Ea3,Ul,w1,l-lm,ab,qb,xi,Dg,Dp)/(Pout-l@l))
            # n=1 : q and g cross; pair creation and annihilation after
            Dg0=Pin-mi(xi,lam)-mi(w1,-lam); g2=lam+kg; q1=l-g2; Ea2=eps_like(Ee,lam,g2,xi); qb=g2-q
            Dg=Pout-mi(xi,g2)-mi(w1,q1); Dp=Pout-mi(w1,q1)-mi(y,q)-mi(ab,qb)
            add(r,'PAIR_1',sum((fb@Ea2@(line_anti(ab,qb,Dp))@Ek@u(w1,q1,h))*(bar(u(w1,-lam,h))@Ee@U0) for h in(1,-1))/w1/Dg0/Dg)
            # n=2 : q, qf, qbar cross; annihilation after.  loop momentum lam of the gluon, and qf before the kick: q-kq
            qf=q-kq; qb0=lam-qf; Dpb=Pin-mi(w1,-lam)-mi(y,qf)-mi(ab,qb0); qb=qb0+ka; q1=k-qb
            Dpa=Pout-mi(w1,q1)-mi(y,q)-mi(ab,qb)
            A=bar(u(y,qf,hq))@Ea; B=Ee@U0
            tot=0
            for h in(1,-1):
                tot+=(A@w_(ab,qb0,h))*(wbar(ab,qb,h)@Ek@u(w1,q1,hq))*(bar(u(w1,-lam,hq))@B)
            add(r,'PAIR_2',-tot/(ab*w1)/Dg0/Dpb/Dpa)
        # instantaneous gluon (once, not per polarisation): emission and pair creation at the same time
        for name,(out,inn,q1,qfm,P0,Dl) in dict(
              PAIR_3=(bb,U0,-lam,-k,Pin,Pin-mi(z,k)-mi(y,-k)),
              PAIR_0=(fb,Ul,l-(lam+xi*l),q,Pout,Pout-l@l)).items():
            tot_in=ZERO if name=='PAIR_3' else l
            qbm=tot_in-q1-qfm; Dp=P0-mi(w1,q1)-mi(y,qfm)-mi(ab,qbm)
            add(r,name,INSTG*out@gp@line_anti(ab,qbm,Dp)@Ek@on(w1,q1)@gp@inn/w1/xi/Dl if name=='PAIR_3' else
                       INSTG*out@gp@line_anti(ab,qbm,Dp)@Ek@on(w1,q1)@gp@inn/w1/xi/Dl)
        qf=q-kq; qb0=lam-qf; Dpb=Pin-mi(w1,-lam)-mi(y,qf)-mi(ab,qb0); qb=qb0+ka; q1=k-qb; Dpa=Pout-mi(w1,q1)-mi(y,q)-mi(ab,qb)
        tot=0
        for h in(1,-1): tot+=(bar(u(y,qf,hq))@gp@w_(ab,qb0,h))*(wbar(ab,qb,h)@Ek@u(w1,q1,hq))*(bar(u(w1,-lam,hq))@gp@U0)
        add(r,'PAIR_2',-INSTG*tot/(ab*w1)/xi/Dpb/Dpa)
    return r
INSTG=1.
def add(r,n,v): r[n]=r.get(n,0)+v
def eps_like(Ee,k_old,k_new,x):      # same e_perp, polarisation slash for the new gluon momentum
    e=np.array([-(Ee@g[0]+g[0]@Ee)[0,0]/(-2),-(Ee@g[1]+g[1]@Ee)[0,0]/(-2)])
    return eps(e,k_new,x)
def w_(p,k,h): return (p*np.eye(4)+al[0]*k[0]+al[1]*k[1])@chi[h]/p**.5   # massless antiquark spinor (v)
def wbar(p,k,h): return bar(w_(p,k,h))
def line_anti(ab,qb,D):              # fermion line carrying an antiquark (ab,qb): -sum v vbar/(ab D) + inst
    return -on(ab,qb)/(ab*D)-gp/(2*ab)
def pairchain(out,Ea,Ek,Ee,inn,w1,q1,ab,qb,xi,Dg,Dp):
    return out@Ea@line_anti(ab,qb,Dp)@Ek@on(w1,q1)@Ee@inn/w1/Dg

# ------------------------------------------------------------------ external legs and mass-subtracted self-energies
def SE(y,par,xi,lam,D):
    """gluon loop on a quark leg (y,par): Ea@prop@Ee summed over polarisations, gluon (xi,lam); D = leg off-shellness."""
    w=y-xi; E_=mi(xi,lam)+mi(w,par-lam)-mi(y,par)
    return sum(Ea@prop(w,par-lam,D-E_)@Ee for Ea,Ee in _dots(lam,xi))
def ZHALF(y,par,xi,lam,hq=1):
    """-1/2 of the probability integrand of quark(y)->quark+gluon: external-leg factor multiplying the LO amplitude."""
    w=y-xi; E_=mi(xi,lam)+mi(w,par-lam)-mi(y,par)
    V=sum(bar(u(y,par,hq))@Ea@on(w,par-lam)@Ee@u(y,par,hq) for Ea,Ee in _dots(lam,xi))/w
    return -.5*V/y/E_**2
def VFULL(z,xi,k,q,kap,hq,hk,kg=ZERO,kq=ZERO,ka=ZERO):
    """one-loop integrand grouped by colour operator; kap = gluon momentum relative to its emitter for the loops that do
    not cross the shock wave.  Vb: C_F V(b);  Vv: C_F V(v);  XEAG,XGEA,XEGA2,XEGA1: gluon crosses; XPAIR1, XPAIR2."""
    y=1-z; l=k+q; b,a=LO(z,k,q,hq,hk); ek=pol(hk).conj(); Ek=eps(ek,k,z); U0=u(1.,ZERO,hq); Ul=u(1.,l,hq)
    bb=bar(u(y,-k,hq)); fb=bar(u(y,q,hq)); Db=-mi(z,k)-mi(y,-k); Dl=mi(z,k)+mi(y,q)-l@l; o={}
    r=VIRT(z,xi,k,q,kap,hq,hk,kg=kg,kq=kq,ka=ka,Pin=1e-300,Pshift=0.)
    o['Vb']=r.get('EGA_3',0)+r.get('PAIR_3',0); o['Vv']=r.get('EGA_0',0)+r.get('PAIR_0',0)
    if xi<1:
        Zp=ZHALF(1.,ZERO,xi,kap); o['Vb']+=Zp*b; o['Vv']+=Zp*a; lm=kap+xi*l
        o['Vv']+=fb@Ek@prop(1.,l,Dl)@(SE(1.,l,xi,lm,Dl)-SE(1.,l,xi,lm,0.))@Ul/Dl
        o['XEAG']=r['EAG_1']
    if xi<y:
        lb=kap-xi/y*k; o['Vb']+=ZHALF(y,-k,xi,lb)*b; o['Vv']+=ZHALF(y,-k,xi,lb)*a
        o['Vb']+=bb@(SE(y,-k,xi,lb,Db)-SE(y,-k,xi,lb,0.))@prop(y,-k,Db)@Ek@U0/Db
        o['XGEA']=r['GEA_2']; o['XEGA2']=r['EGA_2']; o['XEGA1']=r['EGA_1']
    else: o['XP1']=r.get('PAIR_1',0); o['XP2']=r.get('PAIR_2',0)
    return o
