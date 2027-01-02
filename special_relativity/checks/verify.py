"""Independent check of every formula and number quoted in special_relativity_notes.tex.

Run:  python3 verify.py      (needs sympy)
Worked examples use c = 3e8 m/s, as the notes do.
"""
from math import sqrt, exp, acos, asin, atan, degrees, isclose
import sympy as sp

n_ok = n_bad = 0
def check(name, a, b, tol=6e-3):
    """Numbers agree to the precision quoted in the notes."""
    global n_ok, n_bad
    ok = isclose(a, b, rel_tol=tol, abs_tol=1e-30)
    n_ok += ok; n_bad += (not ok)
    print(("ok   " if ok else "FAIL ") + f"{name}: {a:.6g}  vs quoted {b:.6g}")
def zero(name, expr):
    """Symbolic identity: expr simplifies to zero."""
    global n_ok, n_bad
    ok = sp.simplify(sp.expand(expr)) == 0
    n_ok += ok; n_bad += (not ok)
    print(("ok   " if ok else "FAIL ") + name)
def true(name, cond):
    global n_ok, n_bad
    n_ok += bool(cond); n_bad += (not cond)
    print(("ok   " if cond else "FAIL ") + name)

C = 3e8
g = lambda b: 1/sqrt(1-b*b)
Lx = lambda b, x, t: g(b)*(x-b*C*t)
Lt = lambda b, x, t: g(b)*(t-b*x/C)
add = lambda u, v: (u-v)/(1-u*v)          # u' in units of c

print("== Michelson-Morley ==")
l, c, v, lam = sp.symbols('l c v lambda', positive=True)
tpar = l/(c-v)+l/(c+v); tper = 2*l/sp.sqrt(c**2-v**2)
zero("t_par = 2lc/(c^2-v^2)", tpar-2*l*c/(c**2-v**2))
zero("t_par 2nd order", sp.series(tpar, v, 0, 4).removeO()-2*l/c*(1+v**2/c**2))
zero("t_perp 2nd order", sp.series(tper, v, 0, 4).removeO()-2*l/c*(1+v**2/(2*c**2)))

print("== Galilean examples ==")
check("x' (v=1)", 8-1*2, 6); check("|u'|", sqrt(3**2+3**2), 4.24)
check("light x'", 480-0.6*C*2e-6, 120)
check("light |u'|/c", sqrt(0.2**2+0.6**2), 0.632); check("light |u'| m/s", sqrt(.2**2+.6**2)*C, 1.9e8)
L, up = sp.symbols('L up', positive=True); t = sp.symbols('t')
zero("front ball", sp.solve(L/2+v*t-(up+v)*t, t)[0]-L/(2*up))
zero("back ball", sp.solve(L/2-v*t-(up-v)*t, t)[0]-L/(2*up))

print("== Lorentz transformation ==")
G = 1/sp.sqrt(1-v**2/c**2); x, y, z = sp.symbols('x y z', real=True); t = sp.symbols('t', real=True)
Bxx, Btt, Btx = G, G, -G*v/c**2
zero("cond 1", Bxx**2-c**2*Btx**2-1); zero("cond 2", Bxx**2*v+Btt*Btx*c**2); zero("cond 3", Btt**2*c**2-Bxx**2*v**2-c**2)
X, T = G*(x-v*t), G*(t-v*x/c**2)
zero("x^2-c^2t^2 invariant", X**2-c**2*T**2-(x**2-c**2*t**2))
zero("inverse x", G*(X+v*T)-x); zero("inverse t", G*(T+v*X/c**2)-t)
check("pulse x'", Lx(.6, 480, 2e-6), 150); check("pulse t'", Lt(.6, 480, 2e-6), 1.3e-6)
check("pulse ux'", 150/1.3e-6, 1.154e8); check("pulse uy'", 360/1.3e-6, 2.769e8); check("pulse |u'|", sqrt(150**2+360**2)/1.3e-6, 3e8)

print("== Length contraction / time dilation ==")
dx, dy = .5/1.25, sqrt(3)/2
check("rod dx", dx, .4); check("rod length", sqrt(dx**2+dy**2), .954); check("rod tan", dy/dx, 2.165); check("rod angle", degrees(atan(dy/dx)), 65.2)
check("lightning x'", Lx(.6, 20e3, 0), 25e3); check("lightning t'", Lt(.6, 20e3, 0), -5e-5); check("9 km", .6*C*5e-5, 9e3); check("16 km", 20/1.25, 16)
te = 20e3/(.998*C)
check("muon te", te, 6.68e-5); check("muon gamma", g(.998), 15.82); check("muon proper time", te/g(.998), 4.22e-6)
check("muon fraction", exp(-te/g(.998)/2e-6), .12, .02); check("muon no-dilation exponent", te/2e-6, 33.4); check("muon no-dilation", exp(-te/2e-6), 3e-15, .1)
Lp = sp.symbols("Lp", positive=True)
t1 = G*(Lp/(2*c)+v*Lp/2/c**2); t2 = G*(Lp/(2*c)-v*Lp/2/c**2)
x1 = G*(Lp/2+v*Lp/(2*c)); x2 = G*(-Lp/2+v*Lp/(2*c))
zero("t1", t1-G*Lp/(2*c)*(1+v/c)); zero("t2", t2-G*Lp/(2*c)*(1-v/c)); zero("t1-t2", t1-t2-G*Lp*v/c**2); zero("dx", x1-x2-G*Lp)
zero("x1 at .6c", (x1-sp.Rational(4,5)*G*Lp).subs(v, sp.Rational(3,5)*c)); zero("x2 at .6c", (x2+sp.Rational(1,5)*G*Lp).subs(v, sp.Rational(3,5)*c))
zero("L = L'/gamma", (x1-x2)-v*(t1-t2)-Lp/G)
ell = sp.symbols('ell', positive=True)
zero("front wall time consistent", t1.subs(Lp, G*ell)-ell/(2*(c-v))); zero("back wall time consistent", t2.subs(Lp, G*ell)-ell/(2*(c+v)))

print("== Velocity addition ==")
check("A,B", add(-.9, .8), -.988)
check("rod/particle ux'", add(-.8, .6), -1.4/1.48)
check("dt'", 1/(1.4/1.48*C), 3.52e-9); check("gamma S'S''", g(1.4/1.48), 3.08); check("dt''", 1/(1.4/1.48*C)/g(1.4/1.48), 1.14e-9)
check("dt", g(.8)*1/(1.4/1.48*C)/g(1.4/1.48), 1.90e-9); check("L''", 1/g(1.4/1.48), .324); check("dt check", .8/(1.4*C), 1.90e-9)

print("== Three events ==")
check("t3", 48e3/(.2*C), 8e-4); check("x3", .8*C*8e-4, 192e3); check("x1'", Lx(.8, 3e4, -1e-4), 9e4); check("t1'", Lt(.8, 3e4, -1e-4), -3e-4)
true("x3' = 0", abs(Lx(.8, 192e3, 8e-4)) < 1e-6); check("t3'", Lt(.8, 192e3, 8e-4), 4.8e-4)
ua = add(.6, .8); check("person in A", ua, -.2/.52); check("moved", abs(ua)*C*3e-4, 3.46e4); check("x at t'=0", 9e4+ua*C*3e-4, 55.4e3)
check("meets ambulance at t3'", 55384.6/(abs(ua)*C), 4.8e-4)

print("== Causality ==")
check("v simultaneous", 1e-8*C**2/5, 1.8e8); check("v same place", 5/1e-8, 5e8); check("car dt", 5/2e8, 2.5e-8); check("c dt", C*2.5e-8, 7.5); check("car v (dt'=0)", 2.5e-8*C**2/5, 4.5e8)
check("classical Pi'", -1.2/1.36, -.882)

print("== Four-vectors (ict convention) ==")
b = v/c; M = sp.Matrix([[G,0,0,sp.I*b*G],[0,1,0,0],[0,0,1,0],[-sp.I*b*G,0,0,G]])
true("M^T M = 1", sp.simplify(M.T*M-sp.eye(4)) == sp.zeros(4))
r = M*sp.Matrix([x,y,z,sp.I*c*t]); zero("row 1", r[0]-X); zero("row 4", r[3]/(sp.I*c)-T)
check("tau^2 c^2", 30**2-60**2, -2700); check("|tau|", sqrt(2700)/C, .173e-6); check("dx'", 1.25*(60-.6*30), 52.5); check("c dt'", 1.25*(30-36), -7.5); check("invariant", 7.5**2-52.5**2, -2700)
check("dt' s", 7.5/C, 2.5e-8)
check("tower tau", sqrt(1.2e-6**2-(288/C)**2), .72e-6); check("tower dx'", 1.25*(-.6*C*1.2e-6), -270); check("tower dt'", 1.25*1.2e-6, 1.5e-6)
check("tower tau'", sqrt(1.5e-6**2-(270**2+288**2)/C**2), .72e-6); check("tower u", 288/1.2e-6, 2.4e8); check("tower dt''", 5/3*(1.2e-6-2.4e8*288/C**2), .72e-6)
ux, uy, uz = sp.symbols('ux uy uz', real=True); u2 = ux**2+uy**2+uz**2; gu = 1/sp.sqrt(1-u2/c**2)
U = M*sp.Matrix([gu*ux, gu*uy, gu*uz, gu*sp.I*c]); gup = sp.simplify(U[3]/(sp.I*c))
zero("gamma_u'", gup-G*gu*(1-v*ux/c**2)); zero("ux'", U[0]/gup-(ux-v)/(1-v*ux/c**2)); zero("uy'", U[1]/gup-uy/(G*(1-v*ux/c**2))); zero("uz'", U[2]/gup-uz/(G*(1-v*ux/c**2)))
zero("u.u = -c^2", gu**2*(u2-c**2)+c**2)
gp = 1/sqrt(1-.6**2-.64**2); check("gamma_u'", gp, 1/.48); check("comp1", -gp*.6, -5/4); check("comp2", -gp*.64, -4/3); check("comp4", 5/4*5/3, 1/.48)

print("== Energy / collisions ==")
m0, u, K = sp.symbols('m0 u K', positive=True); gu1 = 1/sp.sqrt(1-u**2/c**2)
zero("E^2", (gu1*m0*c**2)**2-(gu1*m0*u*c)**2-m0**2*c**4); zero("K limit", sp.series(m0*c**2*(gu1-1), u, 0, 4).removeO()-m0*u**2/2)
zero("p^2c^2", (K+m0*c**2)**2-m0**2*c**4-K*(K+2*m0*c**2))
g2 = g(1.2/1.36); check("p1", 1.25*.6, .75); check("gamma2'", g2, 2.125); check("p2x'", -g2*1.2/1.36, -1.875); check("Pf'", -1.25*.6*2.5, -1.875); check("EI'", 1+g2, 3.125); check("EF'", 1.25*2.5, 3.125)
check("p stick", sqrt(7**2-1), sqrt(48)); check("M0", sqrt(64-48), 4); check("v stick", sqrt(48)/8, sqrt(3)/2)
print("== Photons ==")
E, Ep, th, h = sp.symbols('E Ep theta h', positive=True)   # E=h nu, Ep=h nu'
sol = sp.solve((E-Ep+m0*c**2)**2-m0**2*c**4-(E**2+Ep**2-2*E*Ep*sp.cos(th)), Ep)[0]
zero("Compton shift", h*c/sol-h*c/E-h/(m0*c)*(1-sp.cos(th)))
check("E'", 5/3*135, 225); check("p'", 5/3*135*.8, 180); check("theta'", degrees(acos(.8)), 36.87); check("p", 1.25*(180+.6*225), 393.75); check("E", 1.25*(225+.6*180), 416.25)
check("theta", degrees(acos(393.75/416.25)), 18.9); check("photon E in S", 1.25*(112.5+.6*90), 208.125)
H = 4.135667e-21; check("nu'", 112.5/H, 2.72e22); check("nu", 208.125/H, 5.03e22); check("theta from py", degrees(asin(112.5*.6/208.125)), 18.9)
zero("longitudinal Doppler", sp.simplify((G*(1-v/c))**2-(1-v/c)/(1+v/c))); check("14.4 keV", 1e-6/14.4e3*C*100, 2.08)
M0 = sp.symbols('M0', positive=True); V = 2*sp.sqrt(2)/3*c; q = sp.sqrt(1-4*m0**2/M0**2); us = c*q
gV = 3; e1 = gV*(M0*c**2/2+V*(M0/2*us)); e2 = gV*(M0*c**2/2-V*(M0/2*us)); p1 = gV*(M0/2*us+V*M0/2); p2 = gV*(-M0/2*us+V*M0/2)
zero("decay energy", e1+e2-3*M0*c**2); zero("decay momentum", p1+p2-2*sp.sqrt(2)*M0*c)
zero("decay velocity +", p1*c**2/e1-(V+us)/(1+V*us/c**2)); zero("decay velocity -", p2*c**2/e2-(V-us)/(1-V*us/c**2)); zero("decay mass shell", e1**2-p1**2*c**2-m0**2*c**4)

print("== Force ==")
F = 1.6e-19*.8*C*1.5; check("F", F, 5.76e-11); check("r", 9.1e-31/.6*.64*C**2/F, 1.517e-3)
w = sp.symbols('w', positive=True); zero("impulse integrand", sp.diff(m0*u*gu1, u)-m0*gu1**3); check("t/(m0c/F)", .2/sqrt(.96), .204)
A, u0, tt = sp.symbols('A u0 tt', positive=True); g0 = 1/sp.sqrt(1-u0**2/c**2); W = A*tt+g0*u0
xx = c**2/A*(sp.sqrt(1+W**2/c**2)-g0); zero("dx/dt", sp.diff(xx, tt)-W/sp.sqrt(1+W**2/c**2)); true("x(0)=0", sp.simplify((xx.subs(tt, 0)).subs({u0: sp.Rational(3,5)*c})) == 0)
Fx, Fy, Fz = sp.symbols('Fx Fy Fz', real=True); P = Fx*ux+Fy*uy+Fz*uz; D = 1-v*ux/c**2
F4 = M*sp.Matrix([gu*Fx, gu*Fy, gu*Fz, sp.I*gu*P/c]); 
zero("Fx'", F4[0]/gup-(Fx-v*P/c**2)/D); zero("Fy'", F4[1]/gup-Fy/(G*D)); zero("power", F4[3]*c/sp.I/gup-(P-v*Fx)/D)

print("== Fields ==")
Ex, Ey, Ez, Bx, By, Bz, q1 = sp.symbols('Ex Ey Ez Bx By Bz q', real=True)
ET = lambda E, B, v: (E[0], G.subs(sp.Symbol('v', positive=True), v)*(E[1]-v*B[2]), G.subs(sp.Symbol('v', positive=True), v)*(E[2]+v*B[1]))
BT = lambda E, B, v: (B[0], G.subs(sp.Symbol('v', positive=True), v)*(B[1]+v*E[2]/c**2), G.subs(sp.Symbol('v', positive=True), v)*(B[2]-v*E[1]/c**2))
E0, B0 = (Ex, Ey, Ez), (Bx, By, Bz); E1, B1 = ET(E0, B0, v), BT(E0, B0, v)
cross = lambda a, b: (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
dot = lambda a, b: sum(i*j for i, j in zip(a, b))
U0 = (ux, uy, uz); f = [e+k for e, k in zip(E0, cross(U0, B0))]
U1 = ((ux-v)/D, uy/(G*D), uz/(G*D)); f1 = [e+k for e, k in zip(E1, cross(U1, B1))]; pw = dot(f, U0)
zero("Lorentz force x' (any velocity)", f1[0]-(f[0]-v*pw/c**2)/D); zero("Lorentz force y'", f1[1]-f[1]/(G*D)); zero("Lorentz force z'", f1[2]-f[2]/(G*D))
zero("inverse Ey", G*(E1[1]+v*B1[2])-Ey); zero("inverse Bz", G*(B1[2]+v*E1[1]/c**2)-Bz); zero("inverse By", G*(B1[1]-v*E1[2]/c**2)-By)
zero("E.B invariant", dot(E1, B1)-dot(E0, B0)); zero("E^2-c^2B^2 invariant", dot(E1, E1)-c**2*dot(B1, B1)-dot(E0, E0)+c**2*dot(B0, B0))
ey, bz = 1.25, .75; check("F in S", ey-.6*bz, .8); check("Ey''", 5/3*(ey-.8*bz), 13/12); check("Bz''", 5/3*(bz-.8*ey), -5/12); check("Fy''", 13/12-(-.2/.52)*(-5/12), 12/13); check("gamma S'S''", g(.2/.52), 13/12)
check("S'' direct from S': Bz''", -13/12*5/13, -5/12)
rho = sp.symbols('rho'); Jx = sp.symbols('Jx'); j = M*sp.Matrix([Jx, 0, 0, sp.I*rho*c]); zero("Jx'", j[0]-G*(Jx-v*rho)); zero("rho'", j[3]/(sp.I*c)-G*(rho-v*Jx/c**2))
rp = sp.symbols('rp', positive=True); zero("wire rho'", G*(-rp)*(1-v**2/c**2)+G*rp-G*rp*v**2/c**2)
# Faraday, y-component, for arbitrary functions: chain rule
Xp, Zp, Tp = sp.symbols('Xp Zp Tp'); fE, fB = sp.Function('fE')(Xp, Tp), sp.Function('fB')(Xp, Tp)
dX = lambda f: G*(sp.diff(f, Xp)-v/c**2*sp.diff(f, Tp)); dT = lambda f: G*(sp.diff(f, Tp)-v*sp.diff(f, Xp))
zero("Faraday y-component form invariant", (-dX(fE)+dT(fB))-(-sp.diff(G*(fE+v*fB), Xp)+sp.diff(G*(fB+v/c**2*fE), Tp)))

print("== Part II ==")
check("muon tau", 2.2/sqrt(1-.99**2), 15.6); check("muon gamma", g(.99), 7.09)
check("Ex 2 proper time", sqrt(6.5**2-(7.5e8/C)**2), 6); check("Ex 2 v/c", 7.5e8/6.5/C, 5/13)
a = .5; ddd = 1-.25*.5; uxp = (.25-.5)/ddd; uyp = .5*sqrt(3)/2/(g(.5)*ddd); check("ux'", uxp, -2/7); check("uy'", uyp, 3/7); check("|u'|", sqrt(uxp**2+uyp**2), sqrt(13)/7)
nn = sp.symbols('n', positive=True); ud = (c/nn+v)/(1+v/(c*nn)); zero("drag exact", ud-c*(c+nn*v)/(c*nn+v)); zero("drag 1st order", sp.series(ud, v, 0, 2).removeO()-(c/nn+v*(1-1/nn**2)))
tp = sp.symbols('thetap', positive=True); zero("tilted rod", ell**2*sp.cos(tp)**2*(1-v**2/c**2)+ell**2*sp.sin(tp)**2-ell**2*(1-v**2/c**2*sp.cos(tp)**2))
zero("p^2", (gu1*m0*u)**2-m0**2*c**2*(gu1**2-1))
F0 = sp.symbols('F0', positive=True); xh = m0*c**2/F0*(sp.sqrt(1+(F0*tt/(m0*c))**2)-1); zero("hyperbolic motion", sp.diff(xh, tt)-F0*c*tt/sp.sqrt(F0**2*tt**2+m0**2*c**2))
zero("work-energy", sp.integrate(m0*w/(1-w**2)**sp.Rational(3,2), w)-m0/sp.sqrt(1-w**2))
zero("general Doppler at 0", (sp.sqrt(1-v**2/c**2)/(1-v/c))**2-(1+v/c)/(1-v/c))
mp, mm = sp.symbols('mpi mmu', positive=True); pm = (mp**2-mm**2)*c/(2*mp); zero("pion", sp.expand(pm**2*c**2+mm**2*c**4-((mp**2+mm**2)*c**2/(2*mp))**2)); zero("pion energy", (mp**2+mm**2)*c**2/(2*mp)+pm*c-mp*c**2)
Ec = sp.symbols('Ec', positive=True); zero("two charges F=F'/gamma", G*Ec*(1-v**2/c**2)-Ec/G)
lamc, w2 = sp.symbols('lc w2', positive=True); zero("wire net charge", (1/sp.sqrt(1-w2**2/c**2))*(0-w2*2*lamc*v/c**2)+2*lamc*v*w2/c**2/sp.sqrt(1-w2**2/c**2))
print(f"\n{n_ok} passed, {n_bad} failed")
raise SystemExit(n_bad > 0)
