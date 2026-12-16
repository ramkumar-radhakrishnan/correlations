import math, os, sys
out=sys.argv[1]; os.makedirs(out+'/figures',exist_ok=True)
def bez(P0,P3,theta):
    dx,dy=P3[0]-P0[0],P3[1]-P0[1]; L=math.hypot(dx,dy); phi=math.atan2(dy,dx); t=math.radians(theta); d=0.3915*L
    P1=(P0[0]+d*math.cos(phi-t),P0[1]+d*math.sin(phi-t)); P2=(P3[0]+d*math.cos(phi+math.pi+t),P3[1]+d*math.sin(phi+math.pi+t))
    def B(s): return tuple((1-s)**3*a+3*(1-s)**2*s*b+3*(1-s)*s**2*c+s**3*e for a,b,c,e in zip(P0,P1,P2,P3))
    return B
def cross_x(B,x0):
    lo,hi=0.0,1.0; f=lambda s:B(s)[0]-x0
    for _ in range(60):
        m=(lo+hi)/2
        if (f(lo)<0)==(f(m)<0): lo=m
        else: hi=m
    return B(lo)
class Fig:
    def __init__(s): s.n=[]; s.e=[]
    def node(s,x,y,lab='',style='none'):
        s.n.append((style,x,y,lab)); return len(s.n)-1
    def edge(s,a,b,style,opt=''):
        s.e.append((style,opt,a,b))
    def write(s,name):
        L=[r'\begin{tikzpicture}[baseline={([yshift=-.8ex] current bounding box.center)}]','\t\\begin{pgfonlayer}{nodelayer}']
        for i,(st,x,y,lab) in enumerate(s.n): L.append('\t\t\\node [style=%s] (%d) at (%.2f, %.2f) {%s};'%(st,i,x,y,lab))
        L+=['\t\\end{pgfonlayer}','\t\\begin{pgfonlayer}{edgelayer}']
        for st,opt,a,b in s.e: L.append('\t\t\\draw [style=%s%s] (%d.center) to (%d.center);'%(st,(', '+opt) if opt else '',a,b))
        L+=['\t\\end{pgfonlayer}',r'\end{tikzpicture}']
        open(out+'/figures/'+name+'.tikz','w').write('\n'.join(L)+'\n')
Y=11.0
def band(F,x,ytop=12.6,ybot=None):
    F.edge(F.node(x,ytop),F.node(x,ybot),'shock')
# ---------------- amplitudes: shock wave at x=-11
def amplitude(name,xv,wl,wlab):
    F=Fig(); xs=-11.0
    band(F,xs,12.6,7.8)
    F.node(xs,13.1,r'$S$')
    F.edge(F.node(-15,Y),F.node(-6.5,Y),'basic')
    end=(-6.5,8.6); th=25
    v=F.node(xv,Y); g=F.node(*end)
    F.edge(v,g,'gluon','bend right=%d'%th)
    F.node(-5.3,8.6,r'$k,a,i$')
    F.node(xv,Y+0.6,r'$\v x$')
    if wl=='w':
        p=cross_x(bez((xv,Y),end,th),xs); F.node(p[0],p[1],'','dot'); F.node(p[0]-1.3,p[1]-0.7,wlab)
    else:
        F.node(xs,Y,'','dot'); F.node(xs-1.3,Y+0.6,wlab)
    F.write(name)
amplitude('amp_emission',-13.6,'w',r'$U(\v w)$')
amplitude('amp_vacuum',-9.2,'x',r'$U(\v x)$')
# ---------------- cut diagrams: bands at -4.2 and +4.2, cut at 0
def cut(name,left,right):
    F=Fig(); xl,xr=-4.2,4.2
    band(F,xl,12.6,7.0); band(F,xr,12.6,7.0)
    F.node(xl,13.1,r'$S$'); F.node(xr,13.1,r'$S^{\dagger}$')
    F.edge(F.node(0,12.6),F.node(0,7.0),'interm')
    F.edge(F.node(-7.6,Y),F.node(7.6,Y),'basic')
    a=-6.4 if left=='e' else -2.2; b=6.4 if right=='e' else 2.2; th=32
    F.edge(F.node(a,Y),F.node(b,Y),'gluon','bend right=%d'%th)
    F.node(a,Y+0.6,r'$\v x$'); F.node(b,Y+0.6,r"$\v x'$")
    B=bez((a,Y),(b,Y),th)
    if left=='e':
        p=cross_x(B,xl); F.node(*p,'','dot'); F.node(p[0]-1.2,p[1]-0.75,r'$U(\v w)$')
    else:
        F.node(xl,Y,'','dot'); F.node(xl-1.3,Y+0.6,r'$U(\v x)$')
    if right=='e':
        p=cross_x(B,xr); F.node(*p,'','dot'); F.node(p[0]+1.4,p[1]-0.75,r"$U^{\dagger}(\v w')$")
    else:
        F.node(xr,Y,'','dot'); F.node(xr+1.5,Y+0.6,r"$U^{\dagger}(\v x')$")
    F.write(name)
for l in 'ev':
    for r in 'ev': cut('xsec_'+l+r,l,r)
