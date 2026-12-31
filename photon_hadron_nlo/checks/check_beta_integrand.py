"""The beta integrands printed in calculation.tex (sec. 7) vs the exact xi integrands of check_vertex_analytic.py."""
from sympy import sympify
from mpmath import mp,quad,log,mpf
from check_vertex_analytic import printed,z as Z,xi as X
mp.dps=15; mx=0
for z in(mpf('.3'),mpf('.6')):
    y=1-z
    for n,x in(('B',.45*y),('D',y+.6*z)):
        w=1-x; e=y-x; a=x-y
        for lam in(1,-1):
            if n=='B':
                S=lambda b:(1-b)*z*x+e; De=lambda b:b*x/(y*y*z)*S(b)
                if lam==1:
                    p=lambda b:(2*b*x*x*z-2*b*x*z-2*x*x*z+x*x+3*x*z-2*x-2*z+2)/(x*y)
                    q=lambda b:(3*b*x*x*z-b*x*z-3*x*x*z+2*x*x+3*x*z-2*x-2*z+2)/(2*x*y)
                    N=lambda b:z/(y*S(b))*(b*b*x*x*z-b*b*x*z-2*b*x*x*z+b*x*x+3*b*x*z-2*b*x-2*b*z+2*b+x*x*z-x*x-2*x*z+2*x+z-1)
                else:
                    p=lambda b:(2*b*x*x*z+2*b*x*z*z-2*b*x*z-x*x*z+x*x-x*z*z+3*x*z-2*x+2*y*y)/(x*y*y)
                    q=lambda b:(3*b*x*x*z+b*x*z*z-b*x*z-2*x*x*z+2*x*x+2*x*z-2*x+2*y*y)/(2*x*y*y)
                    N=lambda b:-z*(1-b)/(y*y*S(b))*(b*x*x*z+b*x*z*z-b*x*z-x*x*z+x*x-x*z*z+3*x*z-2*x+2*y*y)
            else:
                S=lambda b:(1-b)*w*y+a; De=lambda b:b*w/(z*z*y)*S(b)
                if lam==1:
                    p=lambda b:w*(2*b*x*z-2*b*x-2*x*z+x+z)/(z*x)
                    q=lambda b:-(3*b*x*x*z-3*b*x*x-3*b*x*z+3*b*x-3*x*x*z+2*x*x+3*x*z-2*x-z)/(2*z*x)
                    N=lambda b:-w*y/(x*z*S(b))*(b*b*x*x*z-b*b*x*x-b*b*x*z+b*b*x-2*b*x*x*z+b*x*x+3*b*x*z-b*x-b*z+x*x*z-2*x*z+2*z)
                else:
                    p=lambda b:(2*b*x*x+2*b*x*z-2*b*x-2*b*z-x*x-x*z+x+2*z)/(z*x)
                    q=lambda b:(3*b*x*x+b*x*z-3*b*x-b*z-2*x*x+2*x+z)/(2*z*x)
                    N=lambda b:w*(1-b)/(x*z*S(b))*(b*x*x*z-b*x*x+b*x*z*z-2*b*x*z+b*x-b*z*z+b*z-x*x*z-x*z*z+2*x*z+2*z*z-2*z)
            I=quad(lambda b:-p(b)*log(De(b))-2*q(b)+N(b),[0,.01,1])
            L=dict(LE=log(abs(e)),LA=log(abs(a)),LW=log(w),LX=log(x),LY=log(y),LZ=log(z)); L['1']=1
            G=sum(sympify(v).subs({Z:z,X:x}).evalf()*L[k] for k,v in printed[n,lam].items()); mx=max(mx,abs(I-G)); print(n,lam,mp.nstr(I,8),mp.nstr(mpf(G),8))
print('max deviation %.0e'%mx)
