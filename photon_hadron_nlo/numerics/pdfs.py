"""Minimal reader for LHAPDF grid files (member 0): bicubic spline of x f(x,mu) in ln x, ln mu on each subgrid."""
import numpy as np, tarfile, io, os, re
from scipy.interpolate import RectBivariateSpline
DIR=os.environ.get('PDFDIR','.')
class Set:
    def __init__(s,name):
        t=tarfile.open(f'{DIR}/{name}.tgz'); txt=t.extractfile(f'{name}/{name}_0000.dat').read().decode(); info=t.extractfile(f'{name}/{name}.info').read().decode(); s.g=[]
        for b in txt.split('---')[1:]:
            L=b.strip().split('\n')
            if len(L)<4: continue
            x=np.array(L[0].split(),float); m=np.array(L[1].split(),float); fl=[int(a) for a in L[2].split()]; d=np.loadtxt(io.StringIO('\n'.join(L[3:]))).reshape(len(x),len(m),len(fl))
            kx=min(3,len(x)-1); km=min(3,len(m)-1); s.g.append((m[0],m[-1],x[0],{f:RectBivariateSpline(np.log(x),np.log(m),d[:,:,i],kx=kx,ky=km) for i,f in enumerate(fl)}))
        get=lambda key: np.array(re.search(key+r':\s*\[(.*?)\]',info,re.S).group(1).replace('\n',' ').split(','),float)
        s.aq,s.av=get('AlphaS_Qs'),get('AlphaS_Vals')
    def xf(s,f,x,mu):
        for a,b,x0,g in s.g:
            if a<=mu<=b*(1+1e-12): return g[f](np.log(x),np.log(mu),grid=False) if f in g else 0*np.asarray(x)
        raise ValueError('mu=%g outside grid'%mu)
    def alphas(s,mu): return float(np.interp(np.log(mu),np.log(s.aq),s.av))
