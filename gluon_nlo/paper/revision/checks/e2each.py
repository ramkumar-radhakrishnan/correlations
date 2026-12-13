import sys; sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks')
import numpy as np, texeval as te, usertex as ut
from lattice import Lattice
UP='/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
blocks=[(l,b) for l,b in ut.live_blocks(UP+'b89c4477-Evolution_three_rho.tex') if l>=253]
B=dict(blocks)
order=[256,261,267,274,279,285,290,294,299,304,312,308]
names=['a2','a3','a4',"a'2","a'3","a'4",'b2','b3','b4',"b'2","b'3","b'4"]
lat=Lattice(L=3,N=3,seed=3); S,NA=lat.S,lat.NA
INT=['x','y','z',"x'",'w',"w'"]
for seed in (1,2):
    v=np.random.default_rng(seed).normal(size=(S,NA)); P3s=np.einsum('ua,vb,sc->uavbsc',v,v,v)
    ev=te.Evaluator(lat,P3=P3s)
    vals=[ut.evaluate(ev,B[l],INT)[0] for l in order]
    print('seed',seed,' '.join(f'{n}:{abs(x):.1e}' for n,x in zip(names,vals)))
    print('  sum by class: alpha %.1e alpha\' %.1e beta %.1e beta\' %.1e total %.1e'%(abs(sum(vals[0:3])),abs(sum(vals[3:6])),abs(sum(vals[6:9])),abs(sum(vals[9:12])),abs(sum(vals))))
P3r=np.random.default_rng(7).normal(size=(S,NA,S,NA,S,NA))
ev=te.Evaluator(lat,P3=P3r)
print('scale with non-symmetric correlator:',' '.join(f'{n}:{abs(ut.evaluate(ev,B[l],INT)[0]):.1e}' for n,l in zip(names,order)))
