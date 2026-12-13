import sys; sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks')
import numpy as np, itertools, texeval as te, usertex as ut
from lattice import Lattice
UP='/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/'
B=dict((l,b) for l,b in ut.live_blocks(UP+'b89c4477-Evolution_three_rho.tex') if l>=253)
order=[256,261,267,274,279,285,290,294,299,304,312,308]
names=['a2','a3','a4',"a'2","a'3","a'4",'b2','b3','b4',"b'2","b'3","b'4"]
lat=Lattice(L=3,N=3,seed=3); S,NA=lat.S,lat.NA
INT=['x','y','z',"x'",'w',"w'"]
rng=np.random.default_rng(11)
worst={n:0 for n in names}; scale={n:0 for n in names}
for trial in range(3):
    sites=rng.choice(S,3,replace=False); cols=rng.normal(size=(3,NA))
    # one fixed assignment of (x', x, y): correlator nonzero only for x'=s0, x=s1, y=s2 in any operator order,
    # symmetric in the operator slots (commuting charges)
    vecs=[np.zeros((S,NA)) for _ in range(3)]
    for k in range(3): vecs[k][sites[k]]=cols[k]
    P3=sum(np.einsum('ua,vb,sc->uavbsc',*[vecs[p] for p in perm]) for perm in itertools.permutations(range(3)))
    ev=te.Evaluator(lat,P3=P3)
    for n,l in zip(names,order):
        val=abs(ut.evaluate(ev,B[l],INT)[0]); worst[n]=max(worst[n],val)
    # scale: same blocks with an ordered (non-symmetric) product
    P3o=np.einsum('ua,vb,sc->uavbsc',*vecs)
    ev=te.Evaluator(lat,P3=P3o)
    for n,l in zip(names,order): scale[n]=max(scale[n],abs(ut.evaluate(ev,B[l],INT)[0]))
print('three charges at three distinct points, commuting:')
print(' '.join(f'{n}:{worst[n]:.1e}/{scale[n]:.1e}' for n in names))
