# Direct baryon averages of the colour operators of Section 7.1 (transcribed from finite_section.tex)
import numpy as np
from ev import f,d,N,E2,E3,ein
E=np.eye(8)
def A(U): return U["x'"]-U["w'"]
def F2(U): return ein('cbr,ac->abr',f,U['w'])-ein('acd,cb,dr->abr',f,U['z'],U['x'])
cub={}  # key -> (order type, points, tensor fn)
cub['I2']=('1{23}',["x'","x","y"],lambda U: ein('ap,hqr,ah->pqr',A(U),f,U['w'])-ein('ap,abc,bq,cr->pqr',A(U),f,U['x'],U['y']))
cub['I3z']=('123',["x'","x","y"],lambda U: ein('abd,ap,dq,br->pqr',f,A(U),U['x'],U['z']-U['y']))
cub['I3w']=('123',["x'","x","y"],lambda U: ein('abd,ap,dq,br->pqr',f,A(U),U['x'],U['w']-U['y']))
cub['I5']=('1{23}',["x'","y","y'"],lambda U: ein('ap,adc,dr,cq->pqr',A(U),f,U['x'],U['z'])-ein('ap,abc,cq,br->pqr',A(U),f,U['y'],U["y'"]))
def F1a(U): return ein('ap,bq->abpq',U["w'"],E)-ein('ap,cb,cq->abpq',U["x'"],U['z'],U['y'])
cub['II1a']=('{12}3',["x'","y","x"],lambda U: ein('abpq,abr->pqr',F1a(U),F2(U)))
def G1(U): return ein('cbr,ac->abr',f,U["w'"])-ein('acd,cb,dr->abr',f,U['z'],U['x'])
def G2(U): return ein('ap,bq->abpq',U['w'],E)-ein('ap,cb,cq->abpq',U["x'"],U['z'],U['y'])
cub['II1b']=('1{23}',["x","x'","y"],lambda U: ein('abr,abpq->rpq',G1(U),G2(U)))
def F1III2(U): return ein('ap,cb,cq->abqp',U["x'"],U['z'],U['y'])-ein('ap,bq->abqp',U["x'"],E)
cub['III2']=('123',["y","x'","x"],lambda U: ein('abqp,abr->qpr',F1III2(U),F2(U)))
def III3(U,L): return ein("kja,jr,kp,aq->pqr",f,U['z'],L,U['w'])-ein("kja,jb,kp,cb,aq,cr->pqr",f,U['z'],L,U['z'],U['y'],U['x'])
cub['III3y']=('1{23}',["x'","y","x"],lambda U: III3(U,U["y'"]-U["x'"]))
cub['III3z']=('1{23}',["x'","y","x"],lambda U: III3(U,U['z']-U["x'"]))
cub['III5y']=('123',["x'","x","y"],lambda U: ein('kca,kp,cq,ar->pqr',f,U["y'"]-U["x'"],U['x'],U['y']-U['w']))
cub['III5z']=('123',["x'","x","y"],lambda U: ein('kca,kp,cq,ar->pqr',f,U['z']-U["x'"],U['x'],U['y']-U['w']))
def III6(U,L): return ein('kja,kp,aq,jr->pqr',f,L,U['y'],U['x']-U['z'])
cub['III6y']=('123',["x'","y","x"],lambda U: III6(U,U["y'"]-U["x'"]))
cub['III6z']=('123',["x'","y","x"],lambda U: III6(U,U['z']-U["x'"]))
quad={}
quad['qI2']=(["x'","x"],lambda U: ein('ap,aq->pq',A(U),U['w']-U['x']))
quad['qI5a']=(["x'","y"],lambda U: N*ein('ap,aq->pq',A(U),U['y'])-ein('ap,adc,qbe,db,ce->pq',A(U),f,f,U['x'],U['z']))
quad['qI5b']=(["x'","y"],lambda U: ein('ap,aq->pq',A(U),U['y']-U['x']))
def CII(U):
    return (ein('kbp,cbd,ak,ac->pd',f,f,U["w'"],U['w'])-ein('kbp,acd,ak,cb,dr->pr',f,f,U["w'"],U['z'],U['x'])
            -ein('akd,cbe,ac,kb,dp->pe',f,f,U['w'],U['z'],U["x'"])+N*ein('dp,dr->pr',U["x'"],U['x']))
quad['qII1']=(["x'","x"],CII)
quad['qII4y']=(["x'","x"],lambda U: ein('cp,cr->pr',U["y'"]-U["x'"],U['y']-U['x']))
quad['qII4z']=(["x'","x"],lambda U: ein('cp,cr->pr',U['z']-U["x'"],U['z']-U['x']))
def Q14(U,L): return ein("kja,jb,kp,cbr,ac->pr",f,U['z'],L,f,U['w'])-ein("kja,jb,kp,acd,cb,dr->pr",f,U['z'],L,f,U['z'],U['x'])
quad['qIII3y']=(["x'","x"],lambda U: Q14(U,U["y'"]-U["x'"]))
quad['qIII3z']=(["x'","x"],lambda U: Q14(U,U['z']-U["x'"]))
def E3o(typ,s):
    s1,s2,s3=s
    if typ=='123': return E3(s1,s2,s3)
    if typ=='1{23}': return E3(s1,s2,s3)+E3(s1,s3,s2).transpose(0,2,1)
    if typ=='{12}3': return E3(s1,s2,s3)+E3(s2,s1,s3).transpose(1,0,2)
def avg_cub(k,U,site):
    typ,pts,fn=cub[k]; return ein('abc,abc',fn(U),E3o(typ,[site(p) for p in pts]))
def avg_quad(k,U,site):
    pts,fn=quad[k]; return ein('ab,ab',fn(U),E2(site(pts[0]),site(pts[1])))
combos={'OA':(["x'","y","x"],lambda U,s:avg_cub('II1a',U,s)+2*avg_cub('III2',U,s)),
        'OBy':(["x'","y","x"],lambda U,s:avg_cub('III3y',U,s)+2*avg_cub('III5y',U,s)+2*avg_cub('III6y',U,s)),
        'OBz':(["x'","y","x"],lambda U,s:avg_cub('III3z',U,s)+2*avg_cub('III5z',U,s)+2*avg_cub('III6z',U,s))}
def target(k):
    if k in cub: return cub[k][1],(lambda U,s,k=k:avg_cub(k,U,s))
    if k in quad: return quad[k][0],(lambda U,s,k=k:avg_quad(k,U,s))
    return combos[k]
