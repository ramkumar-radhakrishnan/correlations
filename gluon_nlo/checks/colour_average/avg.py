from decomp import *
info={'I2':('1{23}',["x'","x","y"]),'I3z':('123',["x'","x","y"]),'I3w':('123',["x'","x","y"]),
 'I5':('1{23}',["x'","y","y'"]),'II1a':('{12}3',["x'","y","x"]),'II1b':('1{23}',["x","x'","y"]),
 'III2':('123',["y","x'","x"]),'III3y':('1{23}',["x'","y","x"]),'III3z':('1{23}',["x'","y","x"]),
 'III5y':('123',["x'","x","y"]),'III5z':('123',["x'","x","y"]),'III6y':('123',["x'","y","x"]),'III6z':('123',["x'","y","x"])}
pairs={'123':[(0,1,+1),(1,2,+1),(0,2,-1)],'1{23}':[(0,1,+1),(0,2,-1)],'{12}3':[(1,2,+1),(0,2,-1)]}
def keep(p,q):   # which label survives delta(p-q)
    if p=="x'": return {p:q}
    if q=="x'": return {q:p}
    if (p,q)==('y','x'): return {'y':'x'}
    if (p,q)==('x','y'): return {'y':'x'}
    raise ValueError((p,q))
def nargs(i,j,pos):   # n argument pair for the contact (i,j)
    k=[0,1,2]
    if (i,j)==(0,1): return (pos[0],pos[2])
    return (pos[0],pos[1])
Us=[randU(s) for s in (11,12,13)]
def prune(lst,gen,Uset):
    out=[]
    for term in lst:
        if max(abs(num([term],U,gen)) for U in Uset)>1e-10: out.append(term)
    return out
results={}
for k,(typ,pos) in info.items():
    terms=dec[k]
    S=prune(sym_part(terms),'D',Us)
    for U in Us:
        C=direct[k](U); e=abs(ein('abc,abc',C,d)-num(S,U,'D'))
        assert e<1e-10,(k,'sym',e)
    cons=[]
    for i,j,sg in pairs[typ]:
        m=keep(pos[i],pos[j])
        Cl=prune(contact(terms,i,j,m),'T',Us)
        for U in Us:
            U2=dict(U)
            for a,b in m.items(): U2[a]=U[b]
            C=direct[k](U2); e=abs(ein('abc,abc',C,f)-num(Cl,U2,'T'))
            assert e<1e-10,(k,'con',i,j,e)
        na=nargs(i,j,pos); na=tuple(m.get(p,p) for p in na)
        cons.append((sg,pos[i],pos[j],na,Cl))
    results[k]=(typ,pos,S,cons)
    print(k,typ,'sym terms',len(S),'contacts',[(c[1],c[2],len(c[4])) for c in cons])
import pickle; pickle.dump(results,open('results.pkl','wb'))
