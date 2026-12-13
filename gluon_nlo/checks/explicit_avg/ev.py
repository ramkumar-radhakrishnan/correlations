# Evaluate a LaTeX colour expression (restricted grammar) numerically on a baryon projectile.
import re, sys, itertools, numpy as np
sys.path.insert(0,'/home/user/correlations/gluon_nlo/checks/colour_average')
from su3 import f,d,T,D,randV,adj,N
ein=np.einsum; Tr=np.trace
lam=np.zeros((8,3,3),complex)
lam[0][0,1]=lam[0][1,0]=1; lam[1][0,1]=-1j; lam[1][1,0]=1j; lam[2][0,0]=1; lam[2][1,1]=-1
lam[3][0,2]=lam[3][2,0]=1; lam[4][0,2]=-1j; lam[4][2,0]=1j; lam[5][1,2]=lam[5][2,1]=1
lam[6][1,2]=-1j; lam[6][2,1]=1j; lam[7]=np.diag([1,1,-2])/np.sqrt(3); t=lam/2
I3=np.eye(3)
def _rho(a,s):
    ops=[I3,I3,I3]; ops[s]=t[a]; return np.kron(np.kron(ops[0],ops[1]),ops[2])
R=[[_rho(a,s) for a in range(8)] for s in range(3)]
eps=np.zeros((3,3,3))
for p in itertools.permutations(range(3)): eps[p]=np.linalg.det(np.eye(3)[list(p)])
psi=eps.reshape(27)/np.sqrt(6)
evs=lambda M: psi.conj()@M@psi
_E3={}; _E2={}
def E3(s1,s2,s3):
    k=(s1,s2,s3)
    if k not in _E3: _E3[k]=np.array([[[evs(R[s1][a]@R[s2][b]@R[s3][c]) for c in range(8)] for b in range(8)] for a in range(8)])
    return _E3[k]
def E2(s1,s2):
    k=(s1,s2)
    if k not in _E2: _E2[k]=np.array([[evs(R[s1][a]@R[s2][b]) for b in range(8)] for a in range(8)])
    return _E2[k]
def nsite(s1,s2): return ein('aa',E2(s1,s2))
def sigsite(s1,s2,s3):
    ss=[s1,s2,s3]; tot=0
    for p in itertools.permutations(range(3)):
        E=E3(ss[p[0]],ss[p[1]],ss[p[2]])
        # E^{abc} with a at slot p0 etc ; d symmetric so contract directly
        tot+=ein('abc,abc',E,d)
    return tot/6

PT=r"\\v ([a-z]'?)"
def _mat(s,env):
    """matrix product string -> numpy matrix"""
    toks=re.findall(r"U\^\{\\dagger\}\(\\v [a-z]'?\)|U\(\\v [a-z]'?\)|\\big\(|\\big\)|\\Big\(|\\Big\)|[-+]",s)
    rest=re.sub(r"U\^\{\\dagger\}\(\\v [a-z]'?\)|U\(\\v [a-z]'?\)|\\big\(|\\big\)|\\Big\(|\\Big\)|[-+]|\\,|\s","",s)
    assert rest=="",("mat leftover",rest,s)
    out=[]; prev_operand=False
    for tk in toks:
        if tk.startswith('U^'):
            o='env["Ud"]("%s")'%re.search(r"\\v ([a-z]'?)",tk).group(1); start=True; end=True
        elif tk.startswith('U('):
            o='env["U"]("%s")'%re.search(r"\\v ([a-z]'?)",tk).group(1); start=True; end=True
        elif tk in(r'\big(',r'\Big('): o='('; start=True; end=False
        elif tk in(r'\big)',r'\Big)'): o=')'; start=False; end=True
        else: o=tk; start=False; end=False
        if prev_operand and start: out.append('@')
        out.append(o); prev_operand=end
    return eval(''.join(out),{'env':env})

def compile_expr(tex):
    """returns function(env)->complex"""
    s=tex
    for a in [r'\times',r'\notag',r'\\\\',r'&',r'\qquad',r'\quad',r'\,',r'\;',r'\!',r'\left',r'\right','\n']:
        s=s.replace(a.replace('\\\\\\\\','\\\\'),' ')
    s=s.replace('\\\\',' ')
    holders=[]
    def hold(kind,args):
        holders.append((kind,args)); return ' H%d '%(len(holders)-1)
    s=re.sub(r"\\delta\^\{\(2\)\}\(\\v ([a-z]'?)-\\v ([a-z]'?)\)",lambda m:hold('dl',m.groups()),s)
    s=re.sub(r"\\big\\langle\\rho\^\{f\}\(\\v ([a-z]'?)\)\s*\\rho\^\{f\}\(\\v ([a-z]'?)\)\\big\\rangle",lambda m:hold('n',m.groups()),s)
    s=re.sub(r"d\^\{abc\}\s*\\big\\langle\\big\\\{\\rho\^\{a\}\(\\v ([a-z]'?)\)\s*\\rho\^\{b\}\(\\v ([a-z]'?)\)\s*\\rho\^\{c\}\(\\v ([a-z]'?)\)\\big\\\}_\{\\rm sym\}\\big\\rangle",lambda m:hold('sig',m.groups()),s)
    s=re.sub(r"f\^\{hmn\}\s*d\^\{hst\}\s*\\big\[(.*?)\\big\]\^\{ns\}\s*\\big\[(.*?)\\big\]\^\{tm\}",lambda m:hold('fd',m.groups()),s)
    def trrep(m):
        c=m.group(1)
        if 'T^{e}' in c:
            parts=c.split('T^{e}'); assert len(parts)==3 and parts[0].strip()=='',c
            return hold('TT',(parts[1],parts[2]))
        return hold('tr',(c,))
    s=re.sub(r"\{\\rm Tr\}\\big\\\{(.*?)\\big\\\}",trrep,s)
    s=re.sub(r"\{\\rm Tr\}\\\{(.*?)\\\}",trrep,s)
    # brackets
    for a in [r'\Bigg[',r'\bigg[',r'\Big[',r'\big[',r'\Bigg(',r'\bigg(',r'\Big(',r'\big(',r'\Bigg\{',r'\bigg\{',r'\Big\{',r'\big\{']: s=s.replace(a,' ( ')
    for a in [r'\Bigg]',r'\bigg]',r'\Big]',r'\big]',r'\Bigg)',r'\bigg)',r'\Big)',r'\big)',r'\Bigg\}',r'\bigg\}',r'\Big\}',r'\big\}']: s=s.replace(a,' ) ')
    s=s.replace('[',' ( ').replace(']',' ) ')
    s=s.replace('N_{c}^{2}',' (N**2) ').replace('N_{c}',' N ')
    # \frac{A}{B}
    def frac(s):
        while r'\frac' in s:
            i=s.index(r'\frac'); j=i+5
            def grp(j):
                assert s[j]=='{',s[j:j+30]
                dep=0
                for k in range(j,len(s)):
                    if s[k]=='{': dep+=1
                    elif s[k]=='}':
                        dep-=1
                        if dep==0: return s[j+1:k],k+1
            A,j=grp(j); B,j=grp(j)
            s=s[:i]+' ( ( '+A+' ) / ( '+B+' ) ) '+s[j:]
        return s
    s=frac(s)
    s=s.replace('{',' ( ').replace('}',' ) ')
    toks=re.findall(r"H\d+|N|\d+|i|\*\*|[-+/()]",s)
    left=re.sub(r"H\d+|N|\d+|i|\*\*|[-+/()]|\s","",s)
    assert left=="",("leftover",left[:200])
    out=[]; prev=False
    for tk in toks:
        opnd_start = tk not in ('**','-','+','/',')')
        opnd_end = tk not in ('**','-','+','/','(')
        if prev and opnd_start: out.append('*')
        out.append('1j' if tk=='i' else tk); prev=opnd_end
    py=''.join(out)
    def fn(env):
        vals={}
        for k,(kind,args) in enumerate(holders):
            if kind=='dl': v=1.0 if env['site'](args[0])==env['site'](args[1]) else 0.0
            elif kind=='n': v=nsite(env['site'](args[0]),env['site'](args[1]))
            elif kind=='sig': v=sigsite(*[env['site'](a) for a in args])
            elif kind=='fd':
                A=_mat(args[0],env); B=_mat(args[1],env); v=ein('hmn,hst,ns,tm',f,d,A,B)
            elif kind=='TT':
                A=_mat(args[0],env); B=_mat(args[1],env); v=sum(Tr(T[e]@A@T[e]@B) for e in range(8))
            elif kind=='tr': v=Tr(_mat(args[0],env))
            vals['H%d'%k]=v
        return eval(py,{'N':N},vals)
    fn.py=py
    return fn

PTS=["x","x'","y","y'","z","w","w'"]
def placements(charge_pts,seed=0):
    rng=np.random.default_rng(seed)
    siteU=[adj(randV(rng)) for _ in range(3)]
    other={p:adj(randV(rng)) for p in PTS}
    for sites in itertools.product(range(3),repeat=len(charge_pts)):
        smap=dict(zip(charge_pts,sites))
        Ud={p:(siteU[smap[p]] if p in smap else other[p]) for p in PTS}
        env={'U':lambda p,Ud=Ud:Ud[p],'Ud':lambda p,Ud=Ud:Ud[p].T,'site':lambda p,smap=smap:smap.get(p,('o',p))}
        yield smap,Ud,env
