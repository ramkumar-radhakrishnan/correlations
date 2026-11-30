"""Generate the LaTeX of the compact JIMWLK result from the author's Final_terms.tex (block 5) in the
paper's notation, and verify the generated text on the lattice against -H_JIMWLK O_LO."""
import re, numpy as np
import texeval as te
from lattice import Lattice
src = open('/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/4e55063f-Final_terms.tex').read()
blk = re.findall(r'\\begin\{align\}(.*?)\\end\{align\}', src, re.S)[5]
body = blk[blk.index(r'\Bigg[') + 6:blk.rindex(r'\Bigg]')]
body = re.sub(r'\\notag|\\\\|&', ' ', body)
groups = re.findall(r"\\mathcal\{K\}\(x-w\)\\cdot\\mathcal\{K\}\(x'-w'\)\\,(.*?)\\Big\[(.*?)\\Big\]", body, re.S)
assert len(groups) == 8
def kern(k):
    k = k.strip().rstrip(r'\,')
    m = re.fullmatch(r"\\frac\{1\}\{\(([a-z]'?)-z\)\^\{2\}\}", k)
    if m: a = b = m.group(1)
    else:
        m = re.fullmatch(r"\\mathcal\{K\}\(([a-z]'?)-z\)\\cdot\\mathcal\{K\}\(([a-z]'?)-z\)", k); a, b = m.groups()
    return a, b
def vpos(s):
    return re.sub(r"\(([a-z]'?)\)", lambda m: r'(\v ' + m.group(1) + ')', s)
FAC = re.compile(r"U\^\{[^}]*\}\(\\v [a-z]'?\)|\\rho\^\{[^}]*\}\(\\v [a-z]'?\)|f\^\{[^}]*\}|N_\{c\}")
def factors(t):
    sign = -1 if t.startswith('-') else 1
    return sign, FAC.findall(t)
def pair(t1, t2):
    """sign*2*common*[U(p) - U(q)] if t1, t2 differ by the position of one Wilson line, else None"""
    s1, f1 = factors(t1); s2, f2 = factors(t2)
    if s1 != -s2 or len(f1) != len(f2): return None
    d = [i for i in range(len(f1)) if f1[i] != f2[i]]
    if len(d) != 1: return None
    i = d[0]
    u1, u2 = f1[i], f2[i]
    if u1.split('(')[0] != u2.split('(')[0]: return None
    pre = r'\,'.join(f1[:i]); post = r'\,'.join(f1[i+1:])
    sg = '+' if s1 > 0 else '-'
    return (sg + r'2\,' + (pre + r'\,' if pre else '') + r'\big[' + u1 + '-' + u2 + r'\big]\,' + post)
lines = []
for k, br in groups:
    a, b = kern(k)
    terms = [t.strip() for t in re.split(r'(?=[+-]\s*(?:2|\\,))', re.sub(r'\s+', ' ', br)) if t.strip()]
    terms = [vpos(t.replace(' ', '')).replace(r'\,\,', r'\,') for t in terms]
    used, out_t = set(), []
    for i in range(len(terms)):
        if i in used: continue
        for j in range(i + 1, len(terms)):
            if j in used: continue
            p = pair(terms[i], terms[j])
            if p: out_t.append(p); used |= {i, j}; break
        else:
            out_t.append(terms[i]); used.add(i)
    lines.append((a, b, out_t))
out = []
for a, b, ts in lines:
    K = r'K_{\v %s\v %s\v z}' % (a, b)
    # two terms per line
    rows = list(ts)
    for n, r in enumerate(rows):
        head = r'&+%s\Big[' % K if n == 0 else r'&\qquad'
        tail = r'\Big]\notag\\' if n == len(rows) - 1 else r'\notag\\'
        out.append(head + r + tail)
out[-1] = out[-1].replace(r'\Big]\notag\\', r'\Big]\Bigg\}\,.')
tex = '\n'.join(out)
open('jimwlk_explicit_generated.tex', 'w').write(tex + '\n')
print(tex)
# ---- verification of the generated text
back = tex.replace(r'\v ', '').replace(r'\Bigg\}', '').replace(r'\qquad', '').rstrip('.').rstrip(r'\,')
back = re.sub(r"K_\{([a-z]'?)([a-z]'?)z\}", r'K(\1,\2,z)', back)
back = r"\mathcal{K}(x-w)\cdot\mathcal{K}(x'-w')[" + back + ']'
mons = te.parse(back)
_cj = open('check_jimwlk.py').read(); exec(_cj[_cj.index('def lo_G'):_cj.index('for N in (2, 3):')])
for seed in (1, 2):
    lat = Lattice(L=5, N=3, seed=seed); rng = np.random.default_rng(seed)
    P = rng.normal(size=(lat.S, lat.NA) * 2) + 1j * rng.normal(size=(lat.S, lat.NA) * 2)
    ev = te.Evaluator(lat, P2=P)
    v = ev.total(mons, ['x', "x'", 'z', 'w', "w'"], [('w', 1), ("w'", -1)])
    print(f'seed {seed}: generated eq = {v:.10e}   -H O_LO = {minus_H_on_LO(lat, P):.10e}')
