"""Explicit-kernel LaTeX for eq:BFKLrho and eq:JIMWLKrho (bold positions, one term per line),
generated from the verified sources and checked again after generation."""
import re, numpy as np
import texeval as te, usertex as ut
from lattice import Lattice
SCR = '/tmp/claude-0/-home-user-correlations/138228ef-c8e1-57db-863f-e807c2602912/scratchpad/'
def P(s):   # positions -> bold
    s = re.sub(r"\(([a-z]'?)-([a-z]'?)\)", r'(\\v \1-\\v \2)', s)
    return re.sub(r"\(([a-z]'?)\)", r'(\\v \1)', s)
def explicit_kernels(s):
    s = re.sub(r"\\mathcal\{K\}\(([a-z]'?)-([a-z]'?)\)\\cdot\\mathcal\{K\}\(([a-z]'?)-([a-z]'?)\)",
               lambda m: r'\frac{(%s-%s)\cdot(%s-%s)}{(%s-%s)^{2}\,(%s-%s)^{2}}' % (m[1], m[2], m[3], m[4], m[1], m[2], m[3], m[4]), s)
    return s
def groups_from(body):
    body = re.sub(r'\\notag|\\\\|&|\\quad', ' ', body); body = re.sub(r'\s+', '', body)
    # split into kernel groups: <kernels>\Big[ ... \Big]
    out = []
    for m in re.finditer(r'([+-]?)((?:\\mathcal\{K\}\([^()]*\)\\cdot\\mathcal\{K\}\([^()]*\)|\\frac\{1\}\{\([^()]*\)\^\{2\}\}|\\,)+)\\Big\[(.*?)\\Big\]', body):
        ker = m[2].replace(r'\,', ''); terms = []
        d, cur = 0, ''
        for ch in m[3]:
            if ch in '{(': d += 1
            if ch in '})': d -= 1
            if ch in '+-' and d == 0 and cur: terms.append(cur); cur = ''
            cur += ch
        terms.append(cur)
        out.append((ker, [t if t[0] in '+-' else '+' + t for t in terms if t]))
    return out
def latex(groups):
    L = []
    for i, (ker, terms) in enumerate(groups):
        k = P(explicit_kernels(ker)).replace(r'\frac{1}{', r'\frac{1}{').replace('}\\frac', '}\\,\\frac')
        L.append(r'&+%s\Big[\notag\\' % k)
        for j, t in enumerate(terms):
            end = r'\Big]' if j == len(terms) - 1 else ''
            L.append(r'&\qquad%s%s\notag\\' % (P(t), end))
    L[-1] = L[-1].replace(r'\Big]\notag\\', r'\Big]\Bigg]\,.')
    return '\n'.join(L)
bfkl = open(SCR + 'bfklrho.tex').read()
gB = groups_from(bfkl[bfkl.index(r'\Bigg[') + 6: bfkl.rindex(r'\Bigg]')])
fin = open('/root/.claude/uploads/138228ef-c8e1-57db-863f-e807c2602912/4e55063f-Final_terms.tex').read()
blk = re.findall(r'\\begin\{align\}(.*?)\\end\{align\}', fin, re.S)[5]
gJ = groups_from(blk[blk.index(r'\Bigg[') + 6: blk.rindex(r'\Bigg]')])
print('BFKL groups', len(gB), [len(t) for k, t in gB], '| JIMWLK groups', len(gJ), [len(t) for k, t in gJ])
TB, TJ = latex(gB), latex(gJ)
open(SCR + 'bfkl_explicit.tex', 'w').write(TB); open(SCR + 'jimwlk_explicit.tex', 'w').write(TJ)
# ---- verify the generated text: convert explicit fractions back and evaluate
def back(t):
    t = t.replace(r'\v ', '').replace(r'\Bigg]', '').replace(r'\qquad', '').replace(r'\Big[', '[').replace(r'\Big]', ']')
    t = re.sub(r'\\notag|\\\\|&', ' ', t).replace(r'\,.', '')
    t = re.sub(r"\\frac\{\(([^()]*)\)\\cdot\(([^()]*)\)\}\{\(\1\)\^\{2\}\\,\(\2\)\^\{2\}\}", r'\\mathcal{K}(\1)\\cdot\\mathcal{K}(\2)', t)
    return te.parse('[' + t + ']')
lat = Lattice(L=3, N=3, seed=7); rng = np.random.default_rng(3)
R = rng.normal(size=(lat.S, lat.NA) * 2) + 1j * rng.normal(size=(lat.S, lat.NA) * 2)
ev = te.Evaluator(lat, P2=R); INT = ['x', "x'", 'z', 'w', "w'"]; PH = [('w', 1), ("w'", -1)]
for name, gen, src in (('BFKL', TB, '[' + re.sub(r'\\notag|\\\\|&|\\quad', ' ', bfkl[bfkl.index(r'\Bigg[') + 6: bfkl.rindex(r'\Bigg]')]) + ']'),
                       ('JIMWLK', TJ, '[' + re.sub(r'\\notag|\\\\|&', ' ', blk[blk.index(r'\Bigg[') + 6: blk.rindex(r'\Bigg]')]) + ']')):
    a = ev.total(back(gen), INT, PH); b = ev.total(te.parse(src), INT, PH)
    print(f'{name}: generated {a:.10e}  source {b:.10e}')
