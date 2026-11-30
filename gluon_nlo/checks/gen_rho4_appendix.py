"""Generate the raw four-Wilson-line list of 4rho.tex (block L75) in paper notation and verify:
generated text == source, factorised form == source (symmetric charges and coefficient-wise)."""
import re, collections
import texeval as te, usertex
exec(open('rho4_appendix_check.py').read().split("nU = lambda")[0])
def vpos(t): return re.sub(r"\(([a-z]'?)\)", lambda m: r'(\v ' + m.group(1) + ')', t)
bb = blocks[75]
us = re.findall(r'\\bigg\[(.*?)\\bigg\]', bb, re.S)
lines = []
for k, u in enumerate(us):
    t = re.sub(r'\\notag|\\\\|&', ' ', u)
    t = re.sub(r'\s+', '', t).replace(r'\,', '')
    terms = [x for x in re.split(r'(?=[+-])', t) if x]
    terms = [vpos(x).replace('2U', r'2\,U') for x in terms]
    rows = [''.join(terms[i:i + 2]) for i in range(0, len(terms), 2)]
    for j, r in enumerate(rows):
        head = (r'&+\Big[' if k else r'&\Big[') if j == 0 else r'&\quad'
        tail = r'\Big]\notag\\' if j == len(rows) - 1 else r'\notag\\'
        lines.append(head + r + tail)
lines[-1] = lines[-1][:-len(r'\notag\\')]
tex = '\n'.join(lines)
open('rho4_raw_generated.tex', 'w').write(tex + '\n')
# verification: parse generated text back and collect coefficients
def collect(text):
    text = text.replace(r'\v ', '').replace(r'\Big', '').replace(r'\quad', '')
    mons = te.parse('[' + prep(text) + ']')
    C = collections.Counter()
    for c, fac in mons:
        d = {f[1][0]: f[1][1] for f in fac}
        C[(d["ab'"], d['ac'], d['bd'], d['be'])] += c
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
src = collect('[' + '+'.join('[' + u + ']' for u in us) + ']')
gen = collect(tex)
fact = collect(r"2[U^{ab'}(x')U^{ac}(u)+U^{ab'}(w')U^{ac}(u)-2U^{ab'}(w')U^{ac}(w)][U^{bd}(x)U^{be}(z)-U^{bd}(z)U^{be}(y)]")
print('generated == source:', gen == src, '| factorised == source:', fact == src, '| #terms raw:', sum(len(re.findall(r'U\^\{ab', u)) for u in us))
