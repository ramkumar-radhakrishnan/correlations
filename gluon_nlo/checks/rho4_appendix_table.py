"""Collect the four-Wilson-line quartic terms of 4rho.tex (block L75) in canonical order
U^{ab'}(p) U^{ac}(q) U^{bd}(r) U^{be}(s) and compare with the simplified form (L81)."""
import re, collections
import texeval as te, usertex
exec(open('rho4_appendix_check.py').read().split("nU = lambda")[0])
def coeffs(l):
    bb = blocks[l]
    us = re.findall(r'\\bigg\[(.*?)\\bigg\]', bb, re.S)
    mons = te.parse('[' + '+'.join('[' + prep(u) + ']' for u in us) + ']')
    C = collections.Counter()
    for c, fac in mons:
        d = {}
        for f in fac:
            assert f[0] == 'U'
            d[f[1][0].replace(' ', '')] = f[1][1]
        key = (d["ab'"], d['ac'], d['bd'], d['be'])
        C[key] += c
    return {k: v for k, v in C.items() if abs(v) > 1e-12}
c75, c81 = coeffs(75), coeffs(81)
print('L75 collected:'); [print('  ', k, v) for k, v in sorted(c75.items())]
print('L81          :'); [print('  ', k, v) for k, v in sorted(c81.items())]
print('equal:', c75 == c81)
