import re, sys
from xf import xf, eqbody, sig, nn
from quadtex import qtex
from combtex import OA, OB
from check import check
OLD = open('old_fin.tex').read()          # holds the verified averaged colour factors
TOL = 1e-12
report = []

def chk(key, tex):
    e, sc = check(key, tex)
    report.append((key, e, sc))
    assert e < TOL * max(1, sc), (key, e, sc)
    return tex

# ---------------------------------------------------------------- averaged colour factors
def split_lines(s):
    # one Wilson-line trace with D (now f d) per line, and the projectile factors on lines of their own
    s = s.replace(r"\}+{\rm Tr}\{T^{h}", r"\}\notag\\" + "\n" + r"&\quad +{\rm Tr}\{T^{h}")
    s = s.replace(r"\}-{\rm Tr}\{T^{h}", r"\}\notag\\" + "\n" + r"&\quad -{\rm Tr}\{T^{h}")
    return s

def avg_cubic(label, key):
    b = eqbody(OLD, label)
    b = xf(split_lines(b))
    chk(key, b)
    b = b.replace(r"_{\rm sym}\big\rangle\Big[", r"_{\rm sym}\big\rangle\notag\\" + "\n" + r"&\quad \times\Big[")
    b = re.sub(r"(\\delta\^\{\(2\)\}\([^)]*\)\\,\\big\\langle[^$]*?\\big\\rangle)\\Big\[",
               lambda m: m.group(1) + r"\notag\\" + "\n" + r"&\qquad\times\Big[", b)
    chk(key, b)
    return b

def indent(b, ind=r"&\qquad "):
    out = []
    for ln in b.strip().split("\n"):
        ln = ln.strip()
        if ln.startswith("&"): ln = ln[1:].lstrip()
        out.append(ind + ln)
    return "\n".join(out)

def colour_block(b, lead=r"&\times\bigg\{", tail=r"\bigg\}"):
    return lead + r"\notag\\" + "\n" + indent(b) + tail

CUB = {k: avg_cubic(l, k) for l, k in [
    ('eq:avg3I2', 'I2'), ('eq:avg3I3z', 'I3z'), ('eq:avg3I3w', 'I3w'), ('eq:avg3I5', 'I5'),
    ('eq:avg3II1a', 'II1a'), ('eq:avg3II1b', 'II1b'), ('eq:avg3III2', 'III2'),
    ('eq:avg3III3y', 'III3y'), ('eq:avg3III3z', 'III3z'), ('eq:avg3III5y', 'III5y'),
    ('eq:avg3III5z', 'III5z'), ('eq:avg3III6y', 'III6y'), ('eq:avg3III6z', 'III6z')]}
QU = {k: chk(k, qtex(k)) for k in ['qI2', 'qI5a', 'qI5b', 'qII1', 'qII4y', 'qII4z', 'qIII3y', 'qIII3z']}
QU['qII1'] = chk('qII1', qtex('qII1', sep=r"\notag\\" + "\n" + "&"))
OAv = chk('OA', OA()); OBy = chk('OBy', OB("y'")); OBz = chk('OBz', OB('z'))
