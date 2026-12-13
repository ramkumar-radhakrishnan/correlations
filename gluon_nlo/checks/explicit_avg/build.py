import re, sys
from xf import xf, eqbody, sig, nn
from quadtex import qtex
from combtex import OA, OB
from check import check

SRC = open(sys.argv[1]).read()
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

# ---------------------------------------------------------------- 7.1 equations
def eq_of(par):
    i = SRC.index(r"\paragraph{%s}" % par)
    j = SRC.index(r"\begin{align}", i) + len(r"\begin{align}")
    k = SRC.index(r"\end{align}", j)
    return SRC[j:k].strip("\n")

def partition(eq, colours):
    """split eq at the colour strings (in order); returns kernels list, asserts full coverage"""
    ks = []; pos = 0
    for c in colours:
        i = eq.index(c, pos); ks.append(eq[pos:i]); pos = i + len(c)
    rest = eq[pos:]
    assert "".join(x for pair in zip(ks, colours) for x in pair) + rest == eq
    return ks, rest

def lhs_avg(kernel, old, new):
    assert kernel.count(old) == 1, old
    return kernel.replace(old, new)

def strip_tail(k):
    k = k.rstrip()
    for t in [r"\times\notag\\", r"\times\,\notag\\", r"\times \notag\\", r"\notag\\", r"\times\,", r"\times"]:
        if k.endswith(t): k = k[:-len(t)].rstrip()
    return k

def nolabel(s): return re.sub(r"\\label\{[^}]*\}", "", s)

out = []
W = out.append
NL = "\n"

W(r"""\subsection{Average over a colour-singlet projectile}\label{subsec:finsinglet}
The finite terms are operators in the charges of the projectile. We average them over a colour-singlet projectile, as in
Sections~\ref{subsec:bfkl} and~\ref{subsec:jimwlk}. The projectile is invariant under global colour rotations, so that
$\langle\rho^{a}(\v u)\rangle=0$, and the averages of the symmetrised products of two and three charges are
\begin{align}
\Big\langle\frac{1}{2}\big\{\rho^{a}(\v u),\rho^{b}(\v v)\big\}\Big\rangle&=\frac{\delta^{ab}}{N_{c}^{2}-1}\,\big\langle\rho^{f}(\v u)\,\rho^{f}(\v v)\big\rangle\,,\label{eq:finn}\\
\big\langle\big\{\rho^{a}(\v u_{1})\,\rho^{b}(\v u_{2})\,\rho^{c}(\v u_{3})\big\}_{\rm sym}\big\rangle
&=\frac{N_{c}\,d^{abc}}{(N_{c}^{2}-4)(N_{c}^{2}-1)}\,d^{efg}\big\langle\big\{\rho^{e}(\v u_{1})\,\rho^{f}(\v u_{2})\,\rho^{g}(\v u_{3})\big\}_{\rm sym}\big\rangle\,,\label{eq:finsigma}
\end{align}
where $\{\rho^{a}(\v u_{1})\,\rho^{b}(\v u_{2})\,\rho^{c}(\v u_{3})\}_{\rm sym}$ is the sum of the six orderings of the three
charges divided by six. The part of the three-point function with $f^{abc}$ vanishes, since the symmetrised product is
symmetric in the colour indices. The function $d^{abc}\langle\{\rho^{a}\rho^{b}\rho^{c}\}_{\rm sym}\rangle$ is real,
totally symmetric in its arguments and odd under charge conjugation of the projectile.

In the cubic terms the charges are ordered. With Eq.~\eqref{eq:rhoalgebra}, an ordered product is the symmetrised product
plus contact terms. For a colour tensor $C^{abc}$,
\begin{align}\label{eq:finord}
C^{abc}\rho^{a}(\v u_{1})\rho^{b}(\v u_{2})\rho^{c}(\v u_{3})=\ &C^{abc}\{\rho^{a}(\v u_{1})\rho^{b}(\v u_{2})\rho^{c}(\v u_{3})\}_{\rm sym}\notag\\
&+\frac{i}{2}\,C^{abc}\Big[f^{abr}\delta^{(2)}(\v u_{1}-\v u_{2})\,\frac{1}{2}\{\rho^{r}(\v u_{1}),\rho^{c}(\v u_{3})\}\notag\\
&\quad+f^{bcr}\delta^{(2)}(\v u_{2}-\v u_{3})\,\frac{1}{2}\{\rho^{a}(\v u_{1}),\rho^{r}(\v u_{2})\}\notag\\
&\quad +f^{acr}\delta^{(2)}(\v u_{1}-\v u_{3})\,\frac{1}{2}\{\rho^{r}(\v u_{1}),\rho^{b}(\v u_{2})\}\Big]+\ldots\,,\notag\\
C^{abc}\rho^{a}(\v u_{1})\{\rho^{b}(\v u_{2}),\rho^{c}(\v u_{3})\}=\ &2C^{abc}\{\rho^{a}(\v u_{1})\rho^{b}(\v u_{2})\rho^{c}(\v u_{3})\}_{\rm sym}\notag\\
&+i\,C^{abc}\Big[f^{abr}\delta^{(2)}(\v u_{1}-\v u_{2})\,\frac{1}{2}\{\rho^{r}(\v u_{1}),\rho^{c}(\v u_{3})\}\notag\\
&\quad+f^{acr}\delta^{(2)}(\v u_{1}-\v u_{3})\,\frac{1}{2}\{\rho^{r}(\v u_{1}),\rho^{b}(\v u_{2})\}\Big]+\ldots\,,\notag\\
C^{abc}\{\rho^{a}(\v u_{1}),\rho^{b}(\v u_{2})\}\rho^{c}(\v u_{3})=\ &2C^{abc}\{\rho^{a}(\v u_{1})\rho^{b}(\v u_{2})\rho^{c}(\v u_{3})\}_{\rm sym}\notag\\
&+i\,C^{abc}\Big[f^{bcr}\delta^{(2)}(\v u_{2}-\v u_{3})\,\frac{1}{2}\{\rho^{a}(\v u_{1}),\rho^{r}(\v u_{2})\}\notag\\
&\quad+f^{acr}\delta^{(2)}(\v u_{1}-\v u_{3})\,\frac{1}{2}\{\rho^{r}(\v u_{1}),\rho^{b}(\v u_{2})\}\Big]+\ldots\,.
\end{align}
The dots stand for terms with all three points equal and a single charge, whose average vanishes. The $\delta$-functions
stand inside the transverse integrals, and set the two points equal also in the kernels and in the phases.

The Wilson lines are real orthogonal matrices in the adjoint representation, $U^{\dagger}(\v u)=U^{T}(\v u)$. We write
matrix products with the matrix indices outside a square bracket, $[U^{\dagger}(\v u)\,U(\v v)]^{ns}=U^{mn}(\v u)\,U^{ms}(\v v)$,
and use the adjoint generators $(T^{e})^{bc}=-if^{ebc}$, with the trace over adjoint indices. The structure constants that
stand in the prefactors of Section~\ref{subsec:finite_vee} are part of the colour operators, and are included in the
averaged colour factors below. We give the averaged terms in the order of Section~\ref{subsec:finite_vee}.

\subsubsection*{Terms cubic in the charges}
""")

# ---- I.II cubic
eq = eq_of("Group I, term II.")
c1 = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\rho^{b'}(\v x')\Big[f^{hbc}\,U^{ah}(\v w)\left\{\rho^{b}(\v x),\rho^{c}(\v y)\right\}\notag\\
&\quad -f^{abc}\,U^{bd}(\v x)\,U^{ce}(\v y)\left\{\rho^{d}(\v x),\rho^{e}(\v y)\right\}\Big]"""
(k1,), rest = partition(eq, [c1])
assert rest.startswith(r"+{\rm c.c.}\label{eq:fin3I2}")
k1 = lhs_avg(k1, r"\frac{d^{3}N^{\rm I.II}_{2b}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm I.II}_{2b}}{d^{3}k}\Big\rangle &")
W(r"\paragraph{Group I, term II.} With $R^{i}$ of Eq.~\eqref{eq:finR}," + NL + r"\begin{align}\label{eq:avg3I2}" + NL
  + k1 + colour_block(CUB['I2']) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)

# ---- I.III
eq = eq_of("Group I, term III.")
c1 = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\,U^{de}(\v x)\Big[U^{bc}(\v z)-U^{bc}(\v y)\Big]\rho^{b'}(\v x')\rho^{e}(\v x)\rho^{c}(\v y)"""
c2 = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\,U^{de}(\v x)\Big[U^{bc}(\v w)-U^{bc}(\v y)\Big]\rho^{b'}(\v x')\rho^{e}(\v x)\rho^{c}(\v y)"""
(k1, k2), rest = partition(eq, [c1, c2])
assert rest.startswith(r"+{\rm c.c.}")
k1 = lhs_avg(k1, r"\frac{d^{3}N^{\rm I.III}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm I.III}}{d^{3}k}\Big\rangle &")
k1 = lhs_avg(k1, r"\frac{ig^{4}\,f^{abd}}{8\pi^{5}}", r"\frac{ig^{4}}{8\pi^{5}}")
k2 = lhs_avg(k2, r"\frac{ig^{4}\,f^{abd}}{4\pi^{4}}", r"\frac{ig^{4}}{4\pi^{4}}")
k2 = k2.replace(r"\notag\\ &-\frac{1}{(2\pi)^{3}}", r"\notag\\" + NL + r"&-\frac{1}{(2\pi)^{3}}")
W(r"\paragraph{Group I, term III.}" + NL + r"\begin{align}\label{eq:avg3I3}" + NL
  + k1 + colour_block(CUB['I3z']) + r"\notag\\" + NL + k2.lstrip() + colour_block(CUB['I3w']) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)

W(r"""\paragraph{Group I, term IV, and Group III, term I.} These two terms cancel as operators,
Section~\ref{subsec:finite_vee}, and do not contribute to the average.
""")

# ---- I.V cubic
eq = eq_of("Group I, term V.")
c1 = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\rho^{b'}(\v x')\bigg[f^{adc}\,U^{db}(\v x)\,U^{ce}(\v z)\,\{\rho^{e}(\v y),\rho^{b}(\v y')\}\notag\\
&\quad -f^{abc}\,U^{cd}(\v y)\,U^{be}(\v y')\,\{\rho^{d}(\v y),\rho^{e}(\v y')\}\bigg]"""
(k1,), rest = partition(eq, [c1])
k1 = lhs_avg(k1, r"\frac{d^{3}N^{\rm I.V}_{1}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm I.V}_{1}}{d^{3}k}\Big\rangle &")
W(r"\paragraph{Group I, term V.}" + NL + r"\begin{align}\label{eq:avg3I5}" + NL
  + k1 + colour_block(CUB['I5']) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)

# ---- II.I cubic
eq = eq_of("Group II, term I.")
c1 = r"""&\Bigg[U^{ac'}(\v w')\,\{\rho^{c'}(\v x'),\rho^{b}(\v y)\}-U^{c'b}(\v z)\,U^{ad'}(\v x')\,U^{c'e'}(\v y)\,\{\rho^{d'}(\v x'),\rho^{e'}(\v y)\}\Bigg]\notag\\
&\quad \times\Bigg[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Bigg]"""
c2 = r"""&\Bigg[f^{c'bd'}\,U^{ac'}(\v w')\,\rho^{d'}(\v x)-f^{ac'd'}\,U^{c'b}(\v z)\,U^{d'e'}(\v x)\,\rho^{e'}(\v x)\Bigg]\Bigg[U^{ac}(\v w)\,\{\rho^{c}(\v x'),\rho^{b}(\v y)\}\notag\\
&\quad -U^{cb}(\v z)\,U^{ad}(\v x')\,U^{ce}(\v y)\,\{\rho^{d}(\v x'),\rho^{e}(\v y)\}\Bigg]"""
(k1, k2), rest = partition(eq, [c1, c2])
k1 = strip_tail(lhs_avg(k1, r"\frac{d^{3}N^{\rm II.I}_{1a}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm II.I}_{1a}}{d^{3}k}\Big\rangle &")) + r"\notag\\" + NL
k2 = nolabel(k2)
k2 = strip_tail(lhs_avg(k2, r"\frac{d^{3}N^{\rm II.I}_{1b}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm II.I}_{1b}}{d^{3}k}\Big\rangle &")) + r"\notag\\" + NL
W(r"\paragraph{Group II, term I.} The cubic parts give" + NL + r"\begin{align}" + NL
  + k1 + colour_block(CUB['II1a']) + r"\label{eq:avg3II1a}\\" + NL + k2.lstrip() + colour_block(CUB['II1b']) + r"\label{eq:avg3II1b}" + NL + r"\end{align}" + NL)

# ---- III.II
eq = eq_of("Group III, term II.")
c1 = r"""&\Bigg[U^{c'd'}(\v y)\,U^{ab'}(\v x')\,U^{c'b}(\v z)\,\rho^{d'}(\v y)\rho^{b'}(\v x')-U^{ab'}(\v x')\,\rho^{b}(\v y)\rho^{b'}(\v x')\Bigg]\Bigg[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)\notag\\
&\quad -f^{acd}\, U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Bigg]"""
(k1,), rest = partition(eq, [c1])
k1 = strip_tail(lhs_avg(k1, r"\frac{d^{3}N^{\rm III.II}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm III.II}}{d^{3}k}\Big\rangle &")) + r"\notag\\" + NL
W(r"\paragraph{Group III, term II.}" + NL + r"\begin{align}\label{eq:avg3III2}" + NL
  + k1 + colour_block(CUB['III2']) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)

# ---- III.III, III.V, III.VI cubic (common kernel)
KY = r"""&\times\bigg\{\bigg[\frac{1}{p^{+}+k^{+}}\Big[\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x'-\v y')\,\mathcal{K}(\v y-\v w)\cdot\mathcal{K}(\v x-\v z)\notag\\
&\qquad -\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x-\v z)\,\mathcal{K}(\v x'-\v y')\cdot\mathcal{K}(\v y-\v w)\Big]\notag\\
&\quad-\Big[\frac{k^{+}}{p^{+}\,(p^{+}+k^{+})}\Big]_{+}\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x-\v z)\,\mathcal{K}(\v x'-\v y')\cdot\mathcal{K}(\v y-\v w)\notag\\
&\quad-\frac{1}{k^{+}}\,\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v y-\v w)\,\mathcal{K}(\v x-\v z)\cdot\mathcal{K}(\v x'-\v y')\bigg]"""
KZ = r"""&+\frac{1}{k^{+}}\,\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v y-\v w)\,\mathcal{K}(\v x-\v z)\cdot\mathcal{K}(\v x'-\v z)"""
def grp3(par, name, num, fs, yk, zk, lab, intro=""):
    eq = eq_of(par)
    head = eq[:eq.index(r"\notag\\") + len(r"\notag\\")]
    head = lhs_avg(head, r"\frac{d^{3}N^{%s}}{d^{3}k} &" % name, r"\Big\langle\frac{d^{3}N^{%s}}{d^{3}k}\Big\rangle &" % name)
    head = lhs_avg(head, r"\frac{ig^{4}\,%s}{%s}" % (fs, num), r"\frac{ig^{4}}{%s}" % num)
    W(r"\paragraph{%s}%s" % (par, intro) + NL + r"\begin{align}\label{%s}" % lab + NL + head + NL + KY + r"\notag\\" + NL
      + colour_block(CUB[yk], lead=r"&\qquad\times\bigg\{") + r"\notag\\" + NL
      + KZ + r"\notag\\" + NL + colour_block(CUB[zk], lead=r"&\qquad\times\bigg\{", tail=r"\bigg\}\bigg\}+{\rm c.c.}") + NL + r"\end{align}" + NL)
grp3("Group III, term III.", r"\rm III.III}_{1", r"8\pi^{4}", r"f^{c'd'a}", 'III3y', 'III3z', 'eq:avg3III3', " The cubic part gives")
grp3("Group III, term V.", r"\rm III.V", r"4\pi^{4}", r"f^{c'ca}", 'III5y', 'III5z', 'eq:avg3III5')
grp3("Group III, term VI.", r"\rm III.VI", r"4\pi^{4}", r"f^{c'd'a}", 'III6y', 'III6z', 'eq:avg3III6')

W(r"""\subsubsection*{Terms quadratic in the charges}
""")
def quad_para(par, start_old, start_new, colour, qkey, lab, intro="", cc=True):
    eq = par
    (k1,), rest = partition(eq, [colour])
    k1 = strip_tail(lhs_avg(k1, start_old, start_new)) + r"\notag\\" + NL
    return k1 + colour_block(QU[qkey], lead=r"&\times\bigg\{", tail=r"\bigg\}") + (r"+{\rm c.c.}" if cc else "")

# I.II quadratic: the second paragraph with that title
i = SRC.index(r"\subsubsection*{Terms quadratic in the charges}")
def eq_after(par):
    a = SRC.index(r"\paragraph{%s}" % par, i); j = SRC.index(r"\begin{align}", a) + len(r"\begin{align}"); k = SRC.index(r"\end{align}", j)
    return SRC[j:k].strip("\n")
eq = eq_after("Group I, term II.")
col = r"""& \times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\Big[U^{ab}(\v w)-U^{ab}(\v x)\Big]\rho^{b'}(\v x')\,\rho^{b}(\v x)"""
W(r"\paragraph{Group I, term II.}" + NL + r"\begin{align}\label{eq:avg2I2}" + NL
  + quad_para(eq, r"\frac{d^{3}N^{\rm I.II}_{1}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm I.II}_{1}}{d^{3}k}\Big\rangle &", col, 'qI2', '') + NL + r"\end{align}" + NL)

eq = eq_after("Group I, term V.")
cA = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\Big[-f^{adc}\,f^{fbe}\,U^{db}(\v x)\,U^{ce}(\v z)+N_{c}\,U^{af}(\v y)\Big]\rho^{b'}(\v x')\,\rho^{f}(\v y)"""
cB = r"""&\times\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\Big[U^{af}(\v y)-U^{af}(\v x)\Big]\rho^{b'}(\v x')\,\rho^{f}(\v y)"""
(kA, kB), rest = partition(eq, [cA, cB])
assert rest.startswith(r"+{\rm c.c.}")
kA = strip_tail(lhs_avg(kA, r"\frac{d^{3}N^{\rm I.V}_{2}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm I.V}_{2}}{d^{3}k}\Big\rangle &")) + r"\notag\\" + NL
kB = strip_tail(kB.lstrip().lstrip(r"\notag\\").lstrip()) + r"\notag\\" + NL
W(r"\paragraph{Group I, term V.} With $\xi=p^{+}/k^{+}$," + NL + r"\begin{align}\label{eq:avg2I5}" + NL
  + kA + colour_block(QU['qI5a']) + r"\notag\\" + NL + kB + colour_block(QU['qI5b']) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)

# II.I quadratic: five kernels, one colour factor
CII = r"""\times\Bigg[f^{c'bd'}\,f^{cbd}\, U^{ac'}(\v w')\,U^{ac}(\v w)\,\rho^{d'}(\v x')\rho^{d}(\v x)\notag\\
&\quad - f^{c'bd'}\,f^{acd}\,U^{ac'}(\v w')\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{d'}(\v x')\rho^{e}(\v x)\notag\\& -f^{ac'd'}\,f^{cbd}\,U^{ac}(\v w)\,U^{c'b}(\v z)\,U^{d'e'}(\v x')\,\rho^{e'}(\v x')\,\rho^{d}(\v x)\notag\\
&\quad +N_{c}\,U^{de'}(\v x')\,U^{de}(\v x)\,\rho^{e'}(\v x')\,\rho^{e}(\v x)\Bigg]"""
eqs = eq_after("Group II, term I.")
PH = r"e^{-i\v k\cdot(\v w-\v w')}\,"
pieces = eqs.split(CII)
assert len(pieces) == 6, len(pieces)
kers = []
for n_, (pc, sgn) in enumerate(zip(pieces[:5], ["+", "-", "+", "+", "-"])):
    body = pc[pc.index(PH) + len(PH):]
    body = body.strip()
    if body.startswith(r"\notag\\"): body = body[len(r"\notag\\"):].strip()
    body = re.sub(r"^&\s*(\\quad)?\s*", "", body)
    body = body.rstrip()
    if body.endswith("&"): body = body[:-1].rstrip()
    if body.endswith(r"\notag\\"): body = body[:-len(r"\notag\\")].rstrip()
    if n_ == 4: body = r"\frac{1}{2}\," + body
    kers.append("&" + ("" if n_ == 0 else sgn) + body)
assert pieces[5].strip().startswith(r"\label{eq:fin2II1e}")
W(r"""\paragraph{Group II, term I.} The five kernels of the quadratic part have the same colour operator. Their sum gives
\begin{align}\label{eq:avg2II1}
\Big\langle\sum_{j=a}^{e}\frac{d^{3}N^{\rm II.I}_{2j}}{d^{3}k}\Big\rangle&=\frac{1}{(2\pi)^{3}}\,\frac{g^{4}}{8\pi^{5}}\,\frac{1}{k^{+}}\int_{\v z,\v w,\v w',\v x,\v x'}e^{-i\v k\cdot(\v w-\v w')}\notag\\
&\times\Bigg\{\notag\\""" + NL + (r"\notag\\" + NL).join(kers) + r"\Bigg\}\notag\\" + NL
  + colour_block(QU['qII1'], lead=r"&\times\bigg\{", tail=r"\bigg\}") + NL + r"\end{align}" + NL
  + r"The singularities of the separate kernels on the surfaces named in Section~\ref{subsec:finite_vee} cancel in the sum in curly brackets." + NL)

# II.IV
eq = eq_after("Group II, term IV.")
cA = r"""\times\Big[U^{ce'}(\v y') - U^{ce'}(\v x')\Big]\Big[U^{ce}(\v y)\notag\\
&\quad - U^{ce}(\v x)\Big]\rho^{e'}(\v x')\rho^{e}(\v x)"""
cB = r"""\Big[U^{ce'}(\v z)-U^{ce'}(\v x')\Big]\Big[U^{ce}(\v z)\notag\\
&\quad -U^{ce}(\v x)\Big]\rho^{e'}(\v x')\rho^{e}(\v x)"""
(kA, kB), rest = partition(eq, [cA, cB])
kA = lhs_avg(kA, r"\frac{d^{3}N^{\rm II.IV}_{\rm fin}}{d^{3}k}= &", r"\Big\langle\frac{d^{3}N^{\rm II.IV}_{\rm fin}}{d^{3}k}\Big\rangle= &")
kA = kA.rstrip() + r"\notag\\" + NL
kB = kB.strip()
if kB.startswith(r"\notag\\"): kB = kB[len(r"\notag\\"):].strip()
kB = kB.rstrip() + r"\notag\\" + NL
W(r"\paragraph{Group II, term IV.}" + NL + r"\begin{align}\label{eq:avg2II4}" + NL
  + kA + r"&\qquad\times" + QU['qII4y'] + r"\notag\\" + NL + kB + r"&\qquad\times" + QU['qII4z'] + NL + r"\end{align}" + NL)

# III.III quadratic: four pieces
eq = eq_after("Group III, term III.")
LY = r"""\Big[f^{c'd'a}\,U^{c'e'}(\v y')\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\,U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\Big]"""
LZ = r"""\Big[f^{c'd'a}\,U^{c'e'}(\v z)\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\,U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\Big]"""
LZ2 = r"""\left[f^{c'd'a}\,U^{c'e'}(\v z)\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\, U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\right]"""
F2s = r"""\Big[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Big]"""
F2s2 = r"""\left[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x) -f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\right]"""
segs, rest = partition(eq, [LY, F2s, LY, F2s, LY, LZ, F2s, LZ2, F2s2])
assert rest.startswith(r"+{\rm c.c.}")
def clean_tail(k):
    k = k.rstrip()
    for t in [r"\notag\\&\times", r"\notag\\" + "\n" + r"&\times", r"&\times", r"\times"]:
        if k.endswith(t): k = k[:-len(t)].rstrip()
    return k
def clean_head(k):
    k = k.strip()
    if k.startswith(r"\notag\\"): k = k[len(r"\notag\\"):].strip()
    return k
p1 = lhs_avg(clean_tail(segs[0]), r"\frac{d^{3}N^{\rm III.III}_{2}}{d^{3}k} &", r"\Big\langle\frac{d^{3}N^{\rm III.III}_{2}}{d^{3}k}\Big\rangle &")
assert re.sub(r"\\notag|\\\\|&|\\times|\s","",segs[1])=="", repr(segs[1])
p2 = clean_tail(clean_head(segs[2]))
p3a = clean_tail(clean_head(segs[4]))
p3b = clean_tail(clean_head(segs[5]))
p4 = clean_tail(clean_head(segs[7]))
# p3a opens "\times\bigg\{\Big[...\Big]" ; p3b is "\notag\\ -\Big[...\Big]"
yb = r"&\times\bigg\{"; tb = r"\bigg\}"
W(r"\paragraph{Group III, term III.} The quadratic part gives" + NL + r"\begin{align}\label{eq:avg2III3}" + NL
  + p1 + r"\notag\\" + NL + colour_block(QU['qIII3y'], lead=yb, tail=tb) + r"\notag\\" + NL
  + p2 + r"\notag\\" + NL + colour_block(QU['qIII3y'], lead=yb, tail=tb) + r"\notag\\" + NL
  + p3a + r"\notag\\" + NL + colour_block(QU['qIII3y'], lead=r"&\qquad\times\bigg\{", tail=tb) + r"\notag\\" + NL
  + p3b + r"\notag\\" + NL + colour_block(QU['qIII3z'], lead=r"&\qquad\times\bigg\{", tail=tb + r"\bigg\}") + r"\notag\\" + NL
  + p4 + r"\notag\\" + NL + colour_block(QU['qIII3z'], lead=yb, tail=tb + r"+{\rm c.c.}") + NL + r"\end{align}" + NL)
open('pieces3.txt', 'w').write("\n=====P3A\n" + p3a + "\n=====P3B\n" + p3b + "\n=====SEG3\n" + segs[3] + "\n=====SEG6\n" + segs[6])

# ---------------------------------------------------------------- 7.3
KA = eq_of("Group II, term I.")
kA_start = KA.index(r"e^{-i\v k\cdot(\v w-\v w')}") + len(r"e^{-i\v k\cdot(\v w-\v w')}\,")
kA_end = KA.index(r"&\Bigg[U^{ac'}(\v w')")
kerA = strip_tail(KA[kA_start:kA_end].strip())
kerA = re.sub(r"^\\notag\\\\\s*&\s*\\quad\s*\\times", "", kerA).strip()
OAop = r"""&\times\bigg\{\Big[\big[U^{ap}(\v w')-U^{ap}(\v x')\big]\big\{\rho^{p}(\v x'),\rho^{b}(\v y)\big\}\notag\\
&\qquad+i\,\delta^{(2)}(\v x'-\v y)\,f^{ac'h}\,U^{hg}(\v x')\big[U^{c'b}(\v x')-U^{c'b}(\v z)\big]\rho^{g}(\v x')\Big]\notag\\
&\qquad\times\Big[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Big]\bigg\}+{\rm c.c.}"""
def OBop(V):
    return (r"""&\times\bigg\{f^{c'd'a}\big[U^{c'p}(\v %s)-U^{c'p}(\v x')\big]\rho^{p}(\v x')
\Big[\big[U^{ac}(\v w)-U^{ac}(\v y)\big]\big[U^{d'b}(\v z)-U^{d'b}(\v x)\big]\big\{\rho^{c}(\v y),\rho^{b}(\v x)\big\}\notag\\
&\qquad+i\,\delta^{(2)}(\v y-\v x)\Big(f^{deg}\,U^{ad}(\v w)\,U^{d'e}(\v x)-f^{dbg}\,U^{ad}(\v x)\,U^{d'b}(\v z)\Big)\rho^{g}(\v x)\Big]\bigg\}""" % V)
headA = r"""-\frac{1}{(2\pi)^{3}}\,\frac{ig^{4}}{16\pi^{5}}\,\frac{1}{k^{+}}\int_{\v x,\v y,\v z,\v w,\v x',\v w'} e^{-i\v k\cdot(\v w-\v w')}\,"""
headB = r"""\frac{1}{(2\pi)^{3}}\,\frac{ig^{4}}{8\pi^{4}}\,\frac{1}{k^{+}}\int_{0}^{\infty}\frac{dp^{+}}{2\pi}\notag\\
&\quad\times\int_{\v w,\v x',\v y',\v z,\v y,\v x}e^{-i\v k\cdot(\v w-\v y')}\,e^{-i\v k\cdot(\v z-\v y')\frac{p^{+}}{k^{+}}}"""
NA = r"\frac{d^{3}N^{\rm II.I+III.II}}{d^{3}k}"
NB = r"\frac{d^{3}N^{\rm III.III+III.V+III.VI}}{d^{3}k}"
W(r"""\subsection{The finite cross section}\label{subsec:finsum}
We now add the finite terms. Terms with the same phase, the same longitudinal integral and the same kernel can be added
at the level of the colour operators. Group I, term IV and Group III, term I cancel. There are two further sets.

\paragraph{Group II, term I, and Group III, term II.} The kernel of Eq.~\eqref{eq:fin3III2} is that of
Eq.~\eqref{eq:fin3II1a} with twice the prefactor, and Eq.~\eqref{eq:fin3II1b} is the complex conjugate of
Eq.~\eqref{eq:fin3II1a}. With Eq.~\eqref{eq:rhoalgebra} and $f^{ac'h}U^{c'b}(\v u)U^{hg}(\v u)=U^{ap}(\v u)f^{pbg}$, the terms
with the three Wilson lines $U(\v z)U(\v x')U(\v y)$ cancel, and the cubic part of Group II, term I and Group III, term II is
\begin{align}\label{eq:finOA}
""" + NA + r"&=" + headA + r"\notag\\" + NL + "&" + r"\quad\times" + kerA + r"\notag\\" + NL + OAop + NL + r"\end{align}" + NL
  + r"Its average over the colour singlet projectile is" + NL + r"\begin{align}\label{eq:finOAavg}" + NL
  + r"\Big\langle" + NA + r"\Big\rangle&=" + headA + r"\notag\\" + NL + "&" + r"\quad\times" + kerA + r"\notag\\" + NL
  + colour_block(OAv) + r"+{\rm c.c.}" + NL + r"\end{align}" + NL)
W(r"""The term with $U(\v w)$ in the last bracket of Eq.~\eqref{eq:finOA} does not contribute to the symmetrised part, since
$f^{cbd}d^{pbd}=0$.

\paragraph{Group III, terms III, V and VI.} The cubic part of Group III, term III, Eq.~\eqref{eq:fin3III3}, and terms V
and VI, Eqs.~\eqref{eq:fin3III5} and~\eqref{eq:fin3III6}, have the same longitudinal integral and the same kernel, and term V
and VI have twice the prefactor of term III. With Eq.~\eqref{eq:rhoalgebra}, their sum is
\begin{align}\label{eq:finOB}
""" + NB + r"&=" + headB + r"\notag\\" + NL + KY + r"\notag\\" + NL + OBop("y'").replace(r"&\times\bigg\{", r"&\qquad\times\bigg\{") + r"\notag\\" + NL
  + KZ + r"\notag\\" + NL + OBop("z").replace(r"&\times\bigg\{", r"&\qquad\times\bigg\{") + r"\bigg\}+{\rm c.c.}" + NL + r"\end{align}" + NL
  + r"The cubic part of each colour operator is a product of three differences of Wilson lines. Its average over the colour singlet projectile is" + NL
  + r"\begin{align}\label{eq:finOBavg}" + NL + r"\Big\langle" + NB + r"\Big\rangle&=" + headB + r"\notag\\" + NL + KY + r"\notag\\" + NL
  + colour_block(OBy, lead=r"&\qquad\times\bigg\{") + r"\notag\\" + NL + KZ + r"\notag\\" + NL
  + colour_block(OBz, lead=r"&\qquad\times\bigg\{", tail=r"\bigg\}\bigg\}+{\rm c.c.}") + NL + r"\end{align}" + NL)
W(r"""\paragraph{The finite part.} No other terms combine. The finite part of the cross section, averaged over a colour singlet
projectile, is the sum of the terms cubic in the charges, Eqs.~\eqref{eq:avg3I2}, \eqref{eq:avg3I3}, \eqref{eq:avg3I5},
\eqref{eq:finOAavg} and~\eqref{eq:finOBavg}, and of the terms quadratic in the charges, Eqs.~\eqref{eq:avg2I2},
\eqref{eq:avg2I5}, \eqref{eq:avg2II1}, \eqref{eq:avg2II4} and~\eqref{eq:avg2III3}.

\paragraph{Structure of the result.} The averaged finite part splits into two pieces. The first contains the terms
proportional to $d^{abc}\langle\{\rho^{a}\rho^{b}\rho^{c}\}_{\rm sym}\rangle$, from the symmetrised part of the cubic terms.
Each is the product of this three-point function of the projectile, which is odd under charge conjugation, and a
contraction $f^{hmn}d^{hst}$ of Wilson lines, which changes sign when the fundamental Wilson lines are replaced by their
complex conjugates and is the odderon structure of the target. These terms are odd under $\v k\to-\v k$ and are present
only for $N_{c}\geq3$. The second piece contains the quadratic terms and the contact terms of the cubic terms. It is written
with the two-point function $\langle\rho^{f}(\v x)\,\rho^{f}(\v y)\rangle$ of the leading order and traces with $T^{e}$,
and is even in $\v k$.

\endgroup
""")
txt = "".join(out)
def mv(m): return "&" + m.group(1).rstrip() + "="
txt = re.sub(r"(?m)^(\\Big\\langle\\frac\{d.*?\\Big\\rangle|\\Big\\langle\\sum.*?\\Big\\rangle)\s*&\s*=\s*", mv, txt)
txt = re.sub(r"(?m)^(\\frac\{d\^\{3\}N\^\{\\rm II\.I\+III\.II\}\}\{d\^\{3\}k\}|\\frac\{d\^\{3\}N\^\{\\rm III\.III\+III\.V\+III\.VI\}\}\{d\^\{3\}k\})\s*&\s*=\s*", mv, txt)
txt = re.sub(r"(?m)^(\\Big\\langle\\frac\{d.*?\\Big\\rangle)=\s*&\s*", mv, txt)
open('new_7273.tex', 'w').write(txt)
for k, e, sc in report: print("%-6s err %.1e scale %.1e" % (k, e, sc))
