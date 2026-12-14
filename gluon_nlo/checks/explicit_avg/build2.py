"""Section 7 of draft_2.tex: insert an averaged equation after every group term, move the averaging
rules into the introduction, and add the subsection with the sum of the finite terms.
usage: python3 build2.py draft_2_in.tex draft_2_out.tex"""
import re, sys
import avgs
from avgs import CUB, QU, OAv, OBy, OBz, chk, indent, colour_block

TXT = open(sys.argv[1]).read()
NL = "\n"
A0 = TXT.index(r"\section{Finite terms}")
A1 = TXT.index(r"\section{Concluding remarks}")
SEC = TXT[A0:A1]

def rx(p):
    """regex for p that tolerates any whitespace between characters"""
    p = p.replace(r"\notag", "").replace("\\\\", "").replace("&", "").replace(r"\,", "")
    return r"(?:\s|\\notag|\\\\|&|\\,)*".join(re.escape(c) for c in p if not c.isspace())

def rep1(s, old, new):
    m = list(re.finditer(rx(old), s))
    assert len(m) == 1, (len(m), old[:90])
    return s[:m[0].start()] + new + s[m[0].end():]

# ------------------------------------------------------------------ corrections in 7.1
SEC = rep1(SEC, r"""\Big]-\frac{1}{2}(\v x-\v z)\cdot\mathcal{K}(\v y'-\v z)\,\mathcal{K}(\v x-\v w)\cdot\mathcal{K}(\v x'-\v y')\notag \\ & -\frac{1}{k^{+}}\Big[(\v x-\v z)\cdot\mathcal{K}(\v y'-\v z)\,\mathcal{K}(\v z-\v w)\cdot\mathcal{K}(\v x'-\v y')+(\v x-\v w)""",
r"""\Big]\notag \\ & -\frac{1}{k^{+}}\Big[(\v x-\v z)\cdot\mathcal{K}(\v y'-\v z)\,\mathcal{K}(\v z-\v w)\cdot\mathcal{K}(\v x'-\v y')\notag\\
&-\frac{1}{2}(\v x-\v z)\cdot\mathcal{K}(\v y'-\v z)\,\mathcal{K}(\v x-\v w)\cdot\mathcal{K}(\v x'-\v y')+(\v x-\v w)""")
SEC = SEC.replace("valenec", "valence").replace("five kernals with same colour operator", "five kernels with the same colour operator,")
SEC = rep1(SEC, r"""We therefore
take both limits in the finite terms, $\Lambda\to0$ in the $p^{+}$ integrals of Groups I and III and in the upper limit $k^{+}/(k^{+}+\Lambda)\to1$ of the $\xi$ integral of Group II.IV, and $\vee\to\infty$ in the upper limit $\vee-k^{+}$ of
the $p^{+}$ integrals of Group III and in the lower limit $k^{+}/\vee\to0$ of the $\xi$ integral of Group II.IV.""",
r"""We therefore
take both limits in the finite terms, $\Lambda\to0$ in the lower limit of all $p^{+}$ integrals, and $\vee\to\infty$ in the upper limit $\vee-k^{+}$ of
the $p^{+}$ integrals of Group II, term IV and of Group III.""")
SEC = rep1(SEC, r"""average them over a colour singlet projectile.""",
           r"""average each of them over a colour singlet projectile, and add them.""")

# ------------------------------------------------------------------ averaging rules in the introduction
INTRO_AVG = r"""
\paragraph{Average over a colour singlet projectile.} The finite terms are operators in the charges of the projectile. We
average them over a colour singlet projectile, as in Sections~\ref{subsec:bfkl} and~\ref{subsec:jimwlk}. The projectile is
invariant under global colour rotations, so that $\langle\rho^{a}(\v u)\rangle=0$, and the averages of the symmetrised products
of two and three charges are
\begin{align}
\Big\langle\frac{1}{2}\big\{\rho^{a}(\v u),\rho^{b}(\v v)\big\}\Big\rangle&=\frac{\delta^{ab}}{N_{c}^{2}-1}\,\big\langle\rho^{f}(\v u)\,\rho^{f}(\v v)\big\rangle\,,\label{eq:finn}\\
\big\langle\big\{\rho^{a}(\v u_{1})\,\rho^{b}(\v u_{2})\,\rho^{c}(\v u_{3})\big\}_{\rm sym}\big\rangle
&=\frac{N_{c}\,d^{abc}}{(N_{c}^{2}-4)(N_{c}^{2}-1)}\,d^{efg}\big\langle\big\{\rho^{e}(\v u_{1})\,\rho^{f}(\v u_{2})\,\rho^{g}(\v u_{3})\big\}_{\rm sym}\big\rangle\,,\label{eq:finsigma}
\end{align}
where $\{\rho^{a}(\v u_{1})\,\rho^{b}(\v u_{2})\,\rho^{c}(\v u_{3})\}_{\rm sym}$ is the sum of the six orderings of the three
charges divided by six. The part of the three point function with $f^{abc}$ vanishes, since the symmetrised product is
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
stand in the prefactors of the finite terms are part of their colour operators, and are included in the averaged colour
factors. After each finite term we give its average, which we denote by $\langle\ \rangle$.

"""
i = SEC.index(r"\subsection{Finite terms for $\Lambda\to0$ and $\vee\to\infty$}")
SEC = SEC[:i] + INTRO_AVG.lstrip("\n") + SEC[i:]

# remove the old subsection 7.2 stub
i = SEC.index(r"\subsection{Average over a colour singlet projectile}")
SEC = SEC[:i].rstrip() + NL + NL

# ------------------------------------------------------------------ helpers on equations
def eq_span(label):
    a = SEC.index(r"\label{%s}" % label)
    b0 = SEC.rindex(r"\begin{align}", 0, a)
    e = SEC.index(r"\end{align}", a)
    return b0, a + len(r"\label{%s}" % label), e          # body = SEC[bodystart:e]

def body(label):
    _, s, e = eq_span(label)
    return SEC[s:e]

def partition(eq, pats):
    ks, cs, pos = [], [], 0
    for p in pats:
        m = re.compile(rx(p)).search(eq, pos)
        assert m, p[:80]
        ks.append(eq[pos:m.start()]); cs.append(m.group(0)); pos = m.end()
    rest = eq[pos:]
    assert "".join(x for pr in zip(ks, cs) for x in pr) + rest == eq
    return ks, rest

TAILS = [r"\notag\\", r"\notag \\", "&", r"\times", r"\,", r"\quad"]
def ctail(k):
    k = k.rstrip()
    ch = True
    while ch:
        ch = False
        for t in TAILS:
            if k.endswith(t): k = k[:-len(t)].rstrip(); ch = True
    return k

def chead(k):
    k = k.strip()
    ch = True
    while ch:
        ch = False
        for t in [r"\notag\\", r"\notag \\", r"\,"]:
            if k.startswith(t): k = k[len(t):].lstrip(); ch = True
    return k

def lhs(k, name):
    old = r"\frac{d^{3}N^{\rm %s}}{d^{3}k}" % name
    k = k.lstrip()
    assert k.startswith(old), (name, k[:80])
    k = k[len(old):].lstrip()
    if k.startswith("&"): k = k[1:].lstrip()
    assert k.startswith("="), k[:40]
    k = k[1:].lstrip()
    if k.startswith("&"): k = k[1:].lstrip()
    return r"&\Big\langle\frac{d^{3}N^{\rm %s}}{d^{3}k}\Big\rangle=" % name + k

def nof(k, old, new):
    m = list(re.finditer(rx(old), k)); assert len(m) == 1, old
    return k[:m[0].start()] + new + k[m[0].end():]

def cblock(avg, lead=r"&\times\bigg\{", tail=r"\bigg\}"):
    return colour_block(avg, lead=lead, tail=tail)

def averaged(label, newlabel, name, pats, avg_list, pref=(), cc=True, end=""):
    ks, rest = partition(body(label), pats)
    ks[0] = lhs(ks[0], name)
    for o, n in pref:
        done = False
        for j in range(len(ks)):
            if len(re.findall(rx(o), ks[j])) == 1: ks[j] = nof(ks[j], o, n); done = True; break
        assert done, o
    out = r"\begin{align}\label{%s}" % newlabel + NL
    for j, (k, a) in enumerate(zip(ks, avg_list)):
        k = ctail(k if j == 0 else chead(k))
        if j > 0: k = "&" + k if not k.startswith("&") else k
        out += k + r"\notag\\" + NL + cblock(a) + (r"\notag\\" + NL if j < len(ks) - 1 else "")
    r = rest.strip()
    if cc: assert r.startswith(r"+{\rm c.c.}"), r[:30]
    out += (r"+{\rm c.c.}" if cc else "") + end + NL + r"\end{align}" + NL
    return out

INS = []          # (anchor text, insert after anchor's end)
def after_eq(label, text, extra_anchor=None):
    INS.append((label, text, extra_anchor))

LEAD = "Averaged over a colour singlet projectile,\n"

# ---- Group I, term II
after_eq("eq:fin2I2", LEAD + averaged("eq:fin2I2", "eq:avgfin2I2", "(I)}_{(2a)",
    [r"\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\Big[U^{ab}(\v w)-U^{ab}(\v x)\Big]\rho^{b'}(\v x')\,\rho^{b}(\v x)"], [QU['qI2']]))
I2b = averaged("eq:fin3I2", "eq:avgfin3I2", "(I)}_{(2b)",
    [r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\rho^{b'}(\v x')\Big[f^{hbc}\,U^{ah}(\v w)\left\{\rho^{b}(\v x),\rho^{c}(\v y)\right\}\notag \\ &  -f^{abc}\,U^{bd}(\v x)\,U^{ce}(\v y)\left\{\rho^{d}(\v x),\rho^{e}(\v y)\right\}\Big]"""], [CUB['I2']])
after_eq("eq:finRiV", None, (r"integrable at $\v p\to0$ and at $\v p\to\v q$.", "The average of Eq.~\\eqref{eq:fin3I2} is\n" + I2b))

# ---- Group I, term III
I3c1 = r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\,U^{de}(\v x)\Big[U^{bc}(\v z)-U^{bc}(\v y)\Big]\rho^{b'}(\v x')\rho^{e}(\v x)\rho^{c}(\v y)"""
I3c2 = r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\notag \\ & U^{de}(\v x)\Big[U^{bc}(\v w)-U^{bc}(\v y)\Big]\rho^{b'}(\v x')\rho^{e}(\v x)\rho^{c}(\v y)"""
after_eq("eq:fin3I3", LEAD + averaged("eq:fin3I3", "eq:avgfin3I3", "(I)}_{(3)", [I3c1, I3c2], [CUB['I3z'], CUB['I3w']],
    pref=[(r"\frac{ig^{4}\,f^{abd}}{8\pi^{5}}", r"\frac{ig^{4}}{8\pi^{5}}"), (r"\frac{ig^{4}\,f^{abd}}{4\pi^{4}}", r"\frac{ig^{4}}{4\pi^{4}}")]))

# ---- Group I, term V
after_eq("eq:fin3I5", LEAD + averaged("eq:fin3I5", "eq:avgfin3I5", "(I)}_{(5a)",
    [r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\rho^{b'}(\v x')\bigg[f^{adc}\,U^{db}(\v x)\,U^{ce}(\v z)\,\{\rho^{e}(\v y),\rho^{b}(\v y')\}\notag\\ & -f^{abc}\,U^{cd}(\v y)\,U^{be}(\v y')\,\{\rho^{d}(\v y),\rho^{e}(\v y')\}\bigg]"""], [CUB['I5']]))
after_eq("eq:fin2I5", LEAD + averaged("eq:fin2I5", "eq:avgfin2I5", "(I)}_{(5b)",
    [r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\Big[-f^{adc}\,f^{fbe}\,U^{db}(\v x)\,U^{ce}(\v z)+N_{c}\,U^{af}(\v y)\Big]\rho^{b'}(\v x')\,\rho^{f}(\v y)""",
     r"""\Big[U^{ab'}(\v x')-U^{ab'}(\v w')\Big]\notag \\ & \Big[U^{af}(\v y)-U^{af}(\v x)\Big]\rho^{b'}(\v x')\,\rho^{f}(\v y)"""], [QU['qI5a'], QU['qI5b']]))

# ---- Group II, term I, cubic parts
II1a_c = r"""\Bigg[U^{ac'}(\v w')\,\{\rho^{c'}(\v x'),\rho^{b}(\v y)\}-U^{c'b}(\v z)\,U^{ad'}(\v x')\notag \\ & U^{c'e'}(\v y)\,\{\rho^{d'}(\v x'),\rho^{e'}(\v y)\}\Bigg]\,\Bigg[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Bigg]"""
II1b_c = r"""\Bigg[f^{c'bd'}\,U^{ac'}(\v w')\,\rho^{d'}(\v x) -f^{ac'd'}\,U^{c'b}(\v z)\notag \\ & U^{d'e'}(\v x)\,\rho^{e'}(\v x)\Bigg]\Bigg[U^{ac}(\v w)\,\{\rho^{c}(\v x'),\rho^{b}(\v y)\}-U^{cb}(\v z)\,U^{ad}(\v x')\,U^{ce}(\v y)\,\{\rho^{d}(\v x'),\rho^{e}(\v y)\}\Bigg]"""
after_eq("eq:fin3II1a", LEAD + averaged("eq:fin3II1a", "eq:avgfin3II1a", "(II)}_{(1a)", [II1a_c], [CUB['II1a']], cc=False))
after_eq("eq:fin3II1b", LEAD + averaged("eq:fin3II1b", "eq:avgfin3II1b", "(II)}_{(1b)", [II1b_c], [CUB['II1b']], cc=False, end="."))

# ---- Group II, term I, quadratic part: one averaged equation for the five kernels
CII = r"""\Bigg[f^{c'bd'}\,f^{cbd}\, U^{ac'}(\v w')\,U^{ac}(\v w)\,\rho^{d'}(\v x')\rho^{d}(\v x) - f^{c'bd'}\,f^{acd}\,U^{ac'}(\v w')\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{d'}(\v x')\rho^{e}(\v x) -f^{ac'd'}\,f^{cbd}\,U^{ac}(\v w)\,U^{c'b}(\v z)\,U^{d'e'}(\v x')\rho^{e'}(\v x')\,\rho^{d}(\v x) +N_{c}\,U^{de'}(\v x')\,U^{de}(\v x)\,\rho^{e'}(\v x')\,\rho^{e}(\v x)\Bigg]"""
PH = r"e^{-i\v k\cdot(\v w-\v w')}"
heads = {"eq:fin2II1a": ("+", r"\frac{g^{4}}{8\pi^{5}}"), "eq:fin2II1b": ("-", r"\frac{g^{4}}{8\pi^{5}}"),
         "eq:fin2II1c": ("+", r"\frac{g^{4}}{8\pi^{5}}"), "eq:fin2II1d": ("+", r"\frac{g^{4}}{8\pi^{5}}"),
         "eq:fin2II1e": ("-", r"\frac{g^{4}}{16\pi^{5}}")}
kers = []
for n_, (lab, (sg, pf)) in enumerate(heads.items()):
    (k,), rest = partition(body(lab), [CII])
    assert rest.strip() == "", rest
    pre = k[:k.index(PH)]
    assert re.sub(r"\s", "", pre).endswith(re.sub(r"\s", "", (r"=" + ("" if sg == "+" else "-\\,") + r"\frac{1}{(2\pi)^{3}}\,%s\,\frac{1}{k^{+}}\int_{\v z,\v w,\v w',\v x,\v x'}" % pf))) or \
           re.sub(r"\s", "", pre).endswith(re.sub(r"\s", "", (r"=" + ("" if sg == "+" else "-") + r"\frac{1}{(2\pi)^{3}}\,%s\,\frac{1}{k^{+}}\int_{\v z,\v w,\v w',\v x,\v x'}" % pf))), (lab, pre[-150:])
    kb = ctail(chead(k[k.index(PH) + len(PH):]))
    if n_ == 4: kb = r"\frac{1}{2}\," + kb
    kers.append("&" + ("" if n_ == 0 else sg) + kb)
QII = (r"""\begin{align}\label{eq:avgfin2II1}
&\Big\langle\sum_{j=c}^{g}\frac{d^{3}N^{\rm (II)}_{(1j)}}{d^{3}k}\Big\rangle=\frac{1}{(2\pi)^{3}}\,\frac{g^{4}}{8\pi^{5}}\,\frac{1}{k^{+}}\int_{\v z,\v w,\v w',\v x,\v x'}e^{-i\v k\cdot(\v w-\v w')}\,\Bigg\{\notag\\
""" + (r"\notag\\" + NL).join(kers) + r"\Bigg\}\notag\\" + NL
       + cblock(QU['qII1']) + NL + r"\end{align}" + NL)
after_eq("eq:fin2II1e", None, (r"$(\v x'-\v z)^{2}=(\v x'-\v w')^{2}$. The singularities cancel in their sum.",
    "The five terms have the same colour operator. The average of their sum is\n" + QII))

# ---- Group II, term IV
after_eq("eq:fin2II4", LEAD + averaged("eq:fin2II4", "eq:avgfin2II4", "(II)}_{(4)",
    [r"""\Big[U^{ce'}(\v y') - U^{ce'}(\v x')\Big]\Big[U^{ce}(\v y) - U^{ce}(\v x)\Big]\rho^{e'}(\v x')\rho^{e}(\v x)""",
     r"""\Big[U^{ce'}(\v z)-U^{ce'}(\v x')\Big]\notag \\ & \Big[U^{ce}(\v z) -U^{ce}(\v x)\Big]\rho^{e'}(\v x')\rho^{e}(\v x)"""],
    [QU['qII4y'], QU['qII4z']], cc=False, end="."))

# ---- Group III, term II
III2_c = r"""\Bigg[U^{c'd'}(\v y)\,U^{ab'}(\v x')\,U^{c'b}(\v z)\,\rho^{d'}(\v y)\rho^{b'}(\v x')\notag \\ & -U^{ab'}(\v x')\,\rho^{b}(\v y)\rho^{b'}(\v x')\Bigg]\,\Bigg[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\, U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Bigg]"""
after_eq("eq:fin3III2", LEAD + averaged("eq:fin3III2", "eq:avgfin3III2", "(III)}_{(2)", [III2_c], [CUB['III2']]))

# ---- Group III, terms III (cubic), V, VI: common kernel
KY = avgs_KY = r"""&\times\bigg\{\bigg[\frac{1}{p^{+}+k^{+}}\Big[\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x'-\v y')\,\mathcal{K}(\v y-\v w)\cdot\mathcal{K}(\v x-\v z)\notag\\
&\qquad -\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x-\v z)\,\mathcal{K}(\v x'-\v y')\cdot\mathcal{K}(\v y-\v w)\Big]\notag\\
&\quad-\Big[\frac{k^{+}}{p^{+}\,(p^{+}+k^{+})}\Big]_{+}\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v x-\v z)\,\mathcal{K}(\v x'-\v y')\cdot\mathcal{K}(\v y-\v w)\notag\\
&\quad-\frac{1}{k^{+}}\,\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v y-\v w)\,\mathcal{K}(\v x-\v z)\cdot\mathcal{K}(\v x'-\v y')\bigg]"""
KZ = r"""&+\frac{1}{k^{+}}\,\mathcal{K}(\v y'-\v z)\cdot\mathcal{K}(\v y-\v w)\,\mathcal{K}(\v x-\v z)\cdot\mathcal{K}(\v x'-\v z)"""
def grp3(label, newlabel, name, fs, num, yk, zk):
    b = body(label)
    j = b.index(r"\frac{p^{+}}{k^{+}}}") + len(r"\frac{p^{+}}{k^{+}}}")
    head = lhs(b[:j], name)
    head = nof(head, r"\frac{ig^{4}\,%s}{%s}" % (fs, num), r"\frac{ig^{4}}{%s}" % num)
    return (r"\begin{align}\label{%s}" % newlabel + NL + head + r"\notag\\" + NL + KY + r"\notag\\" + NL
            + cblock(CUB[yk], lead=r"&\qquad\times\bigg\{") + r"\notag\\" + NL + KZ + r"\notag\\" + NL
            + cblock(CUB[zk], lead=r"&\qquad\times\bigg\{", tail=r"\bigg\}\bigg\}+{\rm c.c.}") + NL + r"\end{align}" + NL)
after_eq("eq:fin3III3", LEAD + grp3("eq:fin3III3", "eq:avgfin3III3", "(III)}_{(3a)", r"f^{c'd'a}", r"8\pi^{4}", 'III3y', 'III3z'))
after_eq("eq:fin3III5", LEAD + grp3("eq:fin3III5", "eq:avgfin3III5", "(III)}_{(5)", r"f^{c'ca}", r"4\pi^{4}", 'III5y', 'III5z'))
after_eq("eq:fin3III6", LEAD + grp3("eq:fin3III6", "eq:avgfin3III6", "(III)}_{(6)", r"f^{c'd'a}", r"4\pi^{4}", 'III6y', 'III6z'))

# ---- Group III, term III, quadratic part
LY = r"""\Big[f^{c'd'a}\,U^{c'e'}(\v y')\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\,U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\Big]"""
LZ = r"""\Big[f^{c'd'a}\,U^{c'e'}(\v z)\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\,U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\Big]"""
LZ2 = r"""\left[f^{c'd'a}\,U^{c'e'}(\v z)\,U^{d'b}(\v z)\,\rho^{e'}(\v x')-f^{c'd'a}\, U^{d'b}(\v z)\,U^{c'e'}(\v x')\,\rho^{e'}(\v x')\right]"""
F2 = r"""\Big[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Big]"""
F22 = r"""\left[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x) -f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\right]"""
segs, rest = partition(body("eq:fin2III3"), [LY, F2, LY, F2, LY, LZ, F2, LZ2, F22])
assert rest.strip().startswith(r"+{\rm c.c.}")
for s in (segs[1], segs[3], segs[8]):
    assert re.sub(r"\\notag|\\\\|&|\\,|\s", "", s) == "", repr(s)
assert re.sub(r"\\notag|\\\\|&|\\,|\s", "", segs[6]) == r"\bigg\}", repr(segs[6])
p1 = ctail(lhs(segs[0], "(III)}_{(3b)"))
p2 = "&" + ctail(chead(segs[2])).lstrip("&")
p3a = "&" + ctail(chead(segs[4])).lstrip("&")
p3b = "&" + ctail(chead(segs[5])).lstrip("&")
p4 = "&" + ctail(chead(segs[7])).lstrip("&")
assert p3a.rstrip().endswith(r"\Big]") and r"\bigg\{" in p3a, p3a[-200:]
yb = r"&\times\bigg\{"; tb = r"\bigg\}"
Q3 = (r"\begin{align}\label{eq:avgfin2III3}" + NL
      + p1 + r"\notag\\" + NL + cblock(QU['qIII3y']) + r"\notag\\" + NL
      + p2 + r"\notag\\" + NL + cblock(QU['qIII3y']) + r"\notag\\" + NL
      + p3a + r"\notag\\" + NL + cblock(QU['qIII3y'], lead=r"&\qquad\times\bigg\{") + r"\notag\\" + NL
      + p3b + r"\notag\\" + NL + cblock(QU['qIII3z'], lead=r"&\qquad\times\bigg\{", tail=tb + r"\bigg\}") + r"\notag\\" + NL
      + p4 + r"\notag\\" + NL + cblock(QU['qIII3z'], tail=tb + r"+{\rm c.c.}") + NL + r"\end{align}" + NL)
after_eq("eq:fin2III3", LEAD + Q3)

# ------------------------------------------------------------------ apply insertions (from the back)
pos_ins = []
for label, text, extra in INS:
    if extra is None:
        _, _, e = eq_span(label); at = e + len(r"\end{align}")
        pos_ins.append((at, NL + text.rstrip(NL)))
    else:
        anchor, t = extra
        m = list(re.finditer(rx(anchor), SEC)); assert len(m) == 1, anchor
        pos_ins.append((m[0].end(), NL + t.rstrip(NL)))
for at, t in sorted(pos_ins, reverse=True):
    SEC = SEC[:at] + t + SEC[at:]

# ------------------------------------------------------------------ subsection: the finite cross section
b = body("eq:fin3II1a")
kerA = b[b.index(PH) + len(PH):]
(kerA,), _ = partition(kerA, [II1a_c])
kerA = ctail(chead(kerA))
OAop = r"""&\times\bigg\{\Big[\big[U^{ap}(\v w')-U^{ap}(\v x')\big]\big\{\rho^{p}(\v x'),\rho^{b}(\v y)\big\}\notag\\
&\qquad+i\,\delta^{(2)}(\v x'-\v y)\,f^{ac'h}\,U^{hg}(\v x')\big[U^{c'b}(\v x')-U^{c'b}(\v z)\big]\rho^{g}(\v x')\Big]\notag\\
&\qquad\times\Big[f^{cbd}\,U^{ac}(\v w)\,\rho^{d}(\v x)-f^{acd}\,U^{cb}(\v z)\,U^{de}(\v x)\,\rho^{e}(\v x)\Big]\bigg\}+{\rm c.c.}"""
def OBop(V):
    return (r"""&\qquad\times\bigg\{f^{c'd'a}\big[U^{c'p}(\v %s)-U^{c'p}(\v x')\big]\rho^{p}(\v x')
\Big[\big[U^{ac}(\v w)-U^{ac}(\v y)\big]\big[U^{d'b}(\v z)-U^{d'b}(\v x)\big]\big\{\rho^{c}(\v y),\rho^{b}(\v x)\big\}\notag\\
&\qquad+i\,\delta^{(2)}(\v y-\v x)\Big(f^{deg}\,U^{ad}(\v w)\,U^{d'e}(\v x)-f^{dbg}\,U^{ad}(\v x)\,U^{d'b}(\v z)\Big)\rho^{g}(\v x)\Big]\bigg\}""" % V)
headA = r"""-\frac{1}{(2\pi)^{3}}\,\frac{ig^{4}}{16\pi^{5}}\,\frac{1}{k^{+}}\int_{\v x,\v y,\v z,\v w,\v x',\v w'} e^{-i\v k\cdot(\v w-\v w')}"""
headB = r"""\frac{1}{(2\pi)^{3}}\,\frac{ig^{4}}{8\pi^{4}}\,\frac{1}{k^{+}}\int_{0}^{\infty}\frac{dp^{+}}{2\pi}\int_{\v w,\v x',\v y',\v z,\v y,\v x}e^{-i\v k\cdot(\v w-\v y')}\,e^{-i\v k\cdot(\v z-\v y')\frac{p^{+}}{k^{+}}}"""
NA = r"\frac{d^{3}N^{\rm (A)}}{d^{3}k}"
NB = r"\frac{d^{3}N^{\rm (B)}}{d^{3}k}"
L = []
W = L.append
W(r"""\subsection{The finite cross section}\label{subsec:finsum}
We now add the finite terms. Terms with the same phase, the same longitudinal integral and the same kernel are added at the
level of their colour operators. Group I, term IV and Group III, term I cancel, and there are two further sets.

\paragraph{Group II, term I, and Group III, term II.} The kernel of Eq.~\eqref{eq:fin3III2} is that of
Eq.~\eqref{eq:fin3II1a} with twice the prefactor, and Eq.~\eqref{eq:fin3II1b} is the complex conjugate of
Eq.~\eqref{eq:fin3II1a}. With Eq.~\eqref{eq:rhoalgebra} and $f^{ac'h}U^{c'b}(\v u)U^{hg}(\v u)=U^{ap}(\v u)f^{pbg}$, the terms
with the three Wilson lines $U(\v z)U(\v x')U(\v y)$ cancel. We write the sum as
\begin{align}\label{eq:finOA}
&""" + NA + r"""\equiv\frac{d^{3}N^{\rm (II)}_{(1a)}}{d^{3}k}+\frac{d^{3}N^{\rm (II)}_{(1b)}}{d^{3}k}+\frac{d^{3}N^{\rm (III)}_{(2)}}{d^{3}k}\notag\\
&=""" + headA + r"""\,\notag\\
&\quad\times""" + kerA + r"""\notag\\
""" + OAop + NL + r"""\end{align}
Its average over a colour singlet projectile is
\begin{align}\label{eq:finOAavg}
&\Big\langle""" + NA + r"""\Big\rangle=""" + headA + r"""\,\notag\\
&\quad\times""" + kerA + r"""\notag\\
""" + cblock(OAv) + r"""+{\rm c.c.}
\end{align}
The term with $U(\v w)$ in the last bracket of Eq.~\eqref{eq:finOA} does not contribute to the symmetrised part, since
$f^{cbd}d^{pbd}=0$.

\paragraph{Group III, terms III, V and VI.} The cubic part of Group III, term III, Eq.~\eqref{eq:fin3III3}, and terms V
and VI, Eqs.~\eqref{eq:fin3III5} and~\eqref{eq:fin3III6}, have the same longitudinal integral and the same kernel, and terms V
and VI have twice the prefactor of term III. With Eq.~\eqref{eq:rhoalgebra}, their sum is
\begin{align}\label{eq:finOB}
&""" + NB + r"""\equiv\frac{d^{3}N^{\rm (III)}_{(3a)}}{d^{3}k}+\frac{d^{3}N^{\rm (III)}_{(5)}}{d^{3}k}+\frac{d^{3}N^{\rm (III)}_{(6)}}{d^{3}k}\notag\\
&=""" + headB + r"""\notag\\
""" + KY + r"""\notag\\
""" + OBop("y'") + r"""\notag\\
""" + KZ + r"""\notag\\
""" + OBop("z") + r"""\bigg\}+{\rm c.c.}
\end{align}
The cubic part of each colour operator is a product of three differences of Wilson lines. Its average over a colour singlet
projectile is
\begin{align}\label{eq:finOBavg}
&\Big\langle""" + NB + r"""\Big\rangle=""" + headB + r"""\notag\\
""" + KY + r"""\notag\\
""" + cblock(OBy, lead=r"&\qquad\times\bigg\{") + r"""\notag\\
""" + KZ + r"""\notag\\
""" + cblock(OBz, lead=r"&\qquad\times\bigg\{", tail=r"\bigg\}\bigg\}+{\rm c.c.}") + r"""
\end{align}

\paragraph{The finite part.} No other terms combine. The finite part of the cross section, averaged over a colour singlet
projectile, is
\begin{align}\label{eq:finsum}
\Big\langle\frac{d^{3}N_{\rm fin}}{d^{3}k}\Big\rangle=\ &\Big\langle\frac{d^{3}N^{\rm (I)}_{(2a)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (I)}_{(2b)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (I)}_{(3)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (I)}_{(5a)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (I)}_{(5b)}}{d^{3}k}\Big\rangle\notag\\
&+\Big\langle\sum_{j=c}^{g}\frac{d^{3}N^{\rm (II)}_{(1j)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (II)}_{(4)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (III)}_{(3b)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (A)}}{d^{3}k}\Big\rangle+\Big\langle\frac{d^{3}N^{\rm (B)}}{d^{3}k}\Big\rangle\,,
\end{align}
with the terms given in Eqs.~\eqref{eq:avgfin2I2}, \eqref{eq:avgfin3I2}, \eqref{eq:avgfin3I3}, \eqref{eq:avgfin3I5},
\eqref{eq:avgfin2I5}, \eqref{eq:avgfin2II1}, \eqref{eq:avgfin2II4}, \eqref{eq:avgfin2III3}, \eqref{eq:finOAavg}
and~\eqref{eq:finOBavg}.

\paragraph{Structure of the result.} The averaged finite part splits into two pieces. The first contains the terms
proportional to $d^{abc}\langle\{\rho^{a}\rho^{b}\rho^{c}\}_{\rm sym}\rangle$, from the symmetrised part of the cubic terms.
Each is the product of this three point function of the projectile, which is odd under charge conjugation, and a
contraction $f^{hmn}d^{hst}$ of Wilson lines, which changes sign when the fundamental Wilson lines are replaced by their
complex conjugates and is the odderon structure of the target. These terms are odd under $\v k\to-\v k$ and are present
only for $N_{c}\geq3$. The second piece contains the quadratic terms and the contact terms of the cubic terms. It is written
with the two point function $\langle\rho^{f}(\v x)\,\rho^{f}(\v y)\rangle$ of the leading order and traces with $T^{e}$,
and is even in $\v k$.

""")
SEC = SEC + "".join(L)
SEC = "\\begingroup\\allowdisplaybreaks\n" + SEC.rstrip() + "\n\\endgroup\n\n"
open(sys.argv[2], "w").write(TXT[:A0] + SEC + TXT[A1:])
for k, e, sc in avgs.report: print("%-6s err %.1e scale %.1e" % (k, e, sc))
