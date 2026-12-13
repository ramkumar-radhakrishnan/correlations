import re, sys
P = sys.argv[1]
s = open(P).read()

def rep(old, new, n=1):
    global s
    c = s.count(old)
    assert c == n, (c, old[:90])
    s = s.replace(old, new)

# ---------------- preamble: colour macros, display breaks ----------------
rep(r"""\usepackage{orcidlink}""", r"""\usepackage{orcidlink}
\usepackage{xcolor}
\allowdisplaybreaks
% Revision marks.  \revmarksfalse gives the clean version.
\newif\ifrevmarks \revmarkstrue
\definecolor{revblue}{RGB}{0,60,200}
\definecolor{revred}{RGB}{185,0,0}
\newcommand{\revon}{\ifrevmarks\color{revblue}\fi}
\newcommand{\chkon}{\ifrevmarks\color{revred}\fi}
\newcommand{\rev}[1]{{\revon#1}}
\newcommand{\chk}[1]{{\chkon#1}}
\newcommand{\revbin}[1]{\mathbin{\revon#1}}""")
rep(r"""\maketitle
\flushbottom""", r"""\maketitle
\flushbottom
\ifrevmarks
\noindent\fbox{\parbox{0.97\textwidth}{\small\textbf{Revision marks.} Text and equations in
\rev{blue} correct the points raised in the referee report. Text in \chk{red} is new physics
discussion drafted in response to the report; the authors should check it before submission.
\texttt{\textbackslash ln} replaces \texttt{\textbackslash log} throughout; this change is not marked.
Set \texttt{\textbackslash revmarksfalse} in the preamble for the clean version.}}
\fi""")

# ---------------- Sec. 2: H_ggg boost invariance (2.18) ----------------
rep(r"""&+\Big(\v p^{i}+\v q^{i}+\frac{p^{+}+q^{+}}{q^{+}-p^{+}}\,\v k^{i}\Big)\,a_{i}^{a\dagger}(k)""",
    r"""&+\Big(\v p^{i}+\v q^{i}\revbin{-}\frac{p^{+}+q^{+}}{q^{+}-p^{+}}\,\v k^{i}\Big)\,a_{i}^{a\dagger}(k)""")
rep(r"""\end{align}

\subsection{Light-cone wave function and light-cone perturbation theory}""",
    r"""\end{align}
\rev{The coefficient of the second term of Eq.~\eqref{eq:Hggg} is invariant under the transverse
Galilean boosts $\v p\to\v p+p^{+}\v v$, which is a check of its sign. The matrix
element~\eqref{m3} is invariant as well.}

\subsection{Light-cone wave function and light-cone perturbation theory}""")

# ---------------- Sec. 3: integration domain of the {rho,rho} component (issue 5) ----------------
rep(r"""\ket{\Psi_{gg\rho\rho}} =\ &\int_{\Lambda}^{\vee}dk^{+}\int_{\Lambda/k^{+}}^{1-\Lambda/k^{+}}d\xi\int d^{2}\v k\,d^{2}\v p\,
\ket{g^{b}_{j}\big((1-\xi)k^{+},\v k-\v p\big)\,g^{a}_{i}(\xi k^{+},\v p)}\notag\\
&\times\frac{g^{2}\,\v p^{i}\,(\v k^{j}-\v p^{j})}{16\pi^{3}\sqrt{\xi(1-\xi)}\;\v p^{2}\,(\v k-\v p)^{2}}\,""",
    r"""\ket{\Psi_{gg\rho\rho}} =\ &\rev{\int_{\Lambda}^{\vee}dp^{+}\int_{\Lambda}^{\vee}dq^{+}}\int d^{2}\v k\,d^{2}\v p\,
\ket{g^{b}_{j}\big(\rev{q^{+}},\v k-\v p\big)\,g^{a}_{i}(\rev{p^{+}},\v p)}\notag\\
&\times\frac{g^{2}\,\v p^{i}\,(\v k^{j}-\v p^{j})}{16\pi^{3}\rev{\sqrt{p^{+}q^{+}}}\;\v p^{2}\,(\v k-\v p)^{2}}\,""")
rep(r"""\ket{\Psi_{gg\rho\rho}} =\ &-\int_{\Lambda}^{\vee}dk^{+}\int_{\Lambda/k^{+}}^{1-\Lambda/k^{+}}d\xi\int_{\v x,\v y,\v z,\v w}
\ket{g^{b}_{j}((1-\xi)k^{+},\v w)\,g^{a}_{i}(\xi k^{+},\v z)}\notag\\
&\times\frac{g^{2}\,(y-z)^{i}\,(x-w)^{j}}{16\pi^{3}\sqrt{\xi(1-\xi)}\;(y-z)^{2}\,(x-w)^{2}}\,
\big\{\rho^{a}(\v y),\rho^{b}(\v x)\big\}\,.
\end{align}""",
    r"""\ket{\Psi_{gg\rho\rho}} =\ &-\rev{\int_{\Lambda}^{\vee}dp^{+}\int_{\Lambda}^{\vee}dq^{+}}\int_{\v x,\v y,\v z,\v w}
\ket{g^{b}_{j}(\rev{q^{+}},\v w)\,g^{a}_{i}(\rev{p^{+}},\v z)}\notag\\
&\times\frac{g^{2}\,(y-z)^{i}\,(x-w)^{j}}{16\pi^{3}\rev{\sqrt{p^{+}q^{+}}}\;(y-z)^{2}\,(x-w)^{2}}\,
\big\{\rho^{a}(\v y),\rho^{b}(\v x)\big\}\,.
\end{align}
\rev{The two gluons of $\ket{\Psi_{gg\rho\rho}}$ are emitted independently by the valence charges, so each
longitudinal momentum ranges over the soft window, $\Lambda<p^{+},q^{+}<\vee$, and their sum is not
restricted. In the variables $k^{+}=p^{+}+q^{+}$ and $\xi=p^{+}/k^{+}$ the restriction $k^{+}<\vee$ would
omit the region $\vee<p^{+}+q^{+}<2\vee$. In the cross section this region contributes only terms of order
$k^{+}/\vee$, but it is needed for the cancellation of the quartic terms, App.~\ref{app:rho4}, in which both
momenta run over the full window.}""")

# ---------------- Sec. 3: sign of Eq. (3.47) (issue 4) ----------------
rep(r"""\ket{ \left(\Psi^{a}_{i}(k) \right)^{1}_{g \rho} }   & = -\frac{ig^{2}f^{abc}}{8\pi^{3}}\,\int_{k^{+}+\Lambda}^{\vee}""",
    r"""\ket{ \left(\Psi^{a}_{i}(k) \right)^{1}_{g \rho} }   & = \rev{+}\frac{ig^{2}f^{abc}}{8\pi^{3}}\,\int_{k^{+}+\Lambda}^{\vee}""")
rep(r"""In terms of longitudinal momentum fraction $\xi$,
\begin{align}\label{onegrho12xi}""",
    r"""In terms of longitudinal momentum fraction $\xi$\rev{, with $(k^{+}-p^{+})/k^{+}=1-\xi<0$ in the energy
denominator,}
\begin{align}\label{onegrho12xi}""")
rep("The second one is obtained when gluon transfers plus momentum two the valence degree of freedom gives",
    r"The second one is obtained when \rev{the incoming gluon transfers plus momentum to the valence charges}")

# ---------------- Sec. 3: on-shell energy denominators (issue 3) ----------------
rep(r"""Non-instantaneous interaction, with one incoming and outgoing gluon  lead to two possible contribution to $g^2$ order.""",
    r"""{\chkon The denominator $1/(\xi\v k^{2}-\v p^{2})$, here and in Eqs.~\eqref{onegrho12xi},
\eqref{onegrho22xi}, \eqref{onegrho4mom} and in $\mf B_{3}$, Eq.~\eqref{B3coeffM}, vanishes when the outgoing
gluon has the light-cone energy of the incoming one, $E_{g}(p)=E_{g}(k)$. Such states exist because the
frozen valence charges absorb transverse and longitudinal momentum at no cost in energy. The residue at
$\v p^{2}=\xi\v k^{2}$ does not cancel between the instantaneous term, the diagrams of
Fig.~\ref{fig:onegrho}(b),(c) and the commutator term: it is the on-shell amplitude for the scattering of the
soft gluon on the valence charges, which is not zero. A prescription is therefore needed, and we take all
these denominators as principal values. This is the prescription for which $\Omega$ is a unitary rotation
that diagonalises $H$ without mixing degenerate states: writing $\Omega=e^{W}$, the generator has the matrix
elements $W_{nm}=V_{nm}/(E_{m}-E_{n})$ for $E_{n}\neq E_{m}$ and none on the energy shell, and the principal
value is the distributional form of this rule. $W$ is then anti-Hermitian and $\Omega$ is unitary order by
order. The prescriptions $\pm i\varepsilon$ differ from it by $\mp i\pi\,\delta(E_{g}(k)-E_{g}(p))$ times the
on-shell amplitude. These terms describe the real rescattering of the soft gluon on the valence charges,
which belongs to the $S$ matrix of the soft gluons in the valence background and not to their dressing. The
cancellations of Eq.~\eqref{eq:Ncancel} rely on the antisymmetry of the principal value under
$p\leftrightarrow k$ and hold only for this prescription.}

Non-instantaneous interaction, with one incoming and outgoing gluon  lead to two possible contribution to $g^2$ order.""")
rep(r"""or of an order $g$ and an order $g^{2}$ term are of higher order. The following combinations vanish
\begin{align}""", r"""or of an order $g$ and an order $g^{2}$ term are of higher order. The following combinations vanish
\begin{align}\label{eq:Ncancel}""")

# ---------------- Fig. 3 cut-off (moderate issue) ----------------
rep(r"""Instantaneous contribution is represented in Fig.~\ref{fig:onegrho}(a).""",
    r"""{\chkon The instantaneous exchange of Fig.~\ref{fig:onegrho}(a) is not a gluon state, but it is the
instantaneous part of the light-cone gauge propagator of the exchanged gluon, whose plus momentum is
$p^{+}-k^{+}$. Together with the propagating part, which appears in Fig.~\ref{fig:onegrho}(b),(c), it forms
one gluon propagator. The two parts must therefore share the cut-offs of that propagator, and we require
$\Lambda<|p^{+}-k^{+}|<\vee$ for both. This choice fixes the coefficients of the rapidity logarithms that
come from these terms.}
Instantaneous contribution is represented in Fig.~\ref{fig:onegrho}(a).""")

# ---------------- self energy (Eq. 3.77): keep UV and IR apart ----------------
rep(r"""since the transverse integral is scaleless and vanishes in dimensional regularisation. The remaining
terms are""", r"""since the transverse integral is scaleless and vanishes in dimensional regularisation. {\chkon Its
ultraviolet and infrared poles cancel, $\int d^{d}\tilde{\v p}/\tilde{\v p}^{2}\propto
1/\epsilon_{\rm UV}-1/\epsilon_{\rm IR}$. This is the self energy of the gluon. When the two poles are kept
apart, it contributes to the cross section through the measured gluon, and its poles complete the pole
balance of Sec.~\ref{subsec:dglaprc}.} The remaining
terms are""")

# ---------------- B2: domain of the {rho,rho} term ----------------
rep(r"""\Big(\frac{\delta_{ij}\,\delta_{lm}}{k^{+}+p^{+}}-\frac{\delta_{im}\,\delta_{jl}}{k^{+}}-\frac{\delta_{il}\,\delta_{jm}}{p^{+}}\Big)-\frac{(p^{+}-k^{+})\,\delta_{ij}}{2\sqrt{k^{+}p^{+}}\,(k^{+}+p^{+})^{2}\big(\frac{\v k^{2}}{k^{+}}+\frac{\v p^{2}}{p^{+}}\big)}\bigg]\bigg\}\,
\Theta(\vee-k^{+}-p^{+})\,,""",
    r"""\Big(\frac{\delta_{ij}\,\delta_{lm}}{k^{+}+p^{+}}-\frac{\delta_{im}\,\delta_{jl}}{k^{+}}-\frac{\delta_{il}\,\delta_{jm}}{p^{+}}\Big)-\frac{(p^{+}-k^{+})\,\delta_{ij}}{2\sqrt{k^{+}p^{+}}\,(k^{+}+p^{+})^{2}\big(\frac{\v k^{2}}{k^{+}}+\frac{\v p^{2}}{p^{+}}\big)}\bigg]\rev{\Theta(\vee-k^{+}-p^{+})}\bigg\}\,,""")
rep(r"""&+\frac{k^{+}+p^{+}}{p^{+}}\Big(\frac{(x-w)^{i}(z-w)^{j}}{(z-w)^{2}}+\frac{(x-z)^{j}(x-w)^{i}}{2(x-z)^{2}}\Big)\bigg]\notag\\
&-\int_{\v x,\v y}\frac{g^{2}\,\{\rho^{a}(\v y),\rho^{b}(\v x)\}\,(y-w)^{i}\,(x-z)^{j}}{8\pi^{2}\sqrt{k^{+}p^{+}}\,(y-w)^{2}\,(x-z)^{2}}\bigg\}\,
\Theta(\vee-k^{+}-p^{+})\,.""",
    r"""&+\frac{k^{+}+p^{+}}{p^{+}}\Big(\frac{(x-w)^{i}(z-w)^{j}}{(z-w)^{2}}+\frac{(x-z)^{j}(x-w)^{i}}{2(x-z)^{2}}\Big)\bigg]\rev{\Theta(\vee-k^{+}-p^{+})}\notag\\
&-\int_{\v x,\v y}\frac{g^{2}\,\{\rho^{a}(\v y),\rho^{b}(\v x)\}\,(y-w)^{i}\,(x-z)^{j}}{8\pi^{2}\sqrt{k^{+}p^{+}}\,(y-w)^{2}\,(x-z)^{2}}\bigg\}\,.""")
rep(r"""In terms of the longitudinal momentum fraction,
\begin{align}\label{B2coeffXxi}""", r"""\rev{The step function restricts only the term linear in $\rho$, in which one gluon splits into two. The
two gluons of the $\{\rho,\rho\}$ term are emitted independently and each lies in the soft window.} In terms of
the longitudinal momentum fraction,
\begin{align}\label{B2coeffXxi}""")

# ---------------- C1: polarisation index k -> n (3.92-3.95) ----------------
i0 = s.index(r"\label{C1coeffMpplus}") - 40
i1 = s.index("The remaining coefficients ($\\mf{A}^{(3)}_{1}$")
blk = s[i0:i1]
blk = blk.replace("_{1jki}", r"_{1j\rev{n}i}").replace(r"\delta_{jk}", r"\delta_{j\rev{n}}") \
         .replace(r"\delta_{ik}", r"\delta_{i\rev{n}}").replace(r"\delta_{km}", r"\delta_{\rev{n}m}") \
         .replace(r")^{k}\,\delta_{ij}", r")^{\rev{n}}\,\delta_{ij}")
s = s[:i0] + blk + s[i1:]
assert blk.count(r"\rev{n}") >= 12, blk.count(r"\rev{n}")
open(P, 'w').write(s)
print('edits1 ok')
