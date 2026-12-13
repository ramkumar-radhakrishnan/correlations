import re, sys
P = sys.argv[1]
s = open(P).read()

def rep(old, new, n=1):
    global s
    c = s.count(old)
    assert c == n, (c, old[:100])
    s = s.replace(old, new)

def cut(start, end):
    """return (i0,i1) of text from start (inclusive) to end (exclusive)"""
    i0 = s.index(start); i1 = s.index(end, i0)
    assert s.count(start) == 1
    return i0, i1

# ---------------- Sec. 4: one-gluon amplitude labels A_(0)..A_(5) ----------------
i0 = s.index(r"\subsection{The one gluon amplitude}")
i1 = s.index("This is the standard leading order result")
blk = s[i0:i1]
blk = blk.replace(r"\sum_{n=1}^{6}{\cal A}^{a}_{(n)i}(k)", r"\sum_{n=\rev{0}}^{\rev{5}}{\cal A}^{a}_{(n)i}(k)")
for n in range(1, 7):
    blk = blk.replace(r"{\cal A}^{a}_{(%d)i}" % n, r"{\cal A}^{a}_{\rev{(%d)}i}" % (n - 1))
blk = blk.replace(r"{\cal A}^{\dagger a}_{(1)i}", r"{\cal A}^{\dagger a}_{\rev{(0)}i}")
blk = blk.replace(r"${\cal A}_{(1)}$ is of order $g$", r"${\cal A}_{\rev{(0)}}$ is of order $g$")
assert blk.count(r"\rev{(") >= 14, blk.count(r"\rev{(")
s = s[:i0] + blk + s[i1:]

# ---------------- Sec. 5 ----------------
rep(r"""Hence the totally symmetrised quartic terms vanish identically,
\begin{align}\label{eq:rho3cancel}""", r"""Hence the totally symmetrised \rev{cubic} terms vanish identically,
\begin{align}\label{eq:rho3cancel}""")
rep("Groupss", r"\rev{Groups}")
rep("termss", r"\rev{terms}")
rep("doesnot", r"\rev{does not}")

# ---------------- Sec. 6.1: Eq. (6.3) (issue 1) ----------------
rep(r"""We change variables to $\v r=\v w-\v v$, $\v u=\v w'-\v w$ and $\v Z=\frac{1}{2}(\v z+\v z')$. The integral over $\v r$ is carried using the following identity
\begin{align}\label{eq:rint}
\int d^{d}r\,\frac{r^{m}\,(r+u)^{m'}}{\v r^{2}\,(\v r+\v u)^{2}}
&=""", r"""We change variables to $\v r=\v w-\v v$, $\v u=\v w'-\v w$ and $\v Z=\frac{1}{2}(\v z+\v z')$. \rev{In two
dimensions the integral over $\v r$ is
$\int d^{2}r\,r^{m}(r+u)^{m'}/[\v r^{2}(\v r+\v u)^{2}]=\int d^{2}k\,e^{-i\v k\cdot\v u}\,k^{m}k^{m'}/(\v k^{2})^{2}$.
It diverges at large $|\v r|$, i.e.\ at small $\v k$: the divergence is infrared. We continue it to
$d=2-\epsilon$ in momentum space, so that the kernels are the $d$-dimensional Fourier transforms of
$k^{m}/\v k^{2}$, with the $\overline{\rm MS}$ convention used for $\mf A^{(3)}$ in Eq.~\eqref{grhoposition}.
The $\v k$ integral converges for $d>2$ and}
\begin{align}\label{eq:rint}
\rev{\int d^{d}k\,e^{-i\v k\cdot\v u}\,\frac{k^{m}\,k^{m'}}{(\v k^{2})^{2}}}
&=""")
rep(r"""&=-\frac{\pi}{2}\Big[\frac{2}{\epsilon}+2\gamma_{E}+\log\frac{\v u^{2}\mu_{\overline{\rm MS}}^{2}}{4}\Big]\delta^{mm'}-\pi\,\frac{u^{m}u^{m'}}{\v u^{2}}+O(\epsilon)\,.
\end{align}""", r"""&=-\frac{\pi}{2}\Big[\frac{2}{\epsilon}+2\gamma_{E}+\log\frac{\v u^{2}\mu_{\overline{\rm MS}}^{2}}{4}\Big]\delta^{mm'}-\pi\,\frac{u^{m}u^{m'}}{\v u^{2}}+O(\epsilon)\,.
\end{align}
\rev{The pole is infrared, $1/\epsilon=1/\epsilon_{\rm IR}$. Continuing instead the coordinate form with
two-dimensional kernels would give a pole of the opposite sign and different constants, because that
continuation treats the kernels and the measure inconsistently. The pole multiplies the tensors of
Eq.~\eqref{eq:polsum}, which are contracted in $d_{\perp}=2-\epsilon$ dimensions. The $O(\epsilon)$ part of
$d_{\perp}$ times the pole is what produces the second term of Eq.~\eqref{eq:GIIRIVr}, and the bracket that
multiplies $\hat{\mathcal P}_{gg}$ is the same as in Eq.~\eqref{eq:rint}.}""")

# plus prescription remark (issue 6)
rep(r"""Here $f(\xi)$ is the whole $\xi$-dependent integrand and the collinear term is""",
    r"""Here $f(\xi)$ is the whole $\xi$-dependent integrand\rev{, including the phase
$e^{-i\v k\cdot(\v z-\v z')/\xi}$. This phase has no limit at $\xi\to0$ for fixed coordinates, so $f(0)$
denotes the limit taken after the transverse integrals have been done. This limit exists and is given by
Eq.~\eqref{eq:GIIRIVbfkl}.} The collinear term is""")

# ---------------- Sec. 6.2 ----------------
rep(r"""The $\beta_{0}$ of the running coupling appears instead with the $\frac{\beta_{0}}{2}\delta(1-\xi)$ term of the collinear term and it is explained in Sec.~\ref{subsec:dglaprc}.""",
    r"""The $\beta_{0}$ of the running coupling appears instead \chk{through the ultraviolet pole of the self energy of
the measured gluon, Eq.~\eqref{eq:Norm11}}, as explained in Sec.~\ref{subsec:dglaprc}.""")

# ---------------- Sec. 6.3: pole balance with UV and IR kept apart (issues 1, 2) ----------------
i0, i1 = cut("We now collect the remaining poles and obtain the DGLAP and running coupling terms.",
             r"The collinear term in Eq.~\eqref{eq:collinearbare} carries the pole")
s = s[:i0] + r"""We now collect the remaining poles and obtain the DGLAP and running coupling terms. {\chkon The poles
are of two kinds and we keep them apart. Groups I.II and I.V carry ultraviolet poles, $1/\epsilon_{\rm UV}$,
from large loop momenta. The end point $\xi\to1$ of Group II.IV, Eq.~\eqref{eq:GIIRIVjimwlk}, carries an
infrared pole, $1/\epsilon_{\rm IR}$. A third contribution is the self energy of the measured gluon,
Eq.~\eqref{eq:Norm11}. Its transverse integral is scaleless, $\int d^{d}\v p/\v p^{2}=2\pi(1/\epsilon_{\rm
UV}-1/\epsilon_{\rm IR})$, and it enters the cross section as $-\braket{(\Psi)_{gg}|(\Psi)_{gg}}$ times the
leading order term. In units of $\frac{g^{2}N_{c}}{4\pi^{2}}\frac{2}{\epsilon}\frac{d^{3}N_{\rm LO}}{d^{3}k}$
the coefficients are
\begin{align}\label{eq:polebalance}
{\rm UV}:&\quad\underbrace{-\ln\frac{k^{+}}{\Lambda}+\frac{11}{6}+\frac{1}{2}\ln\Big(1-\frac{k^{+}}{\vee}\Big)}_{\rm I.II}
\;\underbrace{+\,2\ln\frac{k^{+}}{\Lambda}-\frac{11}{6}}_{\rm I.V}
\;\underbrace{-\ln\frac{k^{+}}{\Lambda}+\frac{11}{12}}_{\rm self\ energy}
=\frac{11}{12}+\frac{1}{2}\ln\Big(1-\frac{k^{+}}{\vee}\Big)\,,\notag\\
{\rm IR}:&\quad\underbrace{-\ln\frac{k^{+}}{\Lambda}-\ln\Big(1-\frac{k^{+}}{\vee}\Big)}_{\rm II.IV\ (\xi\to1)}
\;\underbrace{+\ln\frac{k^{+}}{\Lambda}-\frac{11}{12}}_{\rm self\ energy}
=-\frac{11}{12}-\ln\Big(1-\frac{k^{+}}{\vee}\Big)\,.
\end{align}
The poles proportional to $\ln(k^{+}/\Lambda)$ cancel separately among the ultraviolet and among the infrared
poles, so no rapidity logarithm multiplies a pole. For $\epsilon_{\rm UV}=\epsilon_{\rm IR}$ the self energy
drops out and the sum of the two lines, $-\frac{1}{2}\ln(1-k^{+}/\vee)$, is the single-$\epsilon$ count, which
vanishes for $\vee\to\infty$. Since $\frac{11}{12}N_{c}=\frac{\beta_{0}}{4}$, the remaining ultraviolet pole is
$\frac{g^{2}\beta_{0}}{16\pi^{2}}\frac{2}{\epsilon_{\rm UV}}\frac{d^{3}N_{\rm LO}}{d^{3}k}$. This is where the
renormalisation of the coupling enters: the coupling in the leading order cross section is the bare one, and
in the $\overline{\rm MS}$ scheme
\begin{align}\label{eq:gren}
g_{0}^{2}=\mu^{\epsilon}\,g^{2}(\mu_{\overline{\rm MS}})\Big[1-\frac{g^{2}\beta_{0}}{16\pi^{2}}\,\frac{2}{\epsilon_{\rm UV}}\Big]\,,
\end{align}
with $2/\epsilon$ in $d_{\perp}=2-\epsilon$ playing the role of $1/\epsilon$ in $d=4-2\epsilon$. The counterterm
cancels the ultraviolet pole. The remaining infrared pole, $-\frac{11}{12}$, is the $\frac{\beta_{0}}{2}\delta(1-\xi)$
term of the gluon splitting function and is absorbed below together with the collinear pole.}

""" + s[i1:]

i0, i1 = cut("It comes from a large separation of the two outgoing gluon",
             "The term with the addition is the DGLAP\nterm,")
s = s[:i0] + r"""It comes from a large separation of the two outgoing gluon (small relative transverse momentum) and is infrared.
{\chkon Together with the infrared pole of the self energy in Eq.~\eqref{eq:polebalance}, it gives the pole with
the full splitting function, $\tilde{\mathcal P}_{gg}+\frac{\beta_{0}}{2}\delta(1-\xi)$.} It is the collinear
divergence of the final state splitting of the measured gluon and we absorb it into the fragmentation function
of the measured gluon in the $\overline{\rm MS}$ scheme. \rev{Single inclusive gluon production is therefore
defined only together with a fragmentation function, or a jet definition, for the measured gluon. For the
production of a hadron $h$ with momentum $p$,
\begin{align}\label{eq:fragfact}
\frac{d^{3}N_{h}}{d^{3}p}=\int_{\zeta_{\rm min}}^{1}\frac{d\zeta}{\zeta^{3}}\,D_{h/g}(\zeta,\mu_{\overline{\rm MS}})\,
\frac{d^{3}N}{d^{3}k}\bigg|_{k=p/\zeta}\,,
\end{align}
which is $\int d\zeta\,\zeta^{-2}D_{h/g}\,dN/(dy\,d^{2}\v k)$ for the cross section per unit rapidity. The pole
is removed by the renormalisation of the bare fragmentation function,
\begin{align}\label{eq:FFren}
D^{(0)}_{h/g}(\zeta)=D_{h/g}(\zeta,\mu_{\overline{\rm MS}})+\frac{\alpha_{s}}{2\pi}\,\frac{2}{\epsilon_{\rm IR}}
\int_{\zeta}^{1}\frac{d\xi}{\xi}\,\mathcal P_{gg}(\xi)\,D_{h/g}\Big(\frac{\zeta}{\xi},\mu_{\overline{\rm MS}}\Big)\,,
\end{align}
with $\mathcal P_{gg}$ of Eq.~\eqref{eq:PggDGLAP}.} The finite part is the collinear term in
Eq.~\eqref{eq:collinearbare} without $\frac{2}{\epsilon}$.

\chk{Neither the coupling counterterm nor the self energy comes with a scale, so the finite part of the collinear
term is $\tilde{\mathcal P}_{gg}$ times the bracket $[2\gamma_{E}+\ln((\v z'-\v z)^{2}\mu^{2}_{\overline{\rm MS}}/4\xi^{2})]$.
We split it into a DGLAP part, which carries the full splitting function, and a running coupling part, by adding
and subtracting $\frac{\beta_{0}}{2}\delta(1-\xi)$ in the finite part.} This separates the $\beta_{0}$ terms into a DGLAP part and a running coupling part. """ + s[i1:]

# Q^2 justification and comparison (issue 2)
rep(r"""where $Q^{2}=\frac{4e^{-2\gamma_{E}}}{(\v z'-\v z)^{2}}$. The dependence of the running coupling term on the scale compensates the running of
$g^{2}(\mu_{\overline{\rm MS}})$ in the leading order cross section.""",
    r"""where $Q^{2}=\frac{4e^{-2\gamma_{E}}}{(\v z'-\v z)^{2}}$. The dependence of the running coupling term on the scale compensates the running of
$g^{2}(\mu_{\overline{\rm MS}})$ in the leading order cross section. {\chkon The separation of $\mathcal O(\alpha_{s}\beta_{0})$
terms between the DGLAP and running coupling parts is not unique: moving a finite term $\beta_{0}c\,\delta(1-\xi)$ from one to
the other rescales $Q^{2}$ by $e^{2c}$, and only the sum is physical. With the present choice the running coupling term carries the
same transverse logarithm as the collinear term at $\xi=1$, and $Q^{2}$ is set by $|\v z-\v z'|$, the separation of the measured
gluon in the amplitude and in the conjugate amplitude. This variable is conjugate to $\v k$, and the Fourier transform of
Eq.~\eqref{i8} maps $\ln[(\v z-\v z')^{2}\mu^{2}e^{2\gamma_{E}}/4]$ onto $-\ln(\v k^{2}/\mu^{2})$. Up to terms without a large
logarithm, $Q^{2}$ is therefore the momentum of the produced gluon, $Q^{2}\simeq\v k^{2}$. This differs from the scales at the emission
vertices found by Horowitz and Kovchegov~\cite{Horowitz:2010yg}, who resum the quark bubble chains with the
Brodsky--Lepage--Mackenzie prescription and obtain several couplings, running with the momenta exchanged with the projectile and with
the target. At fixed order and with $N_{f}=0$, as here, the $\beta_{0}$ terms cannot distinguish between these scales, which differ by
terms of order $\alpha_{s}\beta_{0}$ without a large logarithm. As in the NLO JIMWLK Hamiltonian~\cite{Kovner:2023vsy}, part of the
$\beta_{0}$ terms belongs to the DGLAP evolution of the measured gluon, here the $\frac{\beta_{0}}{2}\delta(1-\xi)$ term of
Eq.~\eqref{eq:PggDGLAP}, and only the rest is running of the coupling.}""")
rep(r"""In summary, the ultraviolet poles cancel between Groups I.II and I.V, the poles proportional to $\log(k^{+}/\Lambda)$ cancel within the JIMWLK term and the collinear pole of the real splitting is absorbed into the fragmentation function.""",
    r"""In summary, \chk{the ultraviolet poles of Groups I.II and I.V and of the self energy of the measured gluon leave a pole proportional to $\beta_{0}$, which is removed by the renormalisation of the coupling, Eq.~\eqref{eq:gren}; the poles proportional to $\ln(k^{+}/\Lambda)$ cancel among the ultraviolet and among the infrared poles; and the collinear pole, with the infrared pole of the self energy, is absorbed into the fragmentation function, Eq.~\eqref{eq:FFren}.}""")

# ---------------- Appendices ----------------
rep(r""" a_{i}^{a}(k^{+},\, \mathbf{k})\left|0\right\rangle =0,\qquad\qquad b_{i}^{\alpha}(k^{+},\, \mathbf{k})\left|0\right\rangle =0,\qquad\qquad d_{i}^{\alpha}(k^{+},\, \mathbf{k})\left|0\right\rangle =0,""",
    r""" a_{i}^{a}(k^{+},\, \mathbf{k})\left|0\right\rangle =0,""")
rep("Additionally, we will use the following three eigenstates of free Hamiltonian:",
    r"Additionally, we will use the following \rev{two} eigenstates of free Hamiltonian\rev{ (there are no quarks, $N_{f}=0$)}:")
i0, i1 = cut(r"""\item Quark anti-quark state:""", r"""\end{itemize}""")
s = s[:i0] + s[i1:]
rep(r"""H_{int}=H_{g}+H_{gqq}+H_{ggg}+H_{gggg}+H_{ggqq}+H_{qq-inst}+H_{gg-inst}+H_{gq}+H_{V}.""",
    r"""H_{int}=H_{g}+H_{ggg}+H_{gggg}+H_{gg-inst}+H_{gggg-inst}+H_{V}.""")
rep(r"""\left(f^{abc}\frac{1}{\partial^{+}}(\overline{A}_{j}^{b}\partial^{+}\overline{A}_{j}^{c})+2\frac{1}{\partial^{+}}(\overline{\Psi}_{+}^{\dagger}t^{a}\overline{\Psi}_{+})\right),""",
    r"""f^{abc}\frac{1}{\partial^{+}}(\overline{A}_{j}^{b}\partial^{+}\overline{A}_{j}^{c}),""")
rep(r"""\left(f^{ade}\frac{1}{\partial^{+}}(\overline{A}_{j}^{d}\partial^{+}\overline{A}_{j}^{e})+2\frac{1}{\partial^{+}}(\overline{\Psi}_{+}^{\dagger}t^{a}\overline{\Psi}_{+})\right),""",
    r"""f^{ade}\frac{1}{\partial^{+}}(\overline{A}_{j}^{d}\partial^{+}\overline{A}_{j}^{e}),""")
rep(r"""&+\left.\left(\mathbf{p}^{i}+\mathbf{q}^{i}+\frac{p^{+}+q^{+}}{q^{+}-p^{+}}\mathbf{k}^{i}\right)a_{i}^{a\dagger}(k)a_{j}^{b\dagger}(p)a_{j}^{c}(q)\delta^{(3)}(k+p-q),\,+\,h.c.\right]""",
    r"""&+\left.\left(\mathbf{p}^{i}+\mathbf{q}^{i}\revbin{-}\frac{p^{+}+q^{+}}{q^{+}-p^{+}}\mathbf{k}^{i}\right)a_{i}^{a\dagger}(k)a_{j}^{b\dagger}(p)a_{j}^{c}(q)\delta^{(3)}(k+p-q)\,+\,h.c.\right]""")
rep("\\newpage \n\\section{The CGC Hamiltonian", "\\section{The CGC Hamiltonian")
# D.9: integral without right-hand side
i0 = s.index(r"""\begin{align}
    \int\, d^{2}k\, d^{2}p\, \int_{x,z}\, e^{ik\cdot (x-z')}""")
i1 = s.index(r"\end{align}", i0) + len(r"\end{align}") + 1
s = s[:i0] + s[i1:]
rep("Some of the integrals are defined as Cauchy principal value.",
    r"Some of the integrals are defined as Cauchy principal value\rev{, see the discussion before Eq.~\eqref{onegrho1}}.")
# empty App. F
rep("\\section{Plus prescription}\\label{app:plusprescrip}\n\n", "")
# App. E.2 steps
rep(r"""Each of the twelve terms~\eqref{eq:app3a2}-\eqref{eq:app3bp4} vanishes once the valence charges are
symmetrised and so the symmetrised cubic terms proportional to $\ln(k^{+}/\Lambda)$ cancel.""",
    r"""Each of the twelve terms~\eqref{eq:app3a2}-\eqref{eq:app3bp4} vanishes once the valence charges are
symmetrised and so the symmetrised cubic terms proportional to $\ln(k^{+}/\Lambda)$ cancel. \rev{The kernel of
$X_{\alpha}$ is symmetric under $\v x\leftrightarrow\v y$, but those of $X_{\beta}$, $X_{\alpha'}$ and $X_{\beta'}$ are
not. The cancellation does not use this symmetry: with commuting charges, $f^{abc}X$ vanishes at fixed $\v x'$,
$\v x$ and $\v y$ for each of the twelve expressions, so no relabelling of the integration variables is needed. The
only step is the antisymmetry of $f^{abc}$. For example, in $X_{\beta}^{(2)}$, Eq.~\eqref{eq:app3b2}, the terms with
$U^{de}(\v x')U^{da}(\v w)$ give, with $f^{abc}\rho^{b}(\v y)\rho^{c}(\v x)=-f^{abc}\rho^{b}(\v x)\rho^{c}(\v y)$,
\begin{align}
f^{abc}\big[-\rho^{e}(\v x')\rho^{b}(\v x)\rho^{c}(\v y)+\rho^{e}(\v x')\rho^{b}(\v y)\rho^{c}(\v x)
-2\rho^{b}(\v y)\rho^{e}(\v x')\rho^{c}(\v x)\big]=(-1-1+2)\,f^{abc}\rho^{e}(\v x')\rho^{b}(\v x)\rho^{c}(\v y)=0\,,
\end{align}
and the terms with $U^{de}(\v w')U^{da}(\v w)$ give $(1+1-2)f^{abc}\rho^{e}(\v x')\rho^{b}(\v x)\rho^{c}(\v y)=0$. In the
terms with three and four Wilson lines the indices $b$ and $c$ of $f^{abc}$ sit on Wilson lines; exchanging them,
together with the dummy indices of the charges, pairs the terms in the same way. We have checked numerically, with
three commuting $SU(3)$ charges at fixed points and random Wilson lines, that each of the twelve expressions
vanishes to machine precision, while without symmetrisation they do not.}""")

# figures: avoid blank areas
rep(r"\begin{figure}[h]", r"\begin{figure}[htbp]", 2)

open(P, 'w').write(s)
print('edits2 ok')
