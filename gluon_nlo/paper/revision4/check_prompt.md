You are checking a JHEP manuscript in theoretical high-energy QCD, line by line, before submission:
"Single inclusive gluon production at central rapidity at next-to-leading order in the Colour Glass Condensate".
Attached: the LaTeX source (draft.tex), the compiled PDF, ref.bib, and the paper that defines the evolution operator Omega
(arXiv:2607.18373, cited as Radhakrishnan:2026bxy). Optionally also Lublinsky-Mulian arXiv:1610.03453 (NLO JIMWLK from the
light-cone wave function), which the paper compares with.

SCOPE: Sections 2 to 8 and all appendices. Skip the Introduction (Section 1) and the abstract.

SETUP OF THE PAPER (for orientation, do not take it as verified):
- Dilute projectile with valence colour charges rho^a(x) (operators, [rho^a(x),rho^b(y)] = i f^{abc} rho^c(x) delta(x-y)),
  dense target described by adjoint Wilson lines U(x). Pure Yang-Mills, light-cone gauge, eikonal approximation.
- Longitudinal cut-offs Lambda < p^+ < vee. Kernel K(u) = u/u^2. Dimensional regularisation d_perp = 2 - epsilon, MS-bar.
- Omega is a unitary operator, a normal-ordered series in soft gluon operators with rho-dependent coefficients N, A, B, C,
  fixed by unitarity and by matching Omega|vacuum> and Omega|one gluon> to light-cone perturbation theory.
- The cross section at order g^4 is split into Group I (virtual, one gluon in the final state), Group II (diagonal real terms)
  and Group III (interference real terms), each with terms I, II, III, ...
- Section 5: rapidity logarithms -> BFKL (projectile) and JIMWLK (target), split at k^+.
- Section 6: UV poles cancel between Groups I.II and I.V; the collinear pole goes into the fragmentation function (MS-bar);
  DGLAP and running-coupling terms; mu independence.
- Section 7: finite terms for Lambda -> 0, vee -> infinity, averaged over a colour singlet projectile
  (two-charge part via <rho^f rho^f>, three-charge part via the d^{abc} structure); Group I.IV cancels Group III.I;
  combined terms (A) and (B); the finite cross section.

WHAT TO CHECK - every equation, not a sample:
1. Algebra. Re-derive each equation from the ones it cites: signs, factors of 2, pi, i, sqrt(k^+), g, N_c, 1/(N_c^2-1),
   integration limits, plus prescriptions, Fourier conventions, the change of variables xi = p^+/k^+, symmetrisation of
   rho products and the commutator terms they produce, Hermitian conjugates and "+ c.c.".
2. Calculations you can verify by computer: do it. Use Python (numpy/sympy/mpmath) or similar:
   - colour identities and colour-singlet averages with explicit SU(3) generators and random Wilson lines;
   - transverse Fourier transforms and the integrals in the Fourier-transform appendix, numerically;
   - the longitudinal integrals (e.g. the origin of 11/6, 67/9 - pi^2/3, the plus prescriptions);
   - the pole bookkeeping in Section 6 (coefficients of log(k^+/Lambda), log(1 - k^+/vee), beta_0 = 11 N_c/3).
   Show the code and the numbers for each check.
3. Consistency across the paper: the same object must have the same prefactor, sign, label and notation everywhere;
   averaged equations must follow from the unaveraged ones; every cancellation that is claimed must actually happen;
   every \eqref must point to the right equation.
4. Physics. For each claim, say whether it is correct, plausible but not shown, or wrong. In particular:
   the eikonal treatment, the normalisation N, unitarity of Omega, the colour-singlet averaging (and the dropped
   antisymmetric three-point part F), the BFKL/JIMWLK identification and its coefficients, the UV cancellation and the
   statement that no rapidity logarithm multiplies a pole, the treatment of epsilon_UV = epsilon_IR, the DGLAP and
   running-coupling terms and mu independence, the comparison with NLO JIMWLK, and the claims in the conclusions.
   The principal-value prescription for vanishing energy denominators is a stated choice of the authors; report only an
   actual inconsistency in how it is used, not that it is a choice.
5. Writing. JHEP standard, British spelling, plain and short sentences. Flag unclear or ungrammatical sentences, undefined
   symbols, inconsistent notation (e.g. log vs ln, \Tilde vs \tilde), missing punctuation after equations, broken or
   overfull equations, figure and caption problems, and citation problems. Give the corrected sentence.

RULES:
- Work section by section, in order, and do not stop early. If the context runs short, finish the current section, report
  it, and say exactly where to resume.
- Never mark something as verified unless you actually re-derived or computed it. If you could not check it, say
  "not checked" and why. Do not guess.
- Do not rewrite the paper. Report problems and give the minimal fix (corrected equation or sentence).

OUTPUT:
A. For each section: a table with one row per equation (label or number): status (verified / error / typo / not checked),
   and for errors the corrected expression and how you found it.
B. A list of physics issues, most serious first, each with location, confidence (high/medium/low) and suggested fix.
C. A list of writing fixes, grouped by section, each as "original -> corrected".
D. A short summary: the errors that change a result, then those that only change notation or text.
