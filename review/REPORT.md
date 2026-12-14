# Referee report: "Single inclusive gluon production at mid rapidity at NLO in the Colour Glass Condensate"

Scope: Sections 2-7 and Appendices A-E. Introduction and Conclusions not refereed, as you asked.
Companion files:
- `index.md`: section list, conventions, dependency chain, and a table of all 301 equations with what I did to each.
- `NOTES_running.md`: my raw notes in reading order, including the corrections I made to my own earlier mistakes.
- `checks/`: the scripts behind every numerical statement below (Python, numpy/scipy/mpmath). Each runs standalone: `python3 checks/<name>.py`.

Page references give the printed page number (at the foot of the page) and, in brackets, the PDF page. PDF page = printed + 2.

How sure I am, in three levels:
- **Derived**: I re-derived the step myself (by hand or symbolically) and got the paper's result.
- **Numerical**: I evaluated both sides at random inputs, or for random SU(3) Wilson lines, and they agree to rounding error.
- **Plausible**: I read it and it fits the neighbouring equations, but I did not re-derive it.

---

## 1. Summary

The core machinery checks out wherever I tested it:
- the Hamiltonian matrix elements;
- the light-cone wave functions and their Fourier transforms;
- the unitarity relations of the evolution operator;
- the leading-order cross section;
- the BFKL and JIMWLK rapidity logarithms (both reproduced exactly, the JIMWLK one numerically for every kernel);
- the UV and collinear pole bookkeeping in Sec 6;
- every colour average I tested in Sec 7.

I found **one genuine error in a printed equation**: a sign in the three-gluon vertex, (2.18) and (B.8). It does not propagate, because the matrix element (C.3) that is actually used is correct.

The **two most important open points** are conceptual, not algebraic:
1. Several energy denominators can vanish inside the integration region. The paper treats them as principal values without saying why (issue 2).
2. The ultraviolet renormalisation (coupling counterterm and external self energy) and the origin of the β0/2 δ(1−ξ) term are asserted, not shown (issue 4).

About 40 equations, mostly the long finite kernels of Sec 7 and the cubic-term cancellation of App. E.2, are **not verified**. Section 5 lists them.

**Three things I flagged earlier turned out to be my own mistakes. I've withdrawn them** (Section 4 explains each), so you can see that they were considered and found correct.

---

## 2. Issues

### Issue 1: sign error in the three-gluon vertex
- **Location:** Eq. (2.18), printed p. 3 (PDF 5), and its copy (B.8), printed p. 65 (PDF 67). Second line of H_ggg.
- **Severity:** ERROR in the printed equation. It does not propagate: the matrix element (C.3) used afterwards is correct.
- **Paper says:** the term a†(k) a†(p) a(q) δ(k + p − q) has the coefficient `p^i + q^i + (p⁺+q⁺)/(q⁺−p⁺) k^i`.
- **I get:** `p^i + q^i − (p⁺+q⁺)/(q⁺−p⁺) k^i`.
- **How I found it:**
  - On the light cone, the transverse parts of a vertex must not change under a transverse boost, which shifts every momentum as v → v + β v⁺.
  - Here k⁺ = q⁺ − p⁺. With the printed "+", the coefficient shifts by 2β(p⁺+q⁺), which is not zero. With "−", the shift is zero.
  - The first line of (2.18) passes the same test.
  - Starting from (2.18) with the "−" sign, I re-derived (C.3) exactly, including the 8π^{3/2}. The printed sign does not give (C.3).
  - (C.3) is itself boost-invariant. It also feeds (3.47), (3.51) and (3.68), all of which I checked numerically (issue-free).
- **Fix:** change "+" to "−" in front of (p⁺+q⁺)/(q⁺−p⁺) k^i in (2.18) and (B.8). (B.8) also has a stray comma before "+h.c.".

### Issue 2: energy denominators that vanish inside the integration region; principal value not justified
- **Location:**
  - one-gluon incoming state, Eqs. (3.41)-(3.66), printed pp. 12-15 (PDF 14-17), e.g. the factors 1/(p² − ξk²) in (3.48), (3.52), (3.64), (3.66);
  - the coefficient B3, Eqs. (3.89)-(3.91), printed pp. 19-20;
  - Fourier transforms (D.3)-(D.5), printed p. 66, with the sentence "Some of the integrals are defined as Cauchy principal value."
- **Severity:** UNCLEAR. This could become an ERROR, depending on the authors' answer.
- **What happens:**
  - For an incoming gluon of momentum k that ends up as a gluon of momentum p (plus momentum p⁺ = ξk⁺, the rest absorbed by the static valence charges), the denominator is E_g(k) − E_g(p) = (ξk² − p²)/(2ξk⁺).
  - This is zero on the circle |p| = √ξ |k|. That circle lies inside the integration region, so the intermediate state is exactly degenerate with the initial state.
  - The coordinate-space forms have the matching singularity, e.g. 1/[(x−z′)² − ξ(x−z)²] in (3.49), (3.53), (3.66).
  - The paper never says how to handle the pole. App. D only says that some transforms are principal values.
- **Why it matters:**
  - For an incoming state, perturbation theory comes with a definite prescription: 1/(E − H + iε).
  - That prescription equals the principal value minus iπ times an energy-conserving delta function. The delta-function part is real, on-shell scattering of the soft gluon off the valence charges.
  - Dropping it is a choice that needs an argument. In the interference terms of Group I, e.g. (4.36) with B3, the coefficients are operators and are multiplied by other complex amplitudes, so the delta-function piece need not cancel when "+ c.c." is added.
- **I could not decide** whether the dropped piece changes the final answer. Doing so would need the full set of B3 and C1 terms through Sec 7.
- **Suggested fix:** state the prescription explicitly. Then either show that the iπδ part cancels in the cross section (for example between the term and its complex conjugate, or against a forward-scattering counterpart), or keep it.

### Issue 3: soft-window cut on the plus momentum carried by the exchanged line
- **Location:** Figure 3 and its caption, printed p. 12 (PDF 14). Integration limits in (3.47) (lower limit k⁺+Λ) and (3.51) (upper limit k⁺−Λ); the Θ(p⁺−k⁺−Λ), Θ(k⁺−p⁺−Λ) factors in (3.89)/(3.90).
- **Severity:** UNCLEAR.
- **What happens:** the paper requires the plus momentum passed to or from the valence charges to lie in the soft window, Λ < |p⁺ − k⁺|. That removes a band of width 2Λ around p⁺ = k⁺. The integrands have 1/(1−ξ) factors there, so this cut produces logarithms of Λ, which then feed the JIMWLK term in Sec 5.4.
- **Gap:** the cut is stated, not derived. The line that carries |p⁺ − k⁺| is not an external soft gluon (it is absorbed by the valence charge, or is an instantaneous line). I would like to see why it is subject to the same window, and a check that the ln Λ terms it produces have exactly the coefficient needed for JIMWLK. Sec 5.4 passes my JIMWLK check, which is indirect evidence that the bookkeeping is consistent. It does not justify the cut.
- **Suggested fix:** add a short derivation or argument (e.g. from how the plus momentum of the valence charge is treated in the eikonal limit), or cite where it is shown in Ref. [1].

### Issue 4: UV renormalisation is not written out; β0/2 δ(1−ξ) is supplied by a sentence
- **Location:** Sec 6.2-6.3, printed pp. 37-40 (PDF 39-42); Eqs. (6.17), (6.21)-(6.27); and (3.77), printed p. 17 (PDF 19).
- **Severity:** UNCLEAR (conceptual gap; the final formulas may well be right).
- **What I checked:**
  - The UV poles of Groups I.II and I.V cancel each other completely. The 11/3 cancels exactly in (6.16)+(6.13) → (6.17). (Derived.)
  - The polarisation sum in (3.77) gives P_gg/(2N_c), and the longitudinal integral gives 2 ln(k⁺/Λ) − 11/6. (Derived.) The paper then sets (3.77) to zero because it is scaleless.
  - In dimensional regularisation, "scaleless = 0" means a UV pole and an IR pole cancel each other.
- **Gap:**
  - The text says (p. 39): "Neither the coupling counterterm nor the self energy comes with a scale…". The β0/2 δ(1−ξ) needed to turn the regularised P̃_gg into the full P_gg in (6.21)-(6.22) is then added and subtracted by hand.
  - For this to be right, the UV half of the scaleless self energy must cancel the coupling counterterm (or the coupling must not need renormalising at this order, which needs saying). Its IR half must then supply exactly β0/2 δ(1−ξ) to the collinear pole.
  - None of this is written down, and the external-gluon self energy (wave-function renormalisation of the measured gluon) never appears explicitly.
- **Suggested fix:** write the counterterm and the self-energy insertion explicitly. Separate UV and IR poles in (3.77) instead of setting it to zero. Show that the δ(1−ξ) coefficient in (6.21) comes out as β0/2.

### Issue 5: running-coupling scale; no comparison with known results
- **Location:** (6.25)-(6.27), printed p. 40 (PDF 42).
- **Severity:** UNCLEAR.
- **What the paper gets:** the running-coupling term turns g² into α_s(Q) with Q² = 4e^{−2γ_E}/(z′−z)². That is a single scale set by the size of the measured gluon's dipole. I checked the algebra of (6.26)-(6.27), including the e^{−2γ_E}, and it is right.
- **Gap:** the known running-coupling corrections to LO gluon production have a more involved structure. From memory, I am thinking of Horowitz and Kovchegov, Nucl. Phys. A 849 (2011), and the related Kovchegov-Weigert and Balitsky running-coupling BK papers. Horowitz-Kovchegov find a "triumvirate" α_s(Λ₁²)α_s(Λ₂²)/α_s(Q²) in k_T-factorised form. I am relying on memory for these and did not compare formulas term by term.
- Part of the difference may be a matter of scheme, or may sit in finite terms of Group I.V that the paper keeps in Sec 7, but the paper does not discuss it.
- **Suggested fix:** state which β0 terms were assigned to the coupling and which to DGLAP, and compare with the literature result (or explain why the setups differ).

### Issue 6: subtraction point in (7.14)
- **Location:** Eq. (7.14), printed p. 46 (PDF 48).
- **Severity:** UNCLEAR (minor).
- **What happens:** the colour factor of the first term is [−f^{adc} f^{fbe} U^{db}(x) U^{ce}(z) + N_c U^{af}(y)]. The subtraction is at the valence point y, whereas (6.14) uses the gluon point. The paper compensates with the explicit second term ∝ N_c [U^{af}(y) − U^{af}(x)] in the same equation, so the bookkeeping is visible.
- **Not verified:** (a) that the kernel of that compensating term is the one the add-and-subtract produces; (b) that the first term is integrable as z → x when the colour factor no longer vanishes there (some kernel pieces behave like 1/|x−z|²).
- **Suggested fix:** one sentence explaining the choice of y and showing integrability at z → x.

### Issue 7: malformed formulas in App. D
- **Location:** (D.8) and (D.9), printed p. 66 (PDF 68).
- **Severity:** MINOR (UNCLEAR if (D.8) is used anywhere).
- **What's wrong:**
  - (D.8): the left side integrates over x, y, z, but the right side depends on x, y, z. As written, the p-integral of k^i/(k² p²) log(p²/k²) is also IR divergent.
  - (D.9): an orphan line starting with "×", not a complete equation.
- **Suggested fix:** correct (D.8) (drop the ∫_{x,y,z} on the left, and state the regularisation), and remove or complete (D.9).

### Issue 8: undefined symbol in (3.53)
- **Location:** (3.53), printed p. 13-14 (PDF 15-16).
- **Severity:** MINOR.
- **What's wrong:** the denominator contains "ξX²". X is never defined. From (D.5), and by comparing with (3.49), it should be (x − z)².

### Issue 9: quark terms in a pure Yang-Mills calculation
- **Location:** (A.7), (B.3), (B.4), (B.6), printed pp. 63-65.
- **Severity:** MINOR.
- **What's wrong:** the paper sets N_f = 0 (Sec 2.2), yet App. A defines quark states and App. B keeps H_gqq, H_qq-inst, H_gq and the Ψ̄ t Ψ pieces of H_g and H_gg-inst. They are never used.
- **Fix:** drop them, or say they are kept for a later N_f ≠ 0 extension.

### Issue 10: notation slips that can mislead
- **Severity:** MINOR. Each item below is a small fix.
- **(4.33), printed p. 25:** the conjugate LO amplitude is called A†_(0), but the LO amplitude is A_(1) everywhere else, e.g. (4.13), (4.25).
- **After (3.5), printed p. 6:** "This gives five relations". The bracket multiplying a†a gives a sixth condition: the Hermitian part of B3 is fixed by A1, A2 and C1. It is not listed. It is harmless, but it would be a useful independent check of (3.89)-(3.91), which I did not carry out.
- **Upper cutoff symbol "∨":** used throughout, and looks like a broken macro.
- **Logs:** "log" and "ln" both mean the natural log.
- **Metric signature:** never stated; it is implied (+,−,−,−) by p⁻ = p²/2p⁺.
- **Fourier conventions:** operators and c-numbers use opposite signs, (2.3) vs (2.15). This is consistent, but worth one sentence.
- **Typos:**
  - "kernals" (printed p. 49);
  - "All regrouping all the cubic terms" (printed p. 68, before (E.5));
  - "belongs to the JIMWLK term 5.4" → "Sec. 5.4" (printed p. 38);
  - "All the terms in Group III contains" (printed p. 28).

### Issue 11: reliance on an unpublished or unverifiable reference
- **Location:** throughout Secs 2-3 ("The coefficients of order g and g² were derived in [1]"); Ref. [1] is arXiv:2607.18373.
- **Severity:** UNCLEAR (for the reader, not necessarily an error).
- **What it means:** that arXiv number is beyond what I can check. I re-derived the O(g) and O(g²) coefficients I needed, e.g. (3.24)-(3.29), (3.36)-(3.40), (3.82)-(3.83). I did not re-derive (3.26), (3.27) or (3.32)-(3.35), which the paper takes from [1]/[2].

---

## 3. What I checked and found correct

**Sec 2 (conventions, Hamiltonian, LCPT)**
- Derived:
  - canonical commutator (2.2) from the mode expansion (2.10);
  - free Hamiltonian (2.11);
  - coordinate commutator (2.4);
  - state normalisation (2.5), (A.4), (A.5);
  - colour charge (2.14)-(2.16), including [ρ,ρ] = i f ρ δ;
  - H_g (2.17) and H_gg-inst (2.19), via the matrix elements (C.1), (C.2), (C.4), (C.5);
  - the third-order perturbation series (2.23), signs and energy powers.

**Sec 3 (evolution operator and wave functions)**
- Derived:
  - unitarity relations (3.5)-(3.10), by normal ordering;
  - momentum↔coordinate placements and 2π factors in (3.12)-(3.22), and the Jacobian (3.19);
  - (3.24), (3.25);
  - (3.28), (3.29), including the 1/16π³ (½ for identical bosons × ½ from the anticommutator);
  - the UV-pole coefficient of (3.30) → (3.31), analytically;
  - (3.36) (the −1/8 term);
  - (3.37)-(3.40);
  - (3.41)-(3.43), (3.47), (3.49), (3.51), (3.55)-(3.59), (3.62)-(3.66), (3.68), (3.70), (3.72), (3.73), (3.76);
  - (3.77) (polarisation sum = P_gg/(2N_c), integral 2 ln(k⁺/Λ) − 11/6);
  - (3.79)-(3.83), with A1† = −A2 satisfied, which checks (3.7);
  - (3.85), (3.88) from (3.87);
  - (3.89)-(3.90) assembly of B3;
  - (3.92), (3.93), (3.95).
- Numerical (`checks/check_lcwf.py`, 200 random kinematic points, all indices):
  - (3.47) → (3.48): maximum deviation 1e-14;
  - (3.51) → (3.52): 2e-13 with the printed "+" sign (the opposite sign fails by 200%);
  - (3.68) → (3.69): 2e-14;
  - finite part of (3.31): agrees with the integral of (3.30). The residual equals (Λ/K)·ln(Λ/K) to 7 significant figures in all three test cases (40-digit mpmath quadrature). That is a power correction which vanishes as Λ → 0, as the paper assumes.

**App. C, D, E (parts)**
- Derived:
  - (C.1)-(C.5), with (C.3) obtained from the corrected (2.18);
  - (D.1);
  - (D.2) (via a Bessel/Hankel integral);
  - (D.3) (principal value; the Fourier transform of a (2,2)-signature quadratic form);
  - (D.4), (D.5) (by substitution onto (D.2));
  - (D.6), (D.7);
  - W2 = 0 in (E.2);
  - (E.4) vanishes after x ↔ y;
  - X_α^(2) in (E.7) vanishes.

**Sec 4 (cross section set-up)**
- Derived:
  - (4.1)-(4.13), including the cross section vanishing for S = 1, and the factor √2π in (4.8);
  - (4.14)-(4.18), from ⟨g|Ω̄†Ω|0⟩ and unitarity;
  - (4.20)-(4.23) (ordering of the two Ā2 factors, placement of U^{cb}(v));
  - LO cross section (4.25)-(4.31), including the prefactor α_s/(4π⁴k⁺);
  - all overall prefactors of (4.34)-(4.50).
- Every bracket vanishes for U = 1, so there is no production without a target, as required.

**Sec 5 (rapidity logarithms)**
- Derived: (5.6) is exactly −log(∨/k⁺) H_BFKL acting on the LO integrand, block by block, with prefactor g⁴/(128π⁸) = (α_sN_c/2π²)·(α_s/4π⁴).
- Derived: (5.7) in momentum space is LO BFKL for φ = n/p², with coefficient α_sN_c/π² and the standard gluon trajectory.
- Numerical (`checks/check_jimwlk_colour.py`, random SU(3) adjoint Wilson lines): (5.11)/(5.13) equals −log(k⁺/Λ) H_JIMWLK acting on Tr[(U†(x)−U†(w))(U(y)−U(w′))]. All 8 kernel blocks agree, and the spurious kernels K(x,w,z), K(y,w′,z) cancel.

**Sec 6 (collinear, UV, DGLAP, running coupling)**
- Derived:
  - (6.2) (polarisation contraction);
  - (6.3), (6.4) (d-dimensional Fourier transform, MS-bar);
  - (6.5), including the subtle point that d_⊥ = 2−ε times 2/ε gives −1, which cancels a +1 from the trace;
  - (6.6)-(6.8) (by substitution, the transform of ln s² = −4π/k², and the ξ → 0 end point);
  - (6.13)-(6.18) (exact cancellation of 11/3; ε-pole × ln(k⁺/Λ) bookkeeping −1+2−1 = 0);
  - (6.20) (ζ³ Jacobian);
  - the sign of (6.21);
  - (6.24) (DGLAP evolution of D);
  - (6.26)-(6.27).
- Numerical: (6.12), f f S S = N_c S.

**Sec 7 (finite terms), spot checks only**
- Derived:
  - colour averages (7.1)-(7.3), including d^{abc}d^{abc} = (N_c²−4)(N_c²−1)/N_c;
  - (7.4), (7.5);
  - the commutator remainders (7.6)-(7.8);
  - (7.30) from (6.5)/(6.8);
  - the cancellation I.IV + III.I = 0, (7.11) vs (7.32)-(7.33).
- Numerical: the colour average (7.14) → (7.15).
- Numerical (`checks/check_716_colour.py`): (7.16) → (7.17). The symmetric d-symbol part, the δ(x′−x) part and the δ(y−x) part all agree exactly with the direct colour sum.

**Equation numbering:** all 301 labels are present, with no gaps and no duplicates.

**Figures and tables:** there are no data plots or tables; Figs. 1-7 are diagrams.
- The Fig. 3 kinematic regions match the integration limits of (3.47) and (3.51).
- The Figs. 4-6 topologies match the matrix elements used.
- The only "numbers" I could reproduce are the (3.31) checks above.

---

## 4. Points I raised and then withdrew (paper is right)

1. **(4.14)/(4.34), barred vs unbarred normalisation.** I had noted that the first term should carry N̄^(2) (the target-rotated normalisation) and that the paper wrote N^(2). At higher resolution the paper does write N̄^(2), and the result matches my derivation, N̄^(2)[U A2 − Ā2] + Ā2[N̄^(2) − N^(2)]. The earlier note was a misreading of a low-resolution image.
2. **(3.52), overall sign.** I had recorded that the paper's sign was "−". The printed sign is "+", and my numerical check confirms "+". My script had mislabelled which case was "as printed"; the labels are now fixed.
3. **(7.15), third trace.** I suspected Tr{T^e U†(x)U(z) T^e U†(z)U(w′)} should be Tr{T^e U†(x)U(w′) T^e U†(w′)U(z)}. Numerically the two traces are equal for random Wilson lines, and the paper's form matches the direct colour sum.
4. **(4.13).** I first got an extra term U(w)Ā2. That was my error: Ω̄ is built from rotated operators ā, so U Uᵀ = 1 removes it.

---

## 5. What I could not verify, and why

| Item | Why not |
|---|---|
| (3.26), (3.27), (3.30) in full, (3.32)-(3.35) | Taken from Refs. [1], [2]. I checked only the pieces needed downstream (UV coefficient and finite part of (3.31)). |
| (3.86) → (3.87) (B2 in coordinate space) | Not re-derived. I only checked that (3.87) and (3.88) agree. |
| The sixth unitarity relation (Hermitian part of B3) | Not stated in the paper. It could check (3.89)-(3.91), but needs operator-valued integrals; not done. |
| (E.3) → (E.4); (E.8)-(E.18), the cubic-ρ cancellation | The four-Wilson-line expressions are long and the PDF text extraction garbles them. I checked only the final vanishing steps ((E.2), (E.4), (E.7)). So the claims of Secs 5.1-5.2 (quartic and cubic terms cancel) are **plausible, not verified**. |
| Finite kernels of Sec 7: (7.9), (7.10), (7.13), (7.18)-(7.29), (7.31), (7.34)-(7.42) | Each is a multi-line kernel needing its own coordinate-space derivation from Sec 4. I verified colour averages and cancellations, not the kernels. |
| Whether the principal value (issue 2) changes the result | Needs the full B3/C1 chain through Sec 7. |
| Dilute-target limit of (5.11) and frame independence (BFKL log(∨/k⁺) + JIMWLK log(k⁺/Λ) = ln(∨/Λ) with matching coefficients) | Not done explicitly. The structure is right, and both pieces are individually correct. |
| Large-N_c limit | The colour identities I used hold for any N_c (Lie-algebra identities), but my numerical tests used SU(3) only. I did not check the large-N_c (BK) reduction of the full NLO result. |
| Positivity of the NLO cross section at large k | Needs numerical evaluation of all Sec 7 kernels. Known NLO hybrid-factorisation results are known to turn negative at large k_⊥ (from memory: Staśto, Xiao, Zaslavsky, 2014). The authors may want to comment. |

---

## 6. Literature I compared against

| Paper result | Compared with | How |
|---|---|---|
| LO cross section (4.31) | Kovner & Lublinsky, hep-ph/0609227 (the paper's ref. [10]): dilute-dense LO gluon production, prefactor α_s/(4π⁴) in dN/dy d²k | From memory, medium confidence |
| BFKL term (5.6)-(5.9) | Standard LO BFKL equation, ∂φ/∂Y = (ᾱ/π)∫d²q/(p−q)²[φ(q) − p²/(q²+(p−q)²) φ(p)] | Derived equivalence; the BFKL form is textbook |
| JIMWLK term (5.11)-(5.13) | JIMWLK Hamiltonian in Kovner-Lublinsky normalisation (left/right rotation operators) | Numerical check against the operator definition; normalisation from memory |
| DGLAP / fragmentation (6.21)-(6.24) | MS-bar P_gg = 2N_c[ξ/(1−ξ)₊ + (1−ξ)/ξ + ξ(1−ξ)] + (β0/2)δ(1−ξ), β0 = 11N_c/3 (N_f = 0); bare fragmentation renormalisation with α_s/(2π)·1/ε | Standard; matches |
| Running coupling (6.27) | One-loop α_s(Q) = α_s(μ)[1 − (α_sβ0/4π) ln(Q²/μ²)] | Standard; matches. Comparison with Horowitz-Kovchegov / Kovchegov-Weigert is from memory, not term by term (issue 5) |
| Vacuum NLO light-cone wave function (3.30)-(3.31) | Lublinsky & Mulian, arXiv:1610.03453 (structure of NLO LCWF; 11/3 and −67/9 + π²/3 constants) | From memory for the constants; finite part checked numerically against the paper's own (3.30) |

I did not compare against other NLO single-gluon production calculations. I am not certain of that literature's status beyond my memory, and the paper does not cite a result to reproduce. If one exists, a direct comparison would be the strongest external check.
