# Assessment: "square root of the second eikonal equation → Dirac/Weyl"

This is a referee-style review of the three documents:

- **[I]** *Problem of Identity and the "Complete Primitive" of a Second Degree PDE* (13 pp.)
- **[II]** *On the square root of eikonal equation* (15 pp.)
- **[III]** handwritten pp. 9–10, *Solving the 2nd eikonal equation by separation of variables*

Every equation-level claim below is checked in [`checks/verify.py`](checks/verify.py) (68/68 pass, output in
[`checks/RESULTS.txt`](checks/RESULTS.txt)) and, for the curved-spacetime extension, in
[`checks/curved.py`](checks/curved.py) (29/29 pass, output in [`checks/RESULTS_curved.txt`](checks/RESULTS_curved.txt)).

---

## 1. Verdict in short

| Question | Answer |
|---|---|
| Is the core idea mathematically sound? | **Yes, once it is stated correctly.** The "arithmetic" square root of the eikonal is a *matrix factorization* of the dispersion form, and its minimal forms are exactly the Weyl (2×2) and Dirac (4×4) structures. |
| Is the claim *new*? | **No, not as "deriving the Dirac/Weyl equation".** The ingredients are classical: Dirac 1928, Cartan's spinors as square roots of null vectors, Penrose two-spinors and spinor-helicity, Rubinow & Keller 1963 (WKB of Dirac), Eisenbud's matrix factorizations, and Rodrigues & Wainer 2017 (HJ ⇔ Dirac–Hestenes). None of these are cited in [I]/[II]. |
| Can the documents as written be published? | **No.** [I]'s logical framework contains errors a referee will catch on page 2, and [I]/[II] contain algebra errors (§3 below). [II]'s Section 4 (energy flow) is not connected to the mathematics. |
| Can you get a paper out of it? | **Yes: a careful expository/foundational paper**, framed as "what *is* the square root of the eikonal?", with rank and minimality results and the explicit identification of your equations. I have written that paper: [`paper/manuscript.pdf`](paper/manuscript.pdf); see [`SUBMISSION.md`](SUBMISSION.md). |
| Is it a "strong" problem? | **Moderately.** It is a clean, well-posed question with a satisfying answer. The answer is not a new law of physics; it organises known mathematics around a sharp question. That is the right expectation to set. |

---

## 2. What is right in your notes

1. **The basic intuition.** The eikonal is quadratic in the four *numbers* ∂S at each point, so an arithmetic square root makes sense. The principal symbol of □ *is* that quadratic form. Dirac's operator root and your arithmetic root are therefore the same algebra, which is why your result "looks like Dirac". It is not a coincidence.
2. **The 1+1 construction in [I] is correct in substance.**
   - B↑ and B↓ (eqs. 21, 26) are the two factors of a 2×2 **matrix factorization**:
     `(−σz kz + kt/c)(σz kz + kt/c) = (kt²/c² − kz²)·1`.
   - Your off-diagonal 4×4 choice (eqs. 36–37) is exactly **Eisenbud's construction** of a Clifford root from a matrix factorization. γz² = −1, β4² = +1 and {γz, β4} = 0, i.e. Cl(1,1), so it is the massless 1+1 Dirac equation.
   - The diagonal alternative (eq. 35) is *not* a root. Your choice was the right one, and it is forced, not arbitrary.
3. **The 4×4 matrices of [II] are correct.** A, B, C, D are Dirac's α₁, α₂, α₃, β (Dirac representation); M² = (|∇S|² − S_t²/c²)·1. The component equations (39)–(42) are all correct.
4. **[III] is correct.** All 8 sign choices solve the eikonal iff ω²/c² = k². The remark "no linear combination is a solution" is right and can be sharpened (§4).

---

## 3. Errors a referee will find

### In [I]
| Where | Problem |
|---|---|
| p. 2, ABOX item 3 | "x=2 AND x=−2 → x² = x·x = (2)(−2)" substitutes **different values into two occurrences of the same variable**. That is not a valid inference. Since x²−4 ≡ (x−2)(x+2) identically, **A ≡ B**, and the claim that "x²=4 and (x−2)(x+2)=0 are not logically equivalent" is false. |
| truth tables pp. 3, 5 | B₊ and B₋ are treated as independent propositional variables. For a single x they are mutually exclusive, so the (T,T) row is *unsatisfiable*, not "ignored". For the PDE, B₊∧B₋ **is** satisfiable (S = const), and then A is **true** (0=0). The row "A = F" is wrong, and eq. (14) should read A ≡ B. |
| "split identity" / "intuitionistic jump" | Standard mathematics does not need this. The solution **set** {2, −2} contains both roots, and nothing violates the law of identity. A logic or philosophy referee will reject the framing; a physics referee will consider it unnecessary. |
| Sec. 3 (3+1) | With A = [[0,σ₁],[−σ₁,0]] (as printed, also in the explicit 4×4), **A² = B² = C² = −1, not +1**. With the factor i/c on D, the square is −(|∇S|² + S_t²/c²), which is **not the eikonal**. Fix: drop the i (these are the standard γᵏ, γ⁰), or keep the i and use [II]'s α-matrices. |
| eq. (59) | The squares are inside the bracket; they should be [A∂ₓS + …]². |
| eq. (61), (63) | The label overlaps the equation; S₊† (63) duplicates (62). |
| eq. (65) | A 4-component equation gives **two** 2-spinor equations. Adding the two block rows into one equation loses information. |
| eq. (55), row 4 | "1/∂t" should be (1/c)∂t. |

### In [II]
| Where | Problem |
|---|---|
| eq. (1) | The wave equation is called "the first eikonal equation". In standard usage the eikonal is only eq. (2); it is the WKB limit *of* eq. (1). |
| eq. (31) | With **scalar** S, A∂ₓS + B∂ᵧS + C∂_zS + (i/c)D∂ₜS = 0 forces all ∂S = 0, because the matrices are linearly independent. The step to (S₁, S₂) components is a **postulate** (the same one Dirac made), not a deduction. It must be stated as such. |
| eq. (33) | det M = (|∇S|² − S_t²/c²)**²**, the square of the form, not the first power. |
| Sec. 2 | "S is the pressure field" mixes acoustics with optics; S is the phase. |
| Sec. 4 | "A single null geodesic is actually a Poynting vector" and "probe = rods and cones of the eye" will not survive review. The paper replaces this section with an exact result (geometric-optics transport law, §4 below). |
| general | Squaring the *linear* equation gives the **wave equation** (second derivatives), not the eikonal. The eikonal comes back only as the **characteristic / WKB** equation. The notes conflate the two. |

---

## 4. New results I worked out (all in the paper, all machine-checked)

1. **Rank theorem.** A quadratic form factors into two scalar linear branches **iff rank ≤ 2**. Among relativistic dispersion relations, only massless 1+1 qualifies. Your "split" works there and **nowhere else**; that is why 3+1 forces matrices.
2. **Exclusivity, made precise.** On a connected domain where ∇S ≠ 0, a C¹ solution follows **exactly one** branch everywhere (a connectedness proof). This is the rigorous version of your "either–or".
3. **No superposition.** eik(S₁+S₂) = eik S₁ + eik S₂ + 2⟨∂S₁,∂S₂⟩, so two eikonal solutions add **iff their null gradients are parallel**. The square root *linearises* the problem. This is the honest content of "both roots at once": the branches become components or superpositions of one linear field.
4. **Minimal sizes.** For a form of rank k, the minimal size is 2^⌊(k−1)/2⌋: 1 (1+1 massless), 2 (1+1 massive, 2+1, **3+1 massless = Weyl**), 4 (**3+1 massive = Dirac**). There is also an elementary proof that **two components cannot carry a mass in 3+1** (det on 2×2 matrices has rank 4 < 5).
5. **The null gradient is a spinor squared.** (−S_t/c)·1 + σ·∇S = λλ†, and λ obeys the Weyl equation. Its current λ†σ^μλ = 2ξ^μ points **along the light ray**. This is the most literal meaning of "the square root of the eikonal" (Cartan; the spinor-helicity formalism).
6. **Your equations identified exactly.**
   - [II] eq. (31) × (−iβ) gives iħ∂ₜΨ = c α′·p Ψ with α′ₖ = −iβαₖ.
   - U = diag(1,1,−i,−i) maps it to the **standard massless Dirac equation**.
   - φ = S₁ + iS₂ and χ = S₁ − iS₂ **decouple it into the left- and right-handed Weyl equations**.
7. **Geometric optics closes the loop.** Ψ = a e^{iS/ε}:
   - at O(1/ε) the solvability condition **is the eikonal**;
   - at O(1) the result is the **intensity transport law** ∂ₜ|A|²/c + ∇·(|A|² n̂) = 0, with the current along the null rays and |A|² ∝ 1/r² for spherical waves.
   - This is the precise answer to [II]'s Section 4 question about energy flow along a single ray.
8. **Massive case.** The relativistic Hamilton–Jacobi equation S_t²/c² − |∇S|² = m²c² has a rank-5 form, so its minimal root is 4×4. In your own notation, (A∂ₓ + B∂ᵧ + C∂_z + (i/c)D∂ₜ)Ψ = (mc/ħ)Ψ **is the Dirac equation**, and it squares to Klein–Gordon.
9. **Comparison table**, covering Klein–Gordon, Weyl, Dirac, Majorana, Maxwell (Riemann–Silberstein) and your equations:
   - **Maxwell's equations have the same light-cone characteristics.** The eikonal therefore does **not** determine spin; spin ½ is singled out by *minimality* (the quadratic identity M² = Q·1). This caveat must be in any paper you submit, because a referee will raise it.
   - Majorana evades the 4-component bound only through an antilinear mass term.

---

## 5. Where to publish

The paper in `paper/` is written as a pedagogical/foundational article. Realistic venues, in my order of fit:

1. **European Journal of Physics** (IOP): conceptual derivations of standard physics, rigorous but expository. **Best fit.**
2. **American Journal of Physics**: same genre, more selective. The rank/minimal-size result and the geometric-optics loop are the selling points.
3. **Resonance – Journal of Science Education** (Indian Academy of Sciences): a good fit for a shorter version, with an Indian readership.
4. **Indian Journal of Physics** or **Pramana**: possible, but they expect a research angle. You would need to lean on the matrix-factorization classification and cite Rodrigues–Wainer prominently.
5. *Foundations of Physics*: **not recommended** for this material. It would need a genuinely new foundational claim, and the "split-identity" logic in its current form would be rejected.

**Not recommended:** submitting [I]'s logical framework (split identity, truth tables, intuitionistic jump) to a logic or philosophy journal in its current form. If you want to keep that thread, recast it as a short motivating remark (the manuscript keeps one sentence of it, at the end of its Sect. 4) or, separately, as a careful study of solution *sets* versus variables. That would need a logician co-author.

**Before submitting:**
- Fill in the author block. I left it as a placeholder; authorship is your call, and [I] lists A. Majhi and R. Radhakrishnan.
- Read the cited primary sources: Rubinow–Keller 1963; Rodrigues–Wainer 2017; Buchweitz–Eisenbud–Herzog 1987 for the minimal-size formula.
- Decide how much of the original "logic" framing to keep. I would keep at most one paragraph.

---

## 6. Literature you must cite (nearest prior work)

- P. A. M. Dirac, Proc. R. Soc. A 117, 610 (1928).
- É. Cartan, *The Theory of Spinors* (null vectors as squares of spinors; you already cite it).
- R. Penrose & W. Rindler, *Spinors and Space-Time* Vol. 1 (1984); H. Elvang & Y.-t. Huang, *Scattering Amplitudes* (2015) for p = λλ̃.
- S. I. Rubinow & J. B. Keller, *Asymptotic solution of the Dirac equation*, Phys. Rev. 131, 2789 (1963): the WKB/eikonal limit of Dirac.
- W. A. Rodrigues Jr. & S. A. Wainer, Adv. Appl. Clifford Algebras 27, 1779 (2017), arXiv:1610.03310: relativistic Hamilton–Jacobi ⇔ Dirac–Hestenes. **This is the closest existing work to your programme.**
- D. Eisenbud, Trans. AMS 260, 35 (1980); Buchweitz–Eisenbud–Herzog (1987); Knörrer, Invent. Math. 88, 153 (1987): matrix factorizations and Clifford modules.
- W. Pauli (1936): fundamental theorem on Dirac matrices.

---

## 7. Curved-spacetime extension (added later) and the journal question

**What was done** (manuscript Sect. 9, 29 machine checks on Schwarzschild and FRW):

1. **The algebraic root needs a tetrad.** The root of g^{μν}(∂S − eA)(∂S − eA) = m² requires γ^μ(x) = e_a^μ γ^a. The spinor in its kernel is defined only up to local Lorentz transformations, so a spin structure enters from the eikonal alone.
2. **Compatibility fixes the connection up to c_μ·1.** ∇γ = 0 fixes Γ_μ = Γ_μ^{Fock–Ivanenko} + c_μ·1. At a Schwarzschild point the solution space has dimension exactly 4.
3. **Current conservation fixes the rest.** Conservation of ψ̄γ^μψ forces Re c_μ = 0, i.e. a U(1) gauge potential rather than Weyl's 1918 scale gauge. It also restricts the zero-order couplings to 16 real fields (S, P, V, A, T).
4. **The eikonal as a selection rule.** Require that the leading-order characteristic determinant be the square of a single quadratic, i.e. one spin-independent Hamilton–Jacobi equation. This allows only **minimal coupling** plus a scalar/pseudoscalar mass, m_eff² = (m+S)² + P². **Axial couplings split the cone for every b ≠ 0** (with proof); tensor couplings split it in every case tested. Such couplings can enter only at the next order.
5. **Transport.** The Gordon identity gives the covariant transport law ∇_μ(ρπ^μ) = 0. The rays are geodesics, or Lorentz-force curves when charged.
6. **FRW exact check.** ψ = a^{−3/2} u e^{ik(z−η)} solves the curved Dirac equation. It fails without the spin connection, and it fails with amplitude a^{−1}.

**Honest novelty assessment.** Items 1–3 and 5 are classical:
- Weyl 1929 and Fock–Ivanenko 1929 for the spin connection and its U(1) freedom.
- Audretsch, J. Phys. A 14, 411 (1981) for Dirac geometric optics in gravity.
- Oancea & Kumar, PRD 107 (2023), arXiv:2212.04414, which goes to next-to-leading order with electromagnetic fields, massive and massless (the gravitational spin Hall effect).
- The axial birefringence formula is the Standard-Model Extension b_μ dispersion relation (Kostelecký & Lehnert, PRD 63, 065008, 2001).

The only part I could not find stated in this form is item 4: the eikonal's "single quadratic" property used as a **selection rule for leading-order couplings**. It is a modest, clean observation, not a new physical prediction.

**Effect on venues.**
- **EPJC:** still not realistic. There is no new particle-physics or gravitational result.
- **IJTP:** the extension helps. The paper now connects matrix factorizations, Hamilton–Jacobi theory, spin connections and SME birefringence, which matches IJTP's "connections between hitherto independent approaches". But a referee will still see mostly known material. I'd rate it a borderline submission, not a likely acceptance.
- **Advances in Applied Clifford Algebras**, **EPJ Plus** and **J. Phys. A** remain the better-matched mainstream options. AACA is where the closest prior work (Rodrigues–Wainer) appeared.

**What could make it a genuine research paper:** push item 4 to next order. At next-to-leading order, compute how subleading S, P, A, T couplings modify the spin-Hall ray corrections of Oancea & Kumar. For example, axial torsion or a Pauli moment would produce a *spin-dependent deviation of rays from geodesics*. That is a concrete, checkable, potentially new result. It is a substantial calculation, and I have not done it.
