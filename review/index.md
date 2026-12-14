# Working index: "Single inclusive gluon production at mid rapidity at NLO in the CGC"

Page numbers: "printed p." is the number at the foot of the page; "PDF p." is the page in the PDF file (PDF p. = printed p. + 2).
The Introduction (Sec 1) and Concluding remarks (Sec 8) were not refereed, as you asked.

## 1. Sections

| Sec | Title | printed p. | Equations |
|---|---|---|---|
| 2 | Setup: soft gluon wave function and the evolution operator | 1 | (2.1)-(2.23) |
| 2.1 | Light-cone conventions | 1 | (2.1)-(2.5) |
| 2.2 | Light-cone QCD Hamiltonian | 2 | (2.6)-(2.11) |
| 2.3 | Born-Oppenheimer formalism and the eikonal approximation | 2 | (2.12)-(2.19) |
| 2.4 | LCWF and light-cone perturbation theory | 3 | (2.20)-(2.23) |
| 3 | The evolution operator and its coefficients | 4 | (3.1)-(3.95) |
| 3.1 | Action on the soft vacuum and on a one-gluon state | 7 | (3.5)-(3.23) |
| 3.2.1 | Vacuum incoming state | 8 | (3.24)-(3.38) |
| 3.2.2 | Single-gluon incoming state | 11 | (3.39)-(3.78) |
| 3.3 | Coefficients of the evolution operator | 17 | (3.79)-(3.95) |
| 4 | Single inclusive gluon production: setting up the cross section | 21 | (4.1)-(4.50) |
| 4.1-4.2 | Observable; one-gluon amplitude | 21-22 | (4.1)-(4.18) |
| 4.3 | Two-gluon amplitude | 23 | (4.19)-(4.24) |
| 4.4 | Production cross section (LO; NLO Groups I, II, III) | 23 | (4.25)-(4.50) |
| 5 | Rapidity logs: BFKL (projectile) and JIMWLK (target) | 28 | (5.1)-(5.15) |
| 5.1-5.2 | Quartic and cubic rho terms cancel | 29 | (5.1)-(5.3) |
| 5.3 | BFKL term | 30 | (5.4)-(5.9) |
| 5.4 | JIMWLK term | 32 | (5.10)-(5.15) |
| 6 | Collinear (DGLAP) and running coupling | 35 | (6.1)-(6.27) |
| 6.1 | Collinear term | 35 | (6.1)-(6.11) |
| 6.2 | Subtraction scheme | 37 | (6.12)-(6.18) |
| 6.3 | DGLAP and running coupling terms | 38 | (6.19)-(6.27) |
| 7 / 7.1 | Finite terms (Lambda -> 0, upper cutoff -> infinity) | 40-41 | (7.1)-(7.42) |
| App A | States and normalisation | 63 | (A.1)-(A.7) |
| App B | Hamiltonian in Fock operators | 64 | (B.1)-(B.9) |
| App C | Matrix elements | 65 | (C.1)-(C.5) |
| App D | Fourier transforms | 66 | (D.1)-(D.9) |
| App E | Cancellation of quartic and cubic rho terms | 66-73 | (E.1)-(E.19) |

There are 301 numbered equations. Numbering has no gaps and no repeated labels (checked by script).

## 2. Conventions used by the paper (as I reconstructed them)

| Item | Paper's convention | Where | Comment |
|---|---|---|---|
| Light-cone coordinates | x^pm = (x^0 pm x^3)/sqrt2; x^+ is time; p^+ > 0 | (2.1) | |
| Metric | Not stated. p^- = p^2/2p^+ with bold p transverse and Euclidean implies the mostly-minus metric (+,-,-,-) | (2.1) | MINOR: should be stated |
| On-shell energies | E_g(p) = p^2/2p^+, E_gg(p,q) = p^2/2p^+ + q^2/2q^+ | (2.1) | |
| Measures | d^3p = dp^+ d^2p; delta^(3) = delta(p^+ - q^+) delta^(2) | (2.1) | |
| Gauge | A^+ = 0; transverse A_i dynamical | 2.1 | |
| Canonical commutator | [a_i^a(k), a_j^{b dag}(p)] = (2pi)^3 delta^{ab} delta_ij delta^(3)(k-p) | (2.2) | checked against (2.10), (2.11) |
| Mode expansion | A_i = int dk^+/2pi d^2k/(2pi)^2 (2k^+)^{-1/2} [a e^{-ikx} + a^dag e^{ikx}] | (2.10) | |
| Transverse FT (operators) | a(k) = int d^2z e^{-ik.z} a(z); a^dag(k) = int e^{+ik.z} a^dag(z) | (2.3) | |
| Transverse FT (c-numbers, rho) | f(k) = int d^2x e^{+ik.x} f(x); rho(-k) = int e^{-ik.x} rho(x) | (2.3), (2.15) | Operators and c-numbers use opposite signs. Consistent once noted, but easy to trip on. |
| Coordinate commutator | [a(k^+,z), a^dag(p^+,z')] = 2pi delta delta delta(k^+ - p^+) delta^(2)(z - z') | (2.4) | |
| States | one gluon a^dag/(2pi)^{1/2} |0>; two gluons a^dag a^dag/(2pi) |0> | (2.5), App A | |
| Colour | adjoint generators (T^a)_bc = -i f^abc; rho^a = -i f^abc a^{b dag} a^c (valence) | (2.14) | |
| Colour algebra of rho | [rho^a(x), rho^b(y)] = i f^abc rho^c(x) delta^(2)(x-y) | (2.16) | rho are operators; ordering kept throughout |
| SU(N) constants | f f = Nc delta; d^abc d^abc = (Nc^2-4)(Nc^2-1)/Nc | (7.1)-(7.3) | checked |
| Soft window | Lambda < k^+ < (upper cutoff, printed as the symbol "∨") ; valence k^+ >= upper cutoff | 2.3 | MINOR: "∨" looks like a broken macro |
| Wilson lines | adjoint U^{ab}(x) (real, orthogonal); S^dag rho S = U rho, S^dag a S = U a; a bar means "rotated by U" | (4.1), (4.2), (4.6) | |
| Evolution operator | unitary Omega with coefficients N, A1, A2, B1, B2, B3, C1, C2 | (3.1)-(3.4) | |
| Observable | dN/d^3k = <Omega a^dag a Omega^dag> after the target S-matrix | (4.3)-(4.5) | |
| Dimensional regularisation | d_perp = 2 - eps, MS-bar (factor absorbed as stated in (6.4)) | (6.3), (6.4), (3.31) | |
| Coupling | alpha_s = g^2/4pi; beta0 = 11Nc/3 (N_f = 0) | (6.22)-(6.27) | |
| Logs | Both "log" and "ln" are used for the natural log | throughout | MINOR |

### Places where the paper does not follow its own conventions (details in REPORT.md)
1. (2.18) and (B.8): one coefficient in H_ggg has the wrong sign, so the term is not invariant under transverse boosts. (C.3) itself is right.
2. (3.53): undefined "X^2", should be (x - z)^2.
3. (A.7), (B.3), (B.4), (B.6): quark terms and states appear although the paper sets N_f = 0.
4. (4.33): the conjugate LO amplitude is written A_(0)^dag, but the LO amplitude is called A_(1) everywhere else.
5. Metric signature never stated; "log" and "ln" mixed; upper-cutoff symbol "∨".

## 3. Dependency chain (which result feeds which)

```
(2.2)-(2.5) conventions ──> (2.10),(2.11) H0
(2.9) H_int ──(eikonal, soft/valence split (2.12)-(2.16))──> (2.17) H_g, (2.18) H_ggg, (2.19) H_gg-inst   [App B]
        └──> App C matrix elements (C.1)-(C.5)
(2.23) LCPT series ──┐
App C ───────────────┼──> LCWFs: vacuum (3.24)-(3.38), one-gluon in-state (3.39)-(3.78)
App D Fourier transforms (D.1)-(D.7) ──┘        (3.31) MS-bar self energy; (3.77) scaleless loop
(3.1)-(3.4) Omega + unitarity (3.5)-(3.10) + matching (3.12)-(3.22)
        └──> coefficients: N (3.79)-(3.81), A1, A2 (3.82)-(3.85), B2 (3.86)-(3.88), B3 (3.89)-(3.91), C1, C2 (3.92)-(3.95)
(4.1)-(4.11) observable, S-matrix, completeness
        └──> one-gluon amplitude (4.12)-(4.18) [uses N, A1, A2, A^(3), B3, C1]
        └──> two-gluon amplitude (4.19)-(4.24) [uses B2, C1, C2]
             └──> LO (4.25)-(4.31)
             └──> NLO: Group I (4.32)-(4.38), Group II (4.39)-(4.43), Group III (4.44)-(4.50)
                    ├──> Sec 5 rapidity logs: quartic/cubic rho cancel (5.2),(5.3) [App E]
                    │        BFKL (5.4)-(5.9) [log(upper/k^+)];  JIMWLK (5.10)-(5.13) [log(k^+/Lambda)]
                    ├──> Sec 6 collinear + UV: (6.1)-(6.11) collinear, (6.12)-(6.18) subtraction [uses (3.85), (3.77)],
                    │        (6.19)-(6.24) fragmentation/DGLAP, (6.25)-(6.27) running coupling
                    └──> Sec 7 finite terms (7.1)-(7.42) [colour averages (7.1)-(7.3); finite remainders of (6.5),(6.8) in (7.30)]
```

## 4. Equation table

Status key: **D** = re-derived by me (by hand or symbolically); **N** = checked numerically (scripts in `checks/`);
**C** = read, consistent with neighbouring equations and plausible, but not independently re-derived;
**X** = an issue is reported in `REPORT.md`; **-** = not checked.

| Eq. | printed p. | PDF p. | content | status |
|---|---|---|---|---|
| (2.1) | 1 | 3 | LC energies E_g, E_gg; measure d^3p; delta^(3) | C |
| (2.2) | 1 | 3 | canonical [a, a^dag] = (2pi)^3 delta delta delta^(3) | D |
| (2.3) | 1 | 3 | transverse Fourier conventions (operator vs c-number signs) | C |
| (2.4) | 1 | 3 | commutator in transverse coordinates | D |
| (2.5) | 1 | 3 | one- and two-gluon state normalisation | D |
| (2.6) | 2 | 4 | LC YM Hamiltonian, Pi, F, H0, H_int (standard; compared from memory to Brodsky-Pauli-Pinsky) | C |
| (2.7) | 2 | 4 | LC YM Hamiltonian, Pi, F, H0, H_int (standard; compared from memory to Brodsky-Pauli-Pinsky) | C |
| (2.8) | 2 | 4 | LC YM Hamiltonian, Pi, F, H0, H_int (standard; compared from memory to Brodsky-Pauli-Pinsky) | C |
| (2.9) | 2 | 4 | LC YM Hamiltonian, Pi, F, H0, H_int (standard; compared from memory to Brodsky-Pauli-Pinsky) | C |
| (2.10) | 2 | 4 | mode expansion of A_i | D |
| (2.11) | 2 | 4 | H0 in Fock operators | D |
| (2.12) | 2 | 4 | soft/valence split of the field | C |
| (2.13) | 3 | 5 | H_int decomposition | C |
| (2.14) | 3 | 5 | valence colour charge rho^a in terms of valence a^dag a | D |
| (2.15) | 3 | 5 | FT of rho | D |
| (2.16) | 3 | 5 | rho colour algebra | D |
| (2.17) | 3 | 5 | H_g (eikonal emission off rho) | D |
| (2.18) | 3 | 5 | H_ggg triple-gluon vertex | X |
| (2.19) | 3 | 5 | H_gg-inst instantaneous term | D |
| (2.20) | 3 | 5 | Fock expansion of hadron state | C |
| (2.21) | 4 | 6 | components of |Psi> to O(g^3) | C |
| (2.22) | 4 | 6 | V_nm as valence operators | C |
| (2.23) | 4 | 6 | LCPT (Rayleigh-Schroedinger) series to 3rd order with operator ordering | D |
| (3.1) | 4 | 6 | definition of the evolution operator Omega and its coefficient functions | C |
| (3.2) | 5 | 7 | definition of the evolution operator Omega and its coefficient functions | C |
| (3.3) | 5 | 7 | definition of the evolution operator Omega and its coefficient functions | C |
| (3.4) | 5 | 7 | definition of the evolution operator Omega and its coefficient functions | C |
| (3.5) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.6) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.7) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.8) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.9) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.10) | 6 | 8 | unitarity relations among Omega coefficients | D |
| (3.11) | 6 | 8 | matching Omega to LCWF | C |
| (3.12) | 6 | 8 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.13) | 6 | 8 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.14) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.15) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.16) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.17) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.18) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.19) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.20) | 7 | 9 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.21) | 8 | 10 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.22) | 8 | 10 | Omega action on vacuum / one-gluon state, momentum<->coordinate, Jacobian | D |
| (3.23) | 8 | 10 | summary relation of coefficients | C |
| (3.24) | 8 | 10 | O(g) LCWF psi_g rho | D |
| (3.25) | 8 | 10 | its transverse FT | D |
| (3.26) | 9 | 11 | O(g^2) two-gluon LCWF (from Ref [2]) | C |
| (3.27) | 9 | 11 | its coordinate form | C |
| (3.28) | 9 | 11 | {rho,rho} two-gluon component | D |
| (3.29) | 9 | 11 | coordinate form, 1/16pi^3 | D |
| (3.30) | 9 | 11 | O(g^3) one-gluon vacuum LCWF, self-energy loop | C |
| (3.31) | 10 | 12 | MSbar result for A^(3) | N |
| (3.32) | 10 | 12 | remaining O(g^3) vacuum components (from Ref [1]/[2]) | C |
| (3.33) | 10 | 12 | remaining O(g^3) vacuum components (from Ref [1]/[2]) | C |
| (3.34) | 10 | 12 | remaining O(g^3) vacuum components (from Ref [1]/[2]) | C |
| (3.35) | 10 | 12 | remaining O(g^3) vacuum components (from Ref [1]/[2]) | C |
| (3.36) | 10 | 12 | normalisation N to O(g^2), -1/8 term | D |
| (3.37) | 11 | 13 | N^(2) momentum space | D |
| (3.38) | 11 | 13 | N^(2) coordinate space | D |
| (3.39) | 11 | 13 | one-gluon-state LCWF, O(g) emission | D |
| (3.40) | 11 | 13 | coordinate form | D |
| (3.41) | 12 | 14 | one-gluon in-state: emission + splitting, energy denominators | X |
| (3.42) | 12 | 14 | xi form | D |
| (3.43) | 12 | 14 | FT | D |
| (3.44) | 12 | 14 | further one-gluon in-state amplitudes | C |
| (3.45) | 12 | 14 | further one-gluon in-state amplitudes | C |
| (3.46) | 12 | 14 | further one-gluon in-state amplitudes | C |
| (3.47) | 13 | 15 | triple-gluon amplitude | D |
| (3.48) | 13 | 15 | contracted form | N |
| (3.49) | 13 | 15 | FT | D |
| (3.50) | 13 | 15 | second ordering | C |
| (3.51) | 13 | 15 | amplitude | D |
| (3.52) | 13 | 15 | xi form (sign as printed confirmed) | N |
| (3.53) | 14 | 16 | FT (contains undefined X^2) | X |
| (3.54) | 14 | 16 | intermediate | C |
| (3.55) | 14 | 16 | amplitude | D |
| (3.56) | 14 | 16 | FT | D |
| (3.57) | 14 | 16 | intermediate | C |
| (3.58) | 14 | 16 | amplitude | D |
| (3.59) | 14 | 16 | FT | D |
| (3.60) | 14 | 16 | intermediate | C |
| (3.61) | 14 | 16 | rho rho = {}/2 + []/2 decomposition | D |
| (3.62) | 14 | 16 | instantaneous contributions, {rho,rho} and [rho,rho] parts | D |
| (3.63) | 15 | 17 | instantaneous contributions, {rho,rho} and [rho,rho] parts | D |
| (3.64) | 15 | 17 | instantaneous contributions, {rho,rho} and [rho,rho] parts | D |
| (3.65) | 15 | 17 | FT | D |
| (3.66) | 15 | 17 | FT | D |
| (3.67) | 15 | 17 | intermediate | C |
| (3.68) | 15 | 17 | amplitude with polarisation tensor | D |
| (3.69) | 16 | 18 | polarisation tensor T_ijlm | N |
| (3.70) | 16 | 18 | FT | D |
| (3.71) | 16 | 18 | intermediate | C |
| (3.72) | 16 | 18 | amplitude | D |
| (3.73) | 16 | 18 | amplitude | D |
| (3.74) | 16 | 18 | intermediate | C |
| (3.75) | 16 | 18 | intermediate | C |
| (3.76) | 17 | 19 | norm cancellation of the two orderings | D |
| (3.77) | 17 | 19 | gluon self-energy loop: P_gg/2Nc, scaleless | D |
| (3.78) | 17 | 19 | intermediate | C |
| (3.79) | 17 | 19 | N^(2) and coordinate forms | D |
| (3.80) | 17 | 19 | N^(2) and coordinate forms | D |
| (3.81) | 17 | 19 | N^(2) and coordinate forms | D |
| (3.82) | 17 | 19 | A1^(1) from LCWF | D |
| (3.83) | 18 | 20 | A2^(1); unitarity A1^dag = -A2 | D |
| (3.84) | 18 | 20 | intermediate | C |
| (3.85) | 18 | 20 | A^(3) full (used in (6.13)) | D |
| (3.86) | 19 | 21 | B2 momentum space | - |
| (3.87) | 19 | 21 | B2 coordinate space | C |
| (3.88) | 19 | 21 | B2 in xi (equivalent to 3.87) | D |
| (3.89) | 19 | 21 | B3 momentum space | D |
| (3.90) | 20 | 22 | B3 in xi | D |
| (3.91) | 20 | 22 | B3 coordinate space | C |
| (3.92) | 20 | 22 | C1 | D |
| (3.93) | 20 | 22 | C1 | D |
| (3.94) | 20 | 22 | C2 | C |
| (3.95) | 20 | 22 | C1 coordinate form | D |
| (4.1) | 21 | 23 | target S-matrix on valence charges | D |
| (4.2) | 21 | 23 | target S-matrix on soft gluon operators | D |
| (4.3) | 21 | 23 | dressed number operator, cross section definition | D |
| (4.4) | 21 | 23 | insert S S^dag | D |
| (4.5) | 21 | 23 | cross section with barred operators | D |
| (4.6) | 21 | 23 | bar notation | C |
| (4.7) | 22 | 24 | completeness relation, one/two gluon projections | D |
| (4.8) | 22 | 24 | completeness relation, one/two gluon projections | D |
| (4.9) | 22 | 24 | completeness relation, one/two gluon projections | D |
| (4.10) | 22 | 24 | completeness relation, one/two gluon projections | D |
| (4.11) | 22 | 24 | completeness relation, one/two gluon projections | D |
| (4.12) | 22 | 24 | one-gluon amplitude definition | D |
| (4.13) | 22 | 24 | A_(1) LO amplitude | D |
| (4.14) | 22 | 24 | O(g^2) correction to one-gluon amplitude from N-bar^(2), N^(2) | D |
| (4.15) | 22 | 24 | O(g^3) one-gluon amplitude pieces | D |
| (4.16) | 23 | 25 | O(g^3) one-gluon amplitude pieces | D |
| (4.17) | 23 | 25 | O(g^3) one-gluon amplitude pieces | D |
| (4.18) | 23 | 25 | O(g^3) one-gluon amplitude pieces | D |
| (4.19) | 23 | 25 | two-gluon amplitude definition | C |
| (4.20) | 23 | 25 | two-gluon amplitude terms | D |
| (4.21) | 23 | 25 | two-gluon amplitude terms | D |
| (4.22) | 23 | 25 | two-gluon amplitude terms | D |
| (4.23) | 23 | 25 | two-gluon amplitude terms | D |
| (4.24) | 23 | 25 | summary | C |
| (4.25) | 23 | 25 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.26) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.27) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.28) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.29) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.30) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.31) | 24 | 26 | LO cross section; alpha_s/(4 pi^4 k+) prefactor | D |
| (4.32) | 25 | 27 | NLO organisation into Groups I, II, III | C |
| (4.33) | 25 | 27 | conjugate LO amplitude notation | X |
| (4.34) | 25 | 27 | Group I term 1 (normalisation x LO), from (4.14) | D |
| (4.35) | 25 | 27 | Group I terms 2-5 | C |
| (4.36) | 25 | 27 | Group I terms 2-5 | C |
| (4.37) | 25 | 27 | Group I terms 2-5 | C |
| (4.38) | 26 | 28 | Group I terms 2-5 | C |
| (4.39) | 26 | 28 | Group II (square of two-gluon amplitude) | C |
| (4.40) | 26 | 28 | Group II (square of two-gluon amplitude) | C |
| (4.41) | 26 | 28 | Group II (square of two-gluon amplitude) | C |
| (4.42) | 26 | 28 | Group II (square of two-gluon amplitude) | C |
| (4.43) | 27 | 29 | Group II (square of two-gluon amplitude) | C |
| (4.44) | 27 | 29 | Group III (interference terms) | C |
| (4.45) | 27 | 29 | Group III (interference terms) | C |
| (4.46) | 27 | 29 | Group III (interference terms) | C |
| (4.47) | 27 | 29 | Group III (interference terms) | C |
| (4.48) | 27 | 29 | Group III (interference terms) | C |
| (4.49) | 28 | 30 | Group III (interference terms) | C |
| (4.50) | 28 | 30 | Group III (interference terms) | C |
| (5.1) | 28 | 30 | collect rapidity logs | C |
| (5.2) | 29 | 31 | quartic rho terms vanish (App E.1) | C |
| (5.3) | 29 | 31 | cubic rho terms vanish (App E.2) | C |
| (5.4) | 31 | 33 | remaining quadratic terms | C |
| (5.5) | 31 | 33 | compact notation | C |
| (5.6) | 31 | 33 | BFKL term in coordinate space | D |
| (5.7) | 31 | 33 | momentum-space BFKL form | D |
| (5.8) | 32 | 34 | BFKL Hamiltonian | D |
| (5.9) | 32 | 34 | BFKL term compact | D |
| (5.10) | 33 | 35 | JIMWLK-type terms (f f U U U form) | C |
| (5.11) | 34 | 36 | JIMWLK terms, trace form | N |
| (5.12) | 34 | 36 | JIMWLK Hamiltonian (KL normalisation) | C |
| (5.13) | 34 | 36 | compact JIMWLK term | N |
| (5.14) | 34 | 36 | sum of rapidity logs | C |
| (5.15) | 35 | 37 | collinear divergence remark | C |
| (6.1) | 35 | 37 | collinear term setup (xi) | C |
| (6.2) | 36 | 38 | polarisation contraction | D |
| (6.3) | 36 | 38 | d-dim transverse integral | D |
| (6.4) | 36 | 38 | MSbar convention | D |
| (6.5) | 36 | 38 | k integral; P_gg emerges | D |
| (6.6) | 36 | 38 | longitudinal integral 2ln(k+/Lambda)-11/6 | D |
| (6.7) | 36 | 38 | finite remainder | D |
| (6.8) | 36 | 38 | xi->0 end point | D |
| (6.9) | 37 | 39 | plus-subtracted splitting function and collinear term | C |
| (6.10) | 37 | 39 | plus-subtracted splitting function and collinear term | C |
| (6.11) | 37 | 39 | plus-subtracted splitting function and collinear term | C |
| (6.12) | 37 | 39 | colour identity f f S S = Nc S | N |
| (6.13) | 38 | 40 | divergent part of A^(3) | D |
| (6.14) | 38 | 40 | colour structure | D |
| (6.15) | 38 | 40 | splitting function integral | D |
| (6.16) | 38 | 40 | UV pole remainder | D |
| (6.17) | 38 | 40 | I.II + I.V cancellation (11/3) | D |
| (6.18) | 39 | 41 | eps-pole x ln(k+/Lambda) bookkeeping | D |
| (6.19) | 39 | 41 | collinear pole | C |
| (6.20) | 39 | 41 | zeta^3 Jacobian | D |
| (6.21) | 39 | 41 | fragmentation-function renormalisation (beta0/2 delta(1-xi) supplied by text) | X |
| (6.22) | 39 | 41 | separation DGLAP / running coupling | C |
| (6.23) | 39 | 41 | same | C |
| (6.24) | 40 | 42 | DGLAP for D | D |
| (6.25) | 40 | 42 | running coupling term | X |
| (6.26) | 40 | 42 | LO + rc | D |
| (6.27) | 40 | 42 | scale Q^2 = 4 e^{-2 gamma_E}/(z-z')^2 | D |
| (7.1) | 41 | 43 | colour averages over a singlet projectile | D |
| (7.2) | 41 | 43 | colour averages over a singlet projectile | D |
| (7.3) | 41 | 43 | colour averages over a singlet projectile | D |
| (7.4) | 41 | 43 | finite part of A^(3) | D |
| (7.5) | 41 | 43 | its average | D |
| (7.6) | 42 | 44 | commutator remainders of reordered rho products | D |
| (7.7) | 42 | 44 | commutator remainders of reordered rho products | D |
| (7.8) | 42 | 44 | commutator remainders of reordered rho products | D |
| (7.9) | 43 | 45 | Group I finite kernel | - |
| (7.10) | 44 | 46 | Group I finite kernel | - |
| (7.11) | 45 | 47 | Group I.IV (cancels with 7.32) | D |
| (7.12) | 45 | 47 | splitting term, cubic in rho | C |
| (7.13) | 45 | 47 | average | - |
| (7.14) | 46 | 48 | Group I term 5b; subtraction at y plus compensating N_c[U(y)-U(x)] term | X |
| (7.15) | 47 | 49 | colour average | N |
| (7.16) | 48 | 50 | Group II term 1a | C |
| (7.17) | 48 | 50 | colour average of 7.16 | N |
| (7.18) | 48 | 50 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.19) | 49 | 51 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.20) | 49 | 51 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.21) | 50 | 52 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.22) | 50 | 52 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.23) | 51 | 53 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.24) | 52 | 54 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.25) | 52 | 54 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.26) | 53 | 55 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.27) | 53 | 55 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.28) | 54 | 56 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.29) | 55 | 57 | Group II terms 1b, 2-4, quadratic kernels | - |
| (7.30) | 55 | 57 | collinear finite remainder from (6.5)/(6.8) | D |
| (7.31) | 55 | 57 | average | - |
| (7.32) | 55 | 57 | Group III.I (cancels I.IV) | D |
| (7.33) | 56 | 58 | statement I.IV + III.I = 0 | D |
| (7.34) | 56 | 58 | Group III finite terms | - |
| (7.35) | 57 | 59 | Group III finite terms | - |
| (7.36) | 58 | 60 | Group III finite terms | - |
| (7.37) | 59 | 61 | Group III finite terms | - |
| (7.38) | 60 | 62 | Group III finite terms | - |
| (7.39) | 61 | 63 | Group III finite terms | - |
| (7.40) | 62 | 64 | Group III finite terms | - |
| (7.41) | 62 | 64 | Group III finite terms | - |
| (7.42) | 63 | 65 | Group III finite terms | - |
| (A.1) | 63 | 65 | Fock-state conventions | C |
| (A.2) | 64 | 66 | Fock-state conventions | C |
| (A.3) | 64 | 66 | Fock-state conventions | C |
| (A.4) | 64 | 66 | state normalisation | D |
| (A.5) | 64 | 66 | state normalisation | D |
| (A.6) | 64 | 66 | convention | C |
| (A.7) | 64 | 66 | quark states although N_f = 0 | X |
| (B.1) | 64 | 66 | Hamiltonian in Fock operators | C |
| (B.2) | 65 | 67 | Hamiltonian in Fock operators | C |
| (B.3) | 65 | 67 | Hamiltonian pieces incl. quark terms (N_f=0) | X |
| (B.4) | 65 | 67 | Hamiltonian pieces incl. quark terms (N_f=0) | X |
| (B.5) | 65 | 67 | Hamiltonian in Fock operators | C |
| (B.6) | 65 | 67 | Hamiltonian pieces incl. quark terms (N_f=0) | X |
| (B.7) | 65 | 67 | Hamiltonian in Fock operators | C |
| (B.8) | 65 | 67 | H_ggg in Fock operators (same sign issue as 2.18) | X |
| (B.9) | 65 | 67 | Hamiltonian in Fock operators | C |
| (C.1) | 65 | 67 | matrix elements of H_g, H_ggg, H_inst | D |
| (C.2) | 65 | 67 | matrix elements of H_g, H_ggg, H_inst | D |
| (C.3) | 66 | 68 | matrix elements of H_g, H_ggg, H_inst | D |
| (C.4) | 66 | 68 | matrix elements of H_g, H_ggg, H_inst | D |
| (C.5) | 66 | 68 | matrix elements of H_g, H_ggg, H_inst | D |
| (D.1) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.2) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.3) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.4) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.5) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.6) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.7) | 66 | 68 | Fourier transforms used in Sec 3 | D |
| (D.8) | 66 | 68 | FT with malformed integration variables | X |
| (D.9) | 66 | 68 | orphan incomplete line | X |
| (E.1) | 67 | 69 | quartic rho terms | C |
| (E.2) | 67 | 69 | two-Wilson-line terms W2 = 0 | D |
| (E.3) | 68 | 70 | four-Wilson-line terms W4 | - |
| (E.4) | 68 | 70 | remainder after adding; vanishes under x<->y | D |
| (E.5) | 68 | 70 | cubic terms regrouped | C |
| (E.6) | 68 | 70 | classes alpha, beta | C |
| (E.7) | 69 | 71 | X_alpha^(2) vanishes | D |
| (E.8) | 69 | 71 | cubic classes X^(3), X^(4) | - |
| (E.9) | 69 | 71 | cubic classes X^(3), X^(4) | - |
| (E.10) | 69 | 71 | cubic classes X^(3), X^(4) | - |
| (E.11) | 70 | 72 | cubic classes X^(3), X^(4) | - |
| (E.12) | 70 | 72 | cubic classes X^(3), X^(4) | - |
| (E.13) | 70 | 72 | cubic classes X^(3), X^(4) | - |
| (E.14) | 71 | 73 | cubic classes X^(3), X^(4) | - |
| (E.15) | 71 | 73 | cubic classes X^(3), X^(4) | - |
| (E.16) | 72 | 74 | cubic classes X^(3), X^(4) | - |
| (E.17) | 73 | 75 | cubic classes X^(3), X^(4) | - |
| (E.18) | 73 | 75 | cubic classes X^(3), X^(4) | - |
| (E.19) | 73 | 75 | cubic log terms cancel | C |

Totals: not checked = 38, read; consistent, not re-derived = 91, re-derived (hand/symbolic) = 149, checked numerically = 9, issue (see REPORT) = 14; total = 301
