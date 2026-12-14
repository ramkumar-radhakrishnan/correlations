# Running referee notes (raw, in reading order)

## p1-10 (Sec 2, 3.0-3.2.1)
- (2.2),(2.10),(2.11): checked canonical [A_i, d^+ A_j] = (i/2) delta, and H0 from (2.8). OK (derivation by hand).
- (2.3)-(2.5),(2.14)-(2.16): FT conventions, transverse commutator, state norms, rho as a^dag T^a a with (T^a)_bc=-i f^abc, [rho,rho]=i f rho. OK.
- (3.24) from (2.17)+(2.23) with |g(k)>=a^dag/(2pi)^{3/2}: OK. (3.25) FT: OK.
- (3.5)-(3.10) unitarity brackets re-derived by normal ordering: OK. Note: the a^dag a bracket gives a 6th relation (Hermitian part of B3) that is not listed ("five relations"); could be used as a check.
- (3.13), coordinate placement of +-x in (3.12): consistent with f(k)=int e^{ikx} f(x).
- (3.17),(3.18),(3.20),(3.21),(3.22) factors of 2pi: OK.
- (3.19) Jacobian dp+ dq+ = k+ dk+ dxi: OK.
- (3.28),(3.29): two independent emissions, 1/16pi^3 incl. 1/2 (identical bosons) * 1/2 (anticommutator): OK.
- (3.30)->(3.31): UV-pole coefficient after changing variable K=xi k+: 11/3+2ln(Lambda/K)+ln(1-K/vee): OK (analytic). Finite part: to check numerically.
- (3.36) -1/8 term: OK since N multiplies only the vacuum component.
- Symbol "vee" used for upper cutoff of soft window: looks like a broken macro (MINOR).

## p11-20 (Sec 3.2.2, 3.3)
- (3.37),(3.38),(3.80),(3.81): N^(2) and its coordinate form: OK (1/p^2 <-> int_z (x-z).(y-z)/(..)). "log" vs "ln" mixed (MINOR).
- (3.39),(3.40): OK. (3.82),(3.83): A1^(1), A2^(1) from LCWFs: OK and satisfy (3.7) -> consistency check passes.
- (3.76) third line: OK (sum of the two orderings cancels <Psi_rho|Psi_rho>).
- (3.77): polarisation sum gives xi(1-xi)[1/xi^2+1/(1-xi)^2+1] = P_gg/(2Nc); integral = 2ln(k+/Lambda)-11/6: OK structure; set to 0 as scaleless (UV=IR) -- conceptual note.
- (3.79): OK, equal to vacuum N.
- (3.41)->(3.42): xi substitution OK.
- ISSUE: energy denominators E_g(k)-E_g(p) = (p+ k^2 - k+ p^2)/(2k+p+) vanish at p^2 = xi k^2 in (3.41)-(3.66),(3.89)-(3.91) -> no i*epsilon prescription stated. Coordinate forms 1/(xi(x-z)^2-(x-z')^2) also singular. UNCLEAR / LIKELY ERROR.
- Soft-window restriction on the plus momentum carried by the instantaneous line (Fig.3, Lambda<|p+-k+|) is asserted, not justified. UNCLEAR.
- TODO: (3.47)->(3.48), (3.51)->(3.52), (3.68)->(3.69), (3.55),(3.58),(3.63),(3.64), FTs (D.1)-(D.5).

## Appendices A-E (p63-74)
- (A.4),(A.5) OK. (A.7) quark states, (B.3),(B.4),(B.6) quark terms despite N_f=0 (MINOR: leftover).
- (C.1),(C.2),(C.4),(C.5) re-derived from (2.17),(2.19): OK.
- (C.3): re-derived from (2.18)/(B.8). ERROR (typo-level) in (2.18) and (B.8): second structure coefficient
  "(p^i+q^i+(p^+ + q^+)/(q^+ - p^+) k^i)" is not invariant under transverse boosts (v -> v + beta v^+);
  must be "-(p^++q^+)/(q^+-p^+) k^i". With that sign, (C.3) follows exactly (incl. 8 pi^{3/2}). (C.3) itself boost-invariant: OK.
- (3.69) polarisation tensor: sum over pol. gives P_gg/(2Nc) exactly -> OK (strong check of (C.3)/(3.69) structure).
- (D.1) OK. (D.2) OK (analytic via K1/J1 Hankel integral). (D.3) OK as principal value (Gel'fand-Shilov FT in (2,2) signature
  gives -4pi^2 PV 1/Q). (D.4),(D.5) OK (substitution u=k-p, v=p-xi u/(1-xi) reduces to (D.2) with a=-xi).
  (D.6) OK. (D.7) OK (derivative of FT of k^i (k^2)^{-1-delta}).
- (D.8): LHS integrates over x,y,z yet RHS depends on x,y,z; p-integral IR divergent as written -> malformed (UNCLEAR/MINOR).
- (D.9): orphan line, incomplete equation (MINOR).
- (E.2): W2 = 0 identically: OK (each of 4 structures cancels: -1-1+2).
- (E.4): vanishes after x<->y (d<->e) symmetrisation: OK given (E.4). TODO: parse (E.3) -> (E.4).
- (E.7) X_alpha^(2): vanishes after symmetrisation with f^abc: OK (checked by relabelling).
- Ref [1] arXiv 2607.18373 cannot be checked (not in my knowledge).

## Sec 4 (p21-28)
- (4.3)-(4.5): dressed number operator Omega a^dag a Omega^dag, insertion S S^dag: OK.
- (4.7)-(4.11): completeness, <0|a = sqrt(2pi)<g|, (4.9): OK.
- (4.13)/(4.27): OK (barred creation operator abar^dag gives U U^T=1). LO (4.29)-(4.31): OK, prefactor alpha_s/(4 pi^4 k+) re-derived;
  matches Kovner-Lublinsky LO (ref [10]) [from memory].
- (4.15),(4.16),(4.17),(4.18): structure re-derived from <g|Omegabar^dag Omega|0> + unitarity (3.14): OK.
- LIKELY ERROR (4.14) and hence (4.34): direct expansion gives
    Nbar^(2)[U A2 - Abar2] + Abar2 [Nbar^(2) - N^(2)]   (Nbar from Omegabar^dag stands to the LEFT of Omega's one-gluon term)
  paper has N^(2) (unbarred) in the first term. Difference (Nbar-N)(U A2 - Abar2) is nonzero, O(g^3), proportional to ln(vee/Lambda).
- (4.20)-(4.23): re-derived (incl. ordering of the two Abar2 factors, U^{cb}(v) placement): OK.
- Prefactors of (4.34)-(4.50) (1/(2pi)^3, 2/(2pi)^4, 4/(2pi)^4, 1/(2pi)^4): OK.
- (4.33) calls the conjugate LO amplitude "A_(0)^dag" (MINOR notation).

## Sec 5-6 (p28-40)
- (5.6) <-> (5.8)/(5.9): verified analytically that (5.6) is exactly -log(vee/k+) H_BFKL acting on the LO integrand
  (all 8 kernel blocks incl. signs from K(w-z)=-K(z-w)). Prefactor g^4/(128 pi^8) = (alpha_s Nc/2pi^2)(alpha_s/4pi^4): OK.
- (5.7): transformed to momentum space: dn(p)/dY = (alpha_s Nc/pi^2) int d^2q p^2/(q^2(p-q)^2)[n(q) - n(p)/2], i.e. BFKL for
  phi = n/p^2 with standard trajectory: OK.
- (5.12) JIMWLK normalisation standard (KL form). TODO numeric check of (5.11) = -H_JIMWLK on LO.
- (6.2): polarisation contraction verified by hand: OK (incl. d_perp term).
- (6.3),(6.4): verified (d-dim FT; MSbar with int d^dk normalised as in 2D): OK.
- (6.5): verified incl. subtle point: d_perp=2-eps times 2/eps gives -1, cancelled by +1 from trace of u^m u^m'/u^2 term;
  traceless remainder coefficient 4Nc xi(1-xi): OK.
- (6.6),(6.15) [2ln(k+/Lambda)-11/6]: OK. (6.7) OK. (6.8): verified via substitution z-z'=xi s, FT of ln s^2 = -4pi/k^2,
  and int_{k+/vee}^1 (1-xi)/xi = ln(vee/k+) -1 + k+/vee: OK.
- (6.12),(6.14) colour identities: OK.
- (6.13): ratio A^(3)/A^(1) from (3.85) -> g^4 Nc/(32 pi^4): OK. (6.16)+(6.13) -> (6.17): 11/3 cancels exactly: OK.
- (6.18) bookkeeping of eps-poles x ln(k+/Lambda): -1+2-1=0 and -1+1/2 = -1/2 ln(1-k+/vee): OK.
- (6.20) zeta^3 Jacobian for d^3k=dk+ d^2k: OK. (6.21) sign consistent with (6.19). (6.24) consistent with DGLAP for D.
- (6.26),(6.27): OK algebra; Q^2 = 4e^{-2gamma}/(z-z')^2.
- CONCEPT/UNCLEAR: coupling counterterm and external-gluon self-energy are never written; the beta0/2 delta(1-xi) pole needed in (6.21)
  is supplied only by the sentence "Neither the coupling counterterm nor the self energy comes with a scale". The UV poles of I.II and I.V
  cancel each other completely (6.17), so the coupling renormalisation pole -beta0 (2/eps) LO must be cancelled by the UV half of the
  scaleless self energy (3.77) while its IR half supplies beta0/2 delta(1-xi). This is presumably right but must be shown.
- CONCEPT: running-coupling scale ends up |z-z'| (~1/k) only; known rc results for LO gluon production (Kovchegov-Weigert / Horowitz-Kovchegov
  2010-11) have a more complicated scale structure ("triumvirate"). Paper should compare / discuss scheme (part may sit in finite terms of I.V).
- (7.1)-(7.3): colour averages OK (d^{abc}d^{abc}=(Nc^2-4)(Nc^2-1)/Nc).
- (7.4),(7.5): sign/prefactor consistent with (3.85) (bracket written as [U(x')-U(w')] with -67/9+pi^2/3): OK.

## Sec 7 (p40-63) reading notes
- (7.30): re-expressed from (6.5) traceless term with xi=k+/(k++p+): dxi/xi^2 xi(1-xi) = p+ dp+/(k++p+)^2, prefactor g^4 Nc/(8pi^4) x (-2 traceless): OK.
  second line = the "-1" of (6.8): -g^4 Nc/(2 pi^3 k^2): OK.
- (7.32) vs (7.11): kernels identical with opposite sign; colour operators shown equal by relabelling (U(z)U^T(z)=1): I.IV + III.I = 0 OK.
- (7.6)->(7.8): commutator remainders: <rho1{rho2,rho3}> = 2<S> + <[rho1,rho2]rho3> + <[rho1,rho3]rho2>; f^{hbc} d^{b'bc}=0 kills sym part of first
  structure; sym part of second structure: -f^{abc}U^{bd}(x)U^{ce}(y)d^{b'de}U^{ab'}(x') = + f^{hmn}d^{hst}[U^T(x)U(y)]^{ns}[U^T(x)U(x')]^{mt}: OK.
  delta(x'-x) and delta(x'-y) N_c Tr terms: OK.
- (7.15) suspicious: third trace "Tr{T^e U^dag(x) U(z) T^e U^dag(z) U(w')}" vs expected (by x'->w' analogy with second) "Tr{T^e U^dag(x) U(w') T^e U^dag(w') U(z)}". TODO numeric.
- (7.14): subtraction "N_c U^{af}(y)" at valence point y, not at the gluon point as in (6.14) -> needs explanation (UNCLEAR).

## Sec 3.2.2 re-derivations (analytic, by hand)
- (3.47) re-derived from (3.46)+(C.2)+(C.3) incl. prefactor ig^2f/8pi^3 and denominators: OK.
- (3.48) from (3.47): OK (contraction gives -2[br]).
- (3.51) re-derived from (3.50): OK (f^{adb} = -f^{abd} gives the + sign).
- ERROR(typo-level): (3.52) overall sign. (3.51) with p+=xi k+ gives +(ig^2 f/4pi^3) xi^{3/2}/(1-xi) [br]/((p-xi k)^2(p^2-xi k^2)),
  [br]=(p-xi k)^i(k-p)^j-(1/xi)(p-xi k)^j(k-p)^i-delta_ij (p-xi k).(k-p)/(1-xi) = (k-p)^m(p-xi k)^l T_{ijlm}.
  Paper (3.52) has "-". (3.53) (FT) and (3.89)/(3.90) agree with the + sign, so the typo does not propagate.
- (3.53) contains undefined "X^2" (should be (x-z)^2) MINOR.
- (3.55),(3.58): OK. (3.62)-(3.64): OK; energy-denominator pole cancels in {rho,rho} part, survives in [rho,rho] part.
- (3.68),(3.69): OK (bracket = 2(p-xi k)^m T). (3.70) FT: OK. (3.72),(3.73): OK.
- (3.43),(3.49),(3.56),(3.59),(3.65),(3.66): FTs via (D.1)-(D.5): OK.
- (3.89)<->(3.90) consistent; B3 assembly from LCWFs x (2pi)^3: OK. (3.92),(3.93),(3.95) C1: OK.
- Note: E_k-E_gg vanishes only at exactly collinear p=xi k (integrable), E_k-E_p vanishes on circle p^2=xi k^2 (needs prescription).

## Final numeric checks (session 2)
- check_lcwf.py: (3.48) dev 1e-14 OK; (3.52) paper sign "-" dev 2.0 FAIL, "+" sign dev 2e-13 OK; (3.69) dev 2e-14 OK;
  (3.30)->(3.31) finite parts agree to ~1e-5 (O(Lambda/k+) and quadrature), UV coefficients agree to 1e-7.
- check_jimwlk_colour.py: (5.11) = -log * H_JIMWLK on LO operator, all 8 kernel blocks OK; spurious K(x,w,z), K(y,w',z) coefficients vanish OK.
  (7.15) colour average: direct = paper form. My earlier suspicion about the third trace is WITHDRAWN: the two trace forms are equal
  (numerically identical for random U), so the paper's form is correct.
  (6.12): f f S S = Nc S OK.
- check_716_colour.py: (7.16)->(7.17) colour average: symmetric d-part, delta(x'-x) part and delta(y-x) part all agree exactly.
- (3.87) <-> (3.88): substitution k+ = xi K, p+ = (1-xi) K reproduces (3.88) term by term. (3.86)->(3.87) not re-derived.
- Equation numbering: 301 numbered equations, no gaps or duplicate labels.

## CORRECTIONS after re-reading at high resolution (supersede earlier entries above)
- (4.14)/(4.34): the paper DOES write N-bar^(2) in the first term: N-bar^(2)[U A2 - A-bar2] + A-bar2[N-bar^(2) - N^(2)].
  This is exactly what I derived. My earlier "LIKELY ERROR" came from misreading a low-resolution render. WITHDRAWN; paper correct.
- (3.52): the printed prefactor is +i g^2 f/(4 pi^3). My numeric check confirms the "+" sign. The script had mislabelled the
  printed sign as "-". Labels fixed in check_lcwf.py. WITHDRAWN; paper correct.
- (2.18)/(B.8) sign: re-checked at high resolution: printed "+ (p^+ + q^+)/(q^+ - p^+) k^i" -> issue stands.
- (7.14): the subtraction at y is compensated by an explicit second term ~ N_c [U(y) - U(x)] in (7.14) itself. Downgraded to
  "kernel of the compensating term and integrability at z -> x not verified".
