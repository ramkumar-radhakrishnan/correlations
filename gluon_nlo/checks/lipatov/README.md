# Dilute-target check of Group I against the one-loop Lipatov vertex

## 1. Dilute limit of the colour structures (done, `terms.py`)
U = exp(i alpha.T), expanded to second order, <alpha^a(u) alpha^b(v)> = delta^{ab} G(u-v).
Every Group I bracket reduces to (alpha(x') - alpha(w')) . L, with L linear in alpha:

| bracket | L (amplitude side), relative to Born N_c(N_c^2-1) |
|---|---|
| Born | alpha(w) - alpha(x) |
| I.II(2b), delta(x'-x) | (N_c/2)[(alpha(w)-alpha(x)) + (alpha(w)-alpha(y))] |
| I.II(2b), delta(x'-y) | (N_c/2)[(alpha(w)-alpha(y)) + (alpha(w)-alpha(x))] |
| I.III, delta(x'-x) | (N_c/2)[alpha(z) - alpha(y)] |
| I.III, delta(y-x) | (N_c/2)[alpha(z) - alpha(x')] (x' side) |
| I.III, delta(x'-y) | (N_c/2)[alpha(z) - alpha(y)] |
| I.V(5a), delta(x'-y), delta(x'-y') | see `terms.py` output |
| I.V(5b) | first bracket N_c[2 alpha(y) - alpha(x) - alpha(z)]/2, second = Born-like |
The three-charge (d^{abc}) brackets start at third order in alpha and drop out.

## 2. What can be compared
Born-proportional parts of the one-loop amplitude depend on the scheme
(rapidity cut-offs vs. Regge scale tau, UV counterterm, CDR vs. DR, and how the
rapidity logarithms were assigned to BFKL/JIMWLK). Example: the constant
67/9 - pi^2/3 of Group I.II multiplies the Born term and has no counterpart in the
one-loop vertex at O(eps^0).
The part of the one-loop amplitude that is NOT proportional to the Born vector
(in 2D: the component along eps^{ij} V_Born^j) is scheme independent and is the test.

## 3. Target: Del Duca, Schmidt, hep-ph/9810215, Eq. (32)/(39)
Born (light-cone gauge): V_Born = q_a/q_a^2 - k/k^2, k = q_a - q_b.
Ratio R = C^(1)/C^(0) = g^2 c_Gamma {...}, c_Gamma -> 1/(16 pi^2). Non-Born part = Im R:
  Im R / (g^2/16pi^2) = Im(q_a q_b^*) * { -beta0 L0(t1/t2)/t2
                        - (N_c/3) [ (t1+t2+2|k|^2) L2(t1/t2)/t2^3 + 1/(2 t1 t2) ] }
  t_i = -|q_i|^2, beta0 = 11 N_c/3 (N_f = 0),
  L0(x) = ln x/(1-x),  L2(x) = [ln x - x/2 + 1/(2x)]/(1-x)^3.

## 4. Still to do
- Assemble the Group I one-loop amplitude at O(rho alpha) in momentum space from the
  momentum-space coefficients of Omega (Sec. 3, e.g. R^i(q,p), B_3), including Group I.IV
  (it is part of the one-loop amplitude; its cancellation against III.I is virtual-real).
- Project on eps.V_Born and compare with Im R numerically for several (q_a, q_b).
- Check that the Group I rapidity-logarithm terms have no non-Born part (reggeization).
