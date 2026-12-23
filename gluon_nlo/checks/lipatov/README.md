# Dilute-target check of Group I against the one-loop Lipatov vertex

## 1. Dilute limit of the colour structures (done, `terms.py`)
U = exp(i alpha.T), expanded to second order, <alpha^a(u) alpha^b(v)> = delta^{ab} G(u-v).
Every Group I bracket reduces to (alpha(x') - alpha(w')) . L, with L linear in alpha:

| bracket | L (amplitude side), in units of the Born colour factor N_c(N_c^2-1) |
|---|---|
| Born | a(w) - a(x) |
| I.II(2b), delta(x'-x) and delta(x'-y) | (N_c/2) [2a(w) - a(x) - a(y)] |
| I.III, delta(x'-x) and delta(x'-y) | (N_c/2) [a(y) - a(z)] |
| I.III, delta(y-x) | (N_c/2) [a(x) - a(z)] |
| I.V(5a), delta(x'-y) and delta(x'-y') | (N_c/2) [a(y) + a(y') - a(x) - a(z)] |
| I.V(5b), first bracket | (N_c/2) [2a(y) - a(x) - a(z)] |
| I.V(5b), second bracket | a(y) - a(x) (Born form) |
(a = alpha; I.III with p+ integral has the same brackets with z -> w.)
The three-charge (d^{abc}) brackets start at third order in alpha and drop out.

## 2. What can be compared (corrected)
Group I is the interference of the Born amplitude with the one-loop amplitude.
In the dilute limit it is int_q phi_P(q) phi_T(k-q) 2 Re[V_Born . Delta A](k,q).
Writing Delta A = Re(R) V_Born + Im(R) eps.V_Born, the second part is orthogonal to
V_Born and drops out. Group I therefore contains only Re R, the Born-parallel part
(Del Duca-Schmidt say the same: "only the real part of this amplitude contributes").
The non-Born part Im R, which would be scheme independent, cannot be tested with the
cross section at this order.
Re R is scheme dependent: rapidity regulator (cut-offs Lambda, vee vs. Regge scale tau),
IR treatment (our transverse IR is cancelled against UV in scaleless integrals and
against Groups II/III), UV counterterm. Example: 67/9 - pi^2/3 in Group I.II.
Conclusion: Group I alone cannot be compared with the one-loop Lipatov vertex.
A meaningful dilute check needs the whole NLO result (Groups I-III) against NLO
k_T factorisation: one-loop Lipatov vertex + real central two-gluon production,
with the rapidity scales of BFKL expressed through our cut-offs.

## 3. Useful for that check: dilute amplitude as a matrix element
To first order in the target field, A^a(k) = i int_x alpha^c(x) <g(k)| Omega^dag J^c(x) Omega |0>,
J = rho + j_gluon (total colour charge density of the projectile). This follows from
Omega-bar^dag Omega = 1 + i[Omega^dag, Q_alpha] Omega, Q_alpha = int alpha^c J^c.

## 4. Target formula, Del Duca-Schmidt hep-ph/9810215 Eq. (32), N_f = 0
Born (LC gauge): V_Born = q_a/q_a^2 - k/k^2, k = q_a - q_b, t_i = -|q_i|^2.
R = g^2/(16 pi^2) { N_c[ (1/eps) ln(tau/|k|^2)((mu^2/-t1)^eps + (mu^2/-t2)^eps)
      - (mu^2/|k|^2)^eps (1/eps^2 - pi^2/3) - (1/2) ln^2(t1/t2) ] - beta0/(2 eps)
      - (beta0/2)(t1+t2+2 q_a q_b^*) L0(t1/t2)/t2
      + (N_c/3)[ |k|^2 - (2 t1 t2 + (t1+t2+2|k|^2) q_a q_b^*) L2(t1/t2)/t2^3 - q_a q_b^*/(2 t1 t2) ] },
L0(x) = ln x/(1-x), L2(x) = [ln x - x/2 + 1/(2x)]/(1-x)^3, Re(q_a q_b^*) = -(t1+t2+|k|^2)/2.
