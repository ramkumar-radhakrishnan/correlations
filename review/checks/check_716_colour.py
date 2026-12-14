"""Numerical check of the colour average (7.16) -> (7.17) with random SU(3) adjoint Wilson lines.

Operator (7.16), summed over a, b:
  F^{ab}_{AB} {rho^A(x'), rho^B(y)}  x  G^{ab}_C rho^C(x)
  F = U^{aA}(w') delta^{bB} - [U^T(z) U(y)]^{bB} U^{aA}(x')
  G = f^{cbC} U^{ac}(w) - f^{acd} U^{cb}(z) U^{dC}(x)
Colour-singlet average of {r2, r3} r1 (r1 = rho^C(x), r2 = rho^A(x'), r3 = rho^B(y)):
  = 2<S> - <[r1,r2] r3> - <[r1,r3] r2>
  <S^{ABC}> = Nc d^{ABC} d^{abc}<S^{abc}> / ((Nc^2-4)(Nc^2-1))
  [r1,r2] = i f^{CAD} rho^D(x) delta(x-x'),  <rho^D rho^B> = delta^{DB} <rho^f rho^f>/(Nc^2-1)
So the three colour structures to compare with (7.17) are
  sym:        d^{ABC} C^{ABC}                       (paper: -[f d UU UU - f d UU UU + f d UU UU])
  delta(x'-x): -i f^{CAB} C^{ABC} at x'=x            (paper: -i [Nc Tr + Nc Tr - Tr T.. - Tr T..])
  delta(y-x):  -i f^{CBA} C^{ABC} at y=x             (paper: +i [Nc Tr + Nc Tr - Tr T.. - Tr T..])
Run:  python3 check_716_colour.py
"""
import itertools
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(11)
Nc = 3
lam = np.zeros((8, 3, 3), dtype=complex)
lam[0][0, 1] = lam[0][1, 0] = 1
lam[1][0, 1], lam[1][1, 0] = -1j, 1j
lam[2][0, 0], lam[2][1, 1] = 1, -1
lam[3][0, 2] = lam[3][2, 0] = 1
lam[4][0, 2], lam[4][2, 0] = -1j, 1j
lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2], lam[6][2, 1] = -1j, 1j
lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
t = lam / 2
f = np.zeros((8, 8, 8)); d = np.zeros((8, 8, 8))
for a, b, c in itertools.product(range(8), repeat=3):
    f[a, b, c] = np.real(-2j * np.trace((t[a] @ t[b] - t[b] @ t[a]) @ t[c]))
    d[a, b, c] = np.real(2 * np.trace((t[a] @ t[b] + t[b] @ t[a]) @ t[c]))
T = -1j * f
assert np.isclose(np.einsum('abc,abc', d, d), (Nc**2 - 4) * (Nc**2 - 1) / Nc)


def rand_adj():
    H = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); H = (H + H.conj().T) / 2
    V = expm(1j * H)
    return np.array([[np.real(2 * np.trace(t[a] @ V @ t[b] @ V.conj().T)) for b in range(8)] for a in range(8)])


def colour_tensor(Uwp, Uz, Uxp, Uy, Uw, Ux):
    F = np.einsum('aA,bB->abAB', Uwp, np.eye(8)) - np.einsum('bB,aA->abAB', Uz.T @ Uy, Uxp)
    G = np.einsum('cbC,ac->abC', f, Uw) - np.einsum('acd,cb,dC->abC', f, Uz, Ux)
    return np.einsum('abAB,abC->ABC', F, G)


def TrT(A, B, C, D):  # Tr{T^e A^T B T^e C^T D}
    return sum(np.trace(T[e] @ A.T @ B @ T[e] @ C.T @ D) for e in range(8))


def fdUU(M1, M2):  # f^{hmn} d^{hst} M1^{ns} M2^{tm}
    return np.einsum('hmn,hst,ns,tm->', f, d, M1, M2)


Uwp, Uz, Uxp, Uy, Uw, Ux = (rand_adj() for _ in range(6))
# --- symmetric part
C = colour_tensor(Uwp, Uz, Uxp, Uy, Uw, Ux)
lhs = np.einsum('ABC,ABC->', d, C)
paper = -(fdUU(Ux.T @ Uz, Uwp.T @ Ux) - fdUU(Ux.T @ Uy, Uxp.T @ Ux) + fdUU(Uz.T @ Uy, Uxp.T @ Uw))
print(f"sym part:      direct {lhs:+.8f}   paper {paper:+.8f}")
# --- delta(x'-x): set U(x') = U(x)
C = colour_tensor(Uwp, Uz, Ux, Uy, Uw, Ux)
lhs = -1j * np.einsum('CAB,ABC->', f, C)
paper = -1j * (Nc * np.trace(Ux.T @ Uy) + Nc * np.trace(Uw.T @ Uwp) - TrT(Ux, Uz, Uz, Uwp) - TrT(Ux, Uw, Uz, Uy))
print(f"delta(x'-x):   direct {lhs:+.8f}   paper {paper:+.8f}")
# --- delta(y-x): set U(y) = U(x)
C = colour_tensor(Uwp, Uz, Uxp, Ux, Uw, Ux)
lhs = -1j * np.einsum('CBA,ABC->', f, C)
paper = +1j * (Nc * np.trace(Ux.T @ Uxp) + Nc * np.trace(Uw.T @ Uwp) - TrT(Ux, Uz, Uz, Uwp) - TrT(Ux, Uz, Uw, Uxp))
print(f"delta(y-x):    direct {lhs:+.8f}   paper {paper:+.8f}")
