"""Numerical colour-algebra checks with random SU(3) Wilson lines.

1. Eq. (5.11) versus  -H_JIMWLK (5.12) acting on the LO operator
      O = Tr[(U^dag(x) - U^dag(w)) (U(y) - U(w'))]        (adjoint, U real orthogonal)
   For every kernel K(a,b,z) the coefficient produced by H is computed directly from
   J_L^e U = T^e U, J_R^e U = U T^e, J_L^e U^T = -U^T T^e, J_R^e U^T = -T^e U^T and
   S^{ef}(z) = Tr[U^T(z) T^e U(z) T^f]/Nc, and compared with the paper's bracket.

2. Eq. (7.15): colour average of
      [U(x')-U(w')]^{ab'} [ -f^{adc} f^{b'be} U^{db}(x) U^{ce}(z) + Nc U^{ab'}(y) ]
   compared with the paper's trace form.

3. Identities (6.12)/(6.14).
Run:  python3 check_jimwlk_colour.py
"""
import itertools
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(7)
Nc = 3

# Gell-Mann / 2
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
f = np.zeros((8, 8, 8))
for a, b, c in itertools.product(range(8), repeat=3):
    f[a, b, c] = np.real(-2j * np.trace((t[a] @ t[b] - t[b] @ t[a]) @ t[c]))
T = -1j * f  # (T^a)_{bc} = -i f^{abc}


def rand_adj():
    H = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    H = (H + H.conj().T) / 2
    V = expm(1j * H)
    U = np.zeros((8, 8))
    for a, b in itertools.product(range(8), repeat=2):
        U[a, b] = np.real(2 * np.trace(t[a] @ V @ t[b] @ V.conj().T))
    return U


def tr(M):
    return np.trace(M)


# ---------------------------------------------------------------- check 1
# O is a sum of terms  s * Tr[ A^T B ] with A in {U(x), U(w)} and B in {U(y), U(w')}
#   O = Tr[Ux^T Uy] - Tr[Ux^T Uwp] - Tr[Uw^T Uy] + Tr[Uw^T Uwp]
pts = ["x", "w", "y", "wp", "z"]
U = {p: rand_adj() for p in pts}
S = np.array([[np.real(tr(U["z"].T @ T[e] @ U["z"] @ T[g])) / Nc for g in range(8)] for e in range(8)])
assert np.allclose(np.einsum('ef,f...->e...', S, T), np.array([U["z"].T @ T[e] @ U["z"] for e in range(8)]))

terms = [(+1, "x", "y"), (-1, "x", "wp"), (-1, "w", "y"), (+1, "w", "wp")]


def act(a, b, kind):
    """Apply J(a)J(b) (kind = 'LL','RR','LRS') to O and return the number.
    Left factor is A^T (A at pa), right factor is B (B at pb)."""
    tot = 0.0
    for s, pa, pb in terms:
        A, B = U[pa], U[pb]
        for e in range(8):
            for g in (range(8) if kind == "LRS" else [e]):
                w8 = -2 * S[e, g] if kind == "LRS" else 1.0
                if w8 == 0:
                    continue
                # derivative actions on A^T and on B
                def dA(op, idx, M):  # acting on A^T
                    return (-M @ T[idx]) if op == "L" else (-T[idx] @ M)

                def dB(op, idx, M):  # acting on B
                    return (T[idx] @ M) if op == "L" else (M @ T[idx])
                op1, op2 = {"LL": ("L", "L"), "RR": ("R", "R"), "LRS": ("L", "R")}[kind]
                i1, i2 = e, g
                # J_{op1}^{i1}(a) J_{op2}^{i2}(b): apply op2 at b first, then op1 at a
                At, Bm = A.T.copy(), B.copy()
                # list of (point, factor) that can be hit
                res = 0.0
                # apply second operator (at b)
                cand = []
                if pa == b:
                    cand.append(("A", dA(op2, i2, At), Bm))
                if pb == b:
                    cand.append(("B", At, dB(op2, i2, Bm)))
                for _, A2, B2 in cand:
                    if pa == a:
                        res += tr(dA(op1, i1, A2) @ B2)
                    if pb == a:
                        res += tr(A2 @ dB(op1, i1, B2))
                tot += s * w8 * res
    return np.real_if_close(tot)


def Hcoef(a, b):
    return act(a, b, "LL") + act(a, b, "RR") + act(a, b, "LRS")


def P(*names):
    return {"x": U["x"], "w": U["w"], "y": U["y"], "wp": U["wp"], "z": U["z"]}


def Tr2(A, B):  # Tr{A^dag B}
    return tr(U[A].T @ U[B])


def TrT(A, B, C, D):  # Tr{T^e U^dag(A)U(B) T^e U^dag(C) U(D)}
    return sum(tr(T[e] @ U[A].T @ U[B] @ T[e] @ U[C].T @ U[D]) for e in range(8))


def TrTT(A, B, C, D):  # Tr{T^e U^dag(A)U(B)} Tr{T^e U^dag(C)U(D)}
    return sum(tr(T[e] @ U[A].T @ U[B]) * tr(T[e] @ U[C].T @ U[D]) for e in range(8))


paper = {
    ("w", "wp"): 4 * Nc * Tr2("w", "wp") - 2 * TrT("w", "wp", "wp", "z") - 2 * TrT("w", "wp", "z", "w"),
    ("x", "wp"): -4 * Nc * Tr2("x", "wp") + 2 * TrT("wp", "x", "x", "z") + 2 * TrT("wp", "x", "z", "wp"),
    ("x", "y"): 4 * Nc * Tr2("x", "y") - 2 * TrT("x", "y", "y", "z") - 2 * TrT("x", "y", "z", "x"),
    ("y", "w"): -4 * Nc * Tr2("w", "y") + 2 * TrT("w", "y", "y", "z") + 2 * TrT("w", "y", "z", "w"),
    ("wp", "wp"): (-2 * Nc * Tr2("w", "wp") + 2 * Nc * Tr2("x", "wp") - TrT("wp", "x", "wp", "z")
                   - TrT("wp", "x", "z", "wp") + TrT("w", "wp", "wp", "z") + TrT("w", "wp", "z", "wp")
                   + TrTT("wp", "x", "wp", "z") + TrTT("w", "wp", "wp", "z")),
    ("w", "w"): (-2 * Nc * Tr2("w", "wp") + 2 * Nc * Tr2("w", "y") + TrT("w", "wp", "w", "z")
                 + TrT("w", "wp", "z", "w") - TrT("w", "y", "w", "z") - TrT("w", "y", "z", "w")
                 - TrTT("w", "wp", "w", "z") + TrTT("w", "y", "w", "z")),
    ("x", "x"): (2 * Nc * Tr2("x", "wp") - 2 * Nc * Tr2("x", "y") - TrT("wp", "x", "x", "z")
                 - TrT("wp", "x", "z", "x") + TrT("x", "y", "x", "z") + TrT("x", "y", "z", "x")
                 - TrTT("wp", "x", "x", "z") - TrTT("x", "y", "x", "z")),
    ("y", "y"): (2 * Nc * Tr2("w", "y") - 2 * Nc * Tr2("x", "y") - TrT("w", "y", "y", "z")
                 - TrT("w", "y", "z", "y") + TrT("x", "y", "y", "z") + TrT("x", "y", "z", "y")
                 - TrTT("w", "y", "y", "z") + TrTT("x", "y", "y", "z")),
}

print("Check 1: (5.11) bracket vs -H_JIMWLK acting on Tr[(U^dag(x)-U^dag(w))(U(y)-U(w'))]")
all_pairs = [("w", "wp"), ("x", "wp"), ("x", "y"), ("y", "w"), ("wp", "wp"), ("w", "w"), ("x", "x"), ("y", "y"),
             ("x", "w"), ("y", "wp")]
for a, b in all_pairs:
    h = Hcoef(a, b) + (Hcoef(b, a) if a != b else 0.0)
    pv = paper.get((a, b), 0.0)
    print(f"  K({a},{b},z): -H coefficient = {np.real(-h):+.6f}   paper = {np.real(pv):+.6f}   "
          f"{'OK' if abs(-h - pv) < 1e-8 * (1 + abs(pv)) else 'MISMATCH'}")

# ---------------------------------------------------------------- check 2  (7.15)
print("\nCheck 2: colour structure in (7.14)->(7.15)")
Ux, Uz, Uy, Uxp, Uwp = (rand_adj() for _ in range(5))
U.update({"x": Ux, "z": Uz, "y": Uy, "xp": Uxp, "wp": Uwp})
D = Uxp - Uwp
# direct: delta^{b' f}/(Nc^2-1) <rho rho> ; keep [ ... ] with f=b'
direct = (-np.einsum('ab,adc,bge,dg,ce->', D, f, f, Ux, Uz) + Nc * np.einsum('ab,ab->', D, Uy))
paper715 = (Nc * tr((Uxp - Uwp).T @ Uy) - TrT("x", "xp", "xp", "z") + TrT("x", "z", "z", "wp"))
alt715 = (Nc * tr((Uxp - Uwp).T @ Uy) - TrT("x", "xp", "xp", "z") + TrT("x", "wp", "wp", "z"))
print(f"  direct colour sum                         = {direct:+.6f}")
print(f"  paper (7.15) form                         = {np.real(paper715):+.6f}")
print(f"  with 3rd trace Tr{{T U^dag(x)U(w')T U^dag(w')U(z)}} = {np.real(alt715):+.6f}")
print(f"  Tr{{T U^dag(x)U(z)T U^dag(z)U(w')}} = {np.real(TrT('x','z','z','wp')):+.6f}  vs  "
      f"Tr{{T U^dag(x)U(w')T U^dag(w')U(z)}} = {np.real(TrT('x','wp','wp','z')):+.6f}")

# ---------------------------------------------------------------- check 3  (6.12)/(6.14)
Sz = rand_adj()
lhs = np.einsum('abc,def,be,cf->ad', f, f, Sz, Sz)
print("\nCheck 3: f^{abc} f^{def} S^{be} S^{cf} = Nc S^{ad}:", np.allclose(lhs, Nc * Sz))
