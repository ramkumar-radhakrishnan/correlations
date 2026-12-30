# s7s_III3b_inst.py -- finiteness of Group III, term III, quadratic part (draft (7.38); new (7.32)-(7.35)) for vee -> infinity,
# checked with the actual kernels K^(y')_(3b), K^(z)_(3b) of Eq. (s7-K3b) and the averaged colour operator (s7-O3b-avg).
# At fixed w, x, x', z (z = 0) define, with k^+ = 1, q = k (1 + p^+), (phase e^{-ik.(w-y')} e^{-ik.(z-y')p^+} -> e^{i q.y'})
#   F(p^+) = int d^2y' [ K^(y')(p^+,y') c(y') e^{i q.y'}  -  plus-subtraction  +  K^(z)(p^+,y') c(z) e^{i q.y'} ],
#   c(v) = Tr{(U^T(v)-U^T(x')) M},  M = N_c (U(x)-U(z)) - U(z) T^e U^T(z)(U(w)-U(z)) T^e   (SU(3), adjoint, real U).
# The p^+ integral int_0^vee dp^+ F converges for vee -> infinity iff F falls faster than 1/p^+.
# The y' integral: polar grids around z and around x' with a smooth partition of unity, smooth radial cut-off at large r
# (checked: result independent of the cut-off radius).
import numpy as np, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); out = []
def pr(*a): s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------- SU(3) adjoint ----------------
f = np.zeros((8, 8, 8))
for (a, b, c), v in {(0,1,2):1, (0,3,6):.5, (0,4,5):-.5, (1,3,5):.5, (1,4,6):.5, (2,3,4):.5, (2,5,6):-.5,
                     (3,4,7):np.sqrt(3)/2, (5,6,7):np.sqrt(3)/2}.items():
    for (i, j, k), s in zip(itertools.permutations((a, b, c)), (1, -1, -1, 1, 1, -1)):
        f[i, j, k] = s * v
F = f                                   # F^a_{bc} = f_{abc}, real antisymmetric; T^a = -i F^a
T = -1j * F
rng = np.random.default_rng(7)
n1 = rng.normal(size=8); n1 /= np.linalg.norm(n1); n2 = rng.normal(size=8); n2 /= np.linalg.norm(n2)
F1 = np.einsum('a,abc->bc', n1, F); F2 = np.einsum('a,abc->bc', n2, F)
l1, V1 = np.linalg.eig(F1); l2, V2 = np.linalg.eig(F2)            # eigenvalues i*lambda
c1, c2 = np.array([0.5, 0.2]), np.array([-0.3, -0.6])
prof1 = lambda X, Y: 2.2 * np.exp(-((X - c1[0])**2 + (Y - c1[1])**2) / 0.8)
prof2 = lambda X, Y: 1.7 * np.exp(-((X - c2[0])**2 + (Y - c2[1])**2) / 1.1)
def Umat(P):
    E1 = (V1 * np.exp(l1 * prof1(*P))) @ np.linalg.inv(V1); E2 = (V2 * np.exp(l2 * prof2(*P))) @ np.linalg.inv(V2)
    return np.real(E1 @ E2)
z = np.array([0.0, 0.0]); x = np.array([0.6, 0.3]); w = np.array([-0.4, 0.5]); xp = np.array([0.9, -0.8])
kvec = np.array([np.cos(0.3), np.sin(0.3)])
Uz, Ux, Uw, Uxp = (Umat(P) for P in (z, x, w, xp))
assert np.allclose(Uz @ Uz.T, np.eye(8))
Nc = 3
M = Nc * (Ux - Uz) - sum(Uz @ T[e] @ Uz.T @ (Uw - Uz) @ T[e] for e in range(8))
# c(v) = Tr{U^T(v) M} - Tr{U^T(x') M};  Tr{U^T M} = Tr{M^T E1 E2} = sum_ab G_ab e^{l1_a f1} e^{l2_b f2}
V1i, V2i = np.linalg.inv(V1), np.linalg.inv(V2)
G = (V2i @ M.T @ V1).T * (V1i @ V2)            # G_ab = (V2^-1 M^T V1)_{ba} (V1^-1 V2)_{ab}
def cfun(X, Y):
    e1 = np.exp(np.multiply.outer(prof1(X, Y), l1)); e2 = np.exp(np.multiply.outer(prof2(X, Y), l2))
    return np.real(np.einsum('...a,ab,...b->...', e1, G, e2)) - np.trace(Uxp.T @ M)
# check of cfun against direct matrices
for P in (np.array([0.3, -0.1]), np.array([1.2, 0.7])):
    assert abs(cfun(*P) - np.trace((Umat(P) - Uxp).T @ M)) < 1e-10
pr('colour: c(x\') = %.1e (must vanish), c(z) = %.6f, |M| = %.3f' % (cfun(*xp), cfun(*z), np.linalg.norm(M)))

# ---------------- kernels of Eq. (s7-K3b), k^+ = 1 ----------------
def K(ux, uy):
    u2 = ux**2 + uy**2; return ux / u2, uy / u2
dot = lambda a, b: a[0] * b[0] + a[1] * b[1]
xz, xw, zw = x - z, x - w, z - w
xz2, xw2, zw2 = xz @ xz, xw @ xw, zw @ zw
Kzw, Kxw, Kxz = K(*zw), K(*xw), K(*xz)
def kernels(p, Y1, Y2):
    """returns (Ky_reg, Ky_inst, Ky_plus, Kz_reg, Kz_inst) at y'=(Y1,Y2): K^(y') = Ky_reg + Ky_inst + [k/(p(p+k))]_+ Ky_plus,
       K^(z) = Kz_reg + Kz_inst (inst = the -1/(k (x-z)^2) pieces, reg = the rest)."""
    Kyz = K(Y1 - z[0], Y2 - z[1]); Kxpy = K(xp[0] - Y1, xp[1] - Y2); Kxpz = K(*(xp - z))
    D = p * xz2 + xw2
    br1 = dot(Kyz, Kxpy) * (p * (xz2 - xw2) / (zw2 * (p + 1)**2)
            + p / (p + 1) * (xz @ Kzw - 0.5 * (xz @ Kxw) - (xz2 - xw2) / (2 * zw2))
            + 1 / (p + 1) * (xw @ Kzw + 0.5 * (xw @ Kxz) - (xz2 - xw2) / (2 * zw2)))
    br2 = (xz2 - xw2) / ((p + 1) * xw2) * (dot(xw, Kxpy) * dot(Kzw, Kyz) + 0.5 * dot(Kxz, Kyz) * dot(xw, Kxpy))
    br3 = -(dot(xz, Kyz) * dot(Kzw, Kxpy) - 0.5 * dot(xz, Kyz) * dot(Kxw, Kxpy)
            + dot(xw, Kyz) * dot(Kzw, Kxpy) + 0.5 * dot(Kxz, Kxpy) * dot(xw, Kyz))
    Ay = dot(xz, Kxpy) * dot(Kzw, Kyz) - 0.5 * dot(xz, Kxpy) * dot(Kxw, Kyz)
    Az = (xz @ Kxpz) * dot(Kzw, Kyz) - 0.5 * (xz @ Kxpz) * dot(Kxw, Kyz)
    Ky_reg = (br1 + br2 + br3) / D + xw2 / (xz2 * D) * Ay
    Ky_inst = -Ay / xz2
    Ky_plus = -(dot(xw, Kxpy) * dot(Kzw, Kyz) + 0.5 * dot(Kxz, Kyz) * dot(xw, Kxpy)) / xw2
    Kz_reg = -xw2 / (xz2 * D) * Az
    Kz_inst = Az / xz2
    return Ky_reg, Ky_inst, Ky_plus, Kz_reg, Kz_inst

# ---------------- y' quadrature ----------------
def grids(Rcut, dr, nth):
    """polar grids around z and x' with weights (incl. Jacobian), partition chi_x' = exp(-|y'-x'|^2/a^2),
       smooth radial cut-off around z: s(r) = 1 for r<Rcut, smooth step to 0 on [Rcut, 2 Rcut]."""
    a = 0.3
    def cut(r):
        t = np.clip((r - Rcut) / Rcut, 0, 1)
        return np.where(t <= 0, 1.0, np.where(t >= 1, 0.0, 1 / (1 + np.exp(1 / (1 - t + 1e-300) - 1 / (t + 1e-300)))))
    res = []
    for centre, rmax, part in ((z, 2 * Rcut, 'z'), (xp, 6 * a, 'xp')):
        r = np.arange(dr / 2, rmax, dr); th = np.arange(nth) * 2 * np.pi / nth
        R, TH = np.meshgrid(r, th, indexing='ij'); X = centre[0] + R * np.cos(TH); Y = centre[1] + R * np.sin(TH)
        chi = np.exp(-((X - xp[0])**2 + (Y - xp[1])**2) / a**2)
        Wt = R * dr * (2 * np.pi / nth) * (1 - chi if part == 'z' else chi)
        rz = np.hypot(X - z[0], Y - z[1]); Wt = Wt * cut(rz)
        res.append((X, Y, Wt))
    return res

def Fp(p, Rcut=4.0, dr=0.004, nth=2048):
    q = kvec * (1 + p); out = np.zeros(6, complex)    # Ky_reg c, Ky_inst c, plus, Kz_reg c(z), Kz_inst c(z), total
    cz = cfun(*z); pl = 1 / (p * (p + 1))
    for X, Y, Wt in grids(Rcut, dr, nth):
        for i in range(0, X.shape[0], 100):
            Xs, Ys, Ws = X[i:i + 100], Y[i:i + 100], Wt[i:i + 100]
            kr, ki, kp, zr, zi = kernels(p, Xs, Ys); c = cfun(Xs, Ys)
            ph = np.exp(1j * (q[0] * Xs + q[1] * Ys)); ph0 = np.exp(1j * (kvec[0] * Xs + kvec[1] * Ys))
            out[0] += np.sum(Ws * kr * c * ph); out[1] += np.sum(Ws * ki * c * ph)
            out[2] += np.sum(Ws * pl * kp * c * (ph - ph0))
            out[3] += np.sum(Ws * zr * cz * ph); out[4] += np.sum(Ws * zi * cz * ph)
    out[5] = out[:5].sum()
    return out

pr('F(p^+) and its pieces (k^+=1, |k|=1, |q| = 1+p^+); inst = the -1/(k^+(x-z)^2) terms, reg = the rest')
pr('   p+   |q|*|inst_y\'|  |q|*|inst_z|  q^2*|inst_y\'+inst_z|   p+^2*|reg_y\'+reg_z+plus|   p+^2*|F|')
rows = []
for p in (1, 3, 7, 15, 31):
    o = Fp(p); qq = 1 + p; rows.append((p, o))
    pr('%5d   %10.4f   %10.4f   %12.4f   %18.4f   %14.4f' % (p, qq * abs(o[1]), qq * abs(o[4]), qq**2 * abs(o[1] + o[4]),
                                                          p**2 * abs(o[0] + o[2] + o[3]), p**2 * abs(o[5])))
pr('cut-off and grid independence at p+=15:')
ref = dict(rows)[15][5]
for Rc, dr, nth in ((3.0, 0.004, 2048), (5.0, 0.004, 2048), (4.0, 0.003, 3072)):
    o = Fp(15, Rc, dr, nth); pr('   Rcut=%.1f dr=%.3f nth=%d   F = %.6e %+.6ei   rel. diff to reference %.1e' % (Rc, dr, nth, o[5].real, o[5].imag, abs(o[5] - ref) / abs(ref)))
open(os.path.join(HERE, 's7s_III3b_inst.log'), 'w').write('\n'.join(out) + '\n')
