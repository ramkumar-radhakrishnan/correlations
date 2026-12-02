# dklint.py -- exact bin integrals A^+, B^+, C^+ of DKL Eq. (4.8) (bin e^{-Delta} < k^+, p^+ < 1) and their LL forms.
import numpy as np
from scipy.integrate import quad
def A_ex(a, b, D):      # a = p^2, b = k^2 (transverse)
    eps = np.exp(-D)
    def inner(y):        # int_eps^1 dx 1/((x+y)(x a + y b))
        if abs(b - a) < 1e-12 * a:
            return (1/(eps+y) - 1/(1+y)) / a
        al = 1 / (y * (b - a))
        return al * (np.log((1 + y) / (a + y * b)) - np.log((eps + y) / (eps * a + y * b)))
    return quad(lambda t: inner(np.exp(t)) * np.exp(t), -D, 0, limit=400, epsrel=1e-12)[0]
def B_ex(a, b, D):
    eps = np.exp(-D)
    return quad(lambda t: np.log((a + np.exp(t) * b) / (eps * a + np.exp(t) * b)) / a, -D, 0, limit=400, epsrel=1e-12)[0]
def C_ex(a, d, D):      # a = p^2, d = (k-p)^2
    eps = np.exp(-D)
    return quad(lambda t: np.log((np.exp(t) * d + (1 - np.exp(t)) * a) / (np.exp(t) * d)) / a, -D, 0, limit=400, epsrel=1e-12)[0]
def A_LL(a, b, D):
    L = np.log(a / b)
    return ((D - L / 2) * L if D > L else 0.5 * D ** 2) / a
def B_LL(a, b, D):
    L = np.log(a / b)
    return ((0.5 * D ** 2 + D * L - 0.5 * L ** 2) if D > L else D ** 2) / a
def C_LL(a, d, D):
    return 0.5 * D ** 2 / a
