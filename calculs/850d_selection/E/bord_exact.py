# Bord du domaine souple F2 avec la selection exacte (758) : souple si f1 - f0 - ressort + W0p + 2 Ups/r < 0
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
A0v = 1.132e-10; Bv = 6 * A0v; Apol = Bv ** 2 / (2 * np.pi * G); W0p = 1.6565e-3 / (16 * np.pi) * Apol; Ups = 5.96e5
kap, fcx = 10.0, 0.84
Dy2 = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def gy(gN):
    if gN > 1e3 * A0v: return gN + A0v, 1e3
    return Bv * (2 * (yy := brentq(lambda t: 2 * Bv * (t - Dy2(t)) - gN, 0, 1e9)) - Dy2(yy)), yy
def U_of_y(Y):  # U(P(Y)) = int_0^Y g(y) dP/dy dy, P = B D(y)/(4 pi G)
    return quad(lambda y: Bv * (2 * y - Dy2(y)) * Bv * ((Dy2(y + 1e-9) - Dy2(y - 1e-9)) / 2e-9) / (4 * np.pi * G), 0, Y, limit=200)[0]
def bord_exact(M200, Mb, eb=None, z=0.0):
    eb = W0p if eb is None else eb
    R2 = R200of(M200); c = cDM(M200); rs = R2 / c; rhos = M200 / (4 * np.pi * rs ** 3 * mf(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2); Mr = lambda r: M200 * mf(r / rs) / mf(c)
    try: Rs = Rsp(M200, min(z, 2.0), 1.5)
    except ValueError: Rs = 1.8 * R2
    def D(r):
        gN = G * Mb / r ** 2; g, y = gy(gN); Peq = (g - gN) / (4 * np.pi * G); Pc = G * fcx * Mr(r) / r ** 2 / (4 * np.pi * G)
        f1 = U_of_y(min(y, 50.0)) - gN * Peq - 2 * np.pi * G * Peq ** 2; f0 = -gN * Pc - 2 * np.pi * G * Pc ** 2
        spring = 1.5 * kap * fcx * 3 * quad(lambda x: rho(x) * G * Mr(x) / x ** 2, r, 200 * R2, limit=200)[0] / 3 if r < Rs else 0.0
        # spring = (kappa/2) rho_c 3 sigma^2 avec rho sigma^2 = int_r^inf rho G M / x^2 dx
        return -(f1 - f0) + spring - eb - 2 * Ups / r
    rr = np.geomspace(0.01 * R2, 10 * R2, 160)
    for r in rr:
        if D(r) <= 0: return r, Rs, R2
    return rr[-1], Rs, R2
