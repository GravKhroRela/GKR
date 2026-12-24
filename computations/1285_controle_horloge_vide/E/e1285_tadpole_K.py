"""1285 — Contrôle du couplage horloge–vide (terme varpi_K).

Lecture locale de K : la contrainte de moment donne P*lam*D_i K = -D_i varpi_K,
d'où u - 1 = dK/K = (p V_p - 2V)(a0 u) / (162 lam u a0^2)  (homogénéité de V).
On compare : lecture locale (autocohérente avec la loi), moyenne sur le domaine,
lissage de Yukawa double, moyenne sur la tranche (mode homogène, raideur de Friedmann).
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

G = 6.674e-11; c = 2.998e8; Msun = 1.989e30; kpc = 3.0857e19; Mpc = 1e3 * kpc
a0 = 1.132e-10; alpha = 3e-6; lam = alpha / (1 - 2 * alpha)


def W(p, a):
    """p V_p - 2 V, avec V(p; a) = a^2 (1-s)^3 (5/3+s), s = sqrt(1-p/a)."""
    x = min(p / a, 1 - 1e-13); s = np.sqrt(1 - x)
    V = a * a * (1 - s) ** 3 * (5 / 3 + s)
    dfx = (-3 * (1 - s) ** 2 * (5 / 3 + s) + (1 - s) ** 3) * (-1 / (2 * s))
    return p * a * dfx - 2 * V


def glaw(gb, a):
    f = lambda g: (g - gb) * (2 * g - gb) ** 2 - a * gb * (4 * g - 3 * gb)
    return brentq(f, gb * (1 + 1e-14), gb + a)


def local_reading(x):
    gb = x * a0; u = 1.0
    for _ in range(400):
        a = u * a0; g = glaw(gb, a); p = g - gb
        unew = 1 + W(p, a) / (162 * lam * a * a0)
        if abs(unew - u) < 1e-10:
            break
        u = 0.5 * u + 0.5 * unew
    return u, g / glaw(gb, a0)


def I_of(M, R):
    GM = G * M * Msun
    def f(lr):
        r = np.exp(lr); gb = GM / r ** 2; p = glaw(gb, a0) - gb
        return W(p, a0) * 4 * np.pi * r ** 3
    e = np.log(np.logspace(np.log10(0.05 * kpc), np.log10(R), 40))
    return sum(quad(f, e[i], e[i + 1])[0] for i in range(len(e) - 1))


if __name__ == "__main__":
    den = 162 * lam * a0 ** 2
    print("1/(486 lam) =", 1 / (486 * lam))
    print("Lecture locale autocohérente :")
    for x in [1e-3, 1e-2, 0.1, 0.3, 1, 3, 10]:
        u, r = local_reading(x)
        print(f"  gb/a0={x:g}  a0_loc/a0={u:.3f}  g/g_loi={r:.3f}")
    print("Moyenne sur le domaine :")
    for M, R in [(1e9, 300), (1e10, 350), (6e10, 400), (6e10, 560), (3e11, 450)]:
        print(f"  Mb={M:.0e} R={R} kpc : {I_of(M, R * kpc) / (4 / 3 * np.pi * (R * kpc) ** 3) / den:.3g}")
    print("Lissage de Yukawa double (centre) :")
    for M in [1e9, 1e10, 6e10, 3e11]:
        I = I_of(M, 500 * kpc)
        print(f"  Mb={M:.0e} : " + "  ".join(f"l={l} Mpc {I / (8 * np.pi * (l * Mpc) ** 3) / den:.2g}" for l in [0.5, 1, 3, 10]))
    n = 5e8 / 6e10 / Mpc ** 3; I = I_of(6e10, 500 * kpc)
    print(f"Moyenne sur la tranche : <U>/(rho_c c^2) = {(n * I / (4 * np.pi * G)) / (3 * (6 * a0) ** 2 / (8 * np.pi * G)):.2g}")
    # autres canaux (non stationnaire)
    rho = 1e7 * Msun / kpc ** 3; k = 1 / (10 * kpc)
    print(f"Canal gamma : {8 * np.pi * G * 1e-7 * rho / (alpha * c ** 2 * k ** 2):.2g}")
    print(f"alpha1 (v/c)^2, v=321 et 560 km/s : {4 * alpha * (321e3 / c) ** 2:.2g}, {4 * alpha * (560e3 / c) ** 2:.2g}")
    kap = 0.1 * kpc ** 2; w0 = c / np.sqrt(kap); yr = 3.156e7
    for P in [200e6, 63e6]:
        print(f"Inertie : (Omega/omega0)^2 pour {P/1e6:.0f} Myr = {(2 * np.pi / (P * yr) / w0) ** 2:.2g}")
    print(f"Lambda : zeta max (|G_N/G_cos-1|<0.018) = {1.5 * 0.018:.4f}")
