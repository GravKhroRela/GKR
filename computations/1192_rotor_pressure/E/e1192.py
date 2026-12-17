"""Dossier 1192, E: hydrostatic charge at the rotor temperature Theta = p^2 / (2 |dp/dr|).

Reduced units: G M_b = 1, a0 = 1, length r_b = sqrt(G M_b / a0) (8.596 kpc for M_b = 6e10 Msun).
Law: V'(p) = 2 p [(1 - p)^(-1/2) - 1] = b, total field of the law g_law = b + p.
Charge: d(rho Theta)/dr = -rho g, g = b + m_c / r^2, dm_c/dr = r^2 rho (4 pi G absorbed in rho).
The central normalisation mu0 (and start radius r0) is free; we report the best case over a grid.
Run in the shared compute kernel (session 17 Dec 2026): results quoted in ANALYTIQUE.md section 3.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

RB_KPC = 8.596


def vprime(p):
    return 2 * p * (1 / np.sqrt(1 - p) - 1)


def p_of_b(b):
    return brentq(lambda p: vprime(p) - b, 0, 1 - 1e-16, xtol=1e-18) if b > 0 else 0.0


def make(bfun):
    rr = np.logspace(-3, 3, 6001)
    pp = np.array([p_of_b(bfun(r)) for r in rr])
    dp = np.gradient(pp, rr)
    theta = pp ** 2 / (2 * np.abs(dp))
    return rr, pp, theta


def solve(bfun, mu0, rr, theta, r0=1e-2):
    dtheta = np.gradient(theta, rr)

    def rhs(r, y):
        mu, m = y
        t = np.interp(r, rr, theta)
        dt = np.interp(r, rr, dtheta)
        g = bfun(r) + m / r ** 2
        return [-mu * (dt + g) / t, r * r * mu]

    return solve_ivp(rhs, [r0, rr[-1]], [mu0, 0.0], rtol=1e-9, atol=1e-14,
                     dense_output=True, method="LSODA")


def point(r):
    return 1 / r ** 2


A_PLUMMER = 3 / RB_KPC


def plummer(r):
    return r / (r * r + A_PLUMMER ** 2) ** 1.5


if __name__ == "__main__":
    radii_kpc = np.array([1, 2, 5, 10, 20, 50, 100, 200, 300, 500.])
    r = radii_kpc / RB_KPC
    for name, bf in (("point mass", point), ("Plummer 3 kpc", plummer)):
        rr, pp, theta = make(bf)
        print(name, "Theta/(Vf^2/2) at 300 kpc:", np.interp(300 / RB_KPC, rr, theta) / 0.5)
        bvals = np.array([bf(x) for x in r])
        vlaw = np.sqrt(r * (bvals + np.interp(r, rr, pp)))
        best = None
        for r0 in (1e-2, 1e-1, 1.0):
            for mu0 in np.logspace(-9, 5, 113):
                s = solve(bf, mu0, rr, theta, r0=r0)
                if not s.success:
                    continue
                m = s.sol(r)[1]
                m[r < r0] = 0
                v = np.sqrt(r * (bvals + m / r ** 2))
                dev = np.max(np.abs(v / vlaw - 1))
                if best is None or dev < best[0]:
                    best = (dev, mu0, r0, v / vlaw)
        print("  best mu0=%.3g r0=%.2g max deviation = %.1f %%" % (best[1], best[2], 100 * best[0]))
        print("  V/Vlaw:", dict(zip(radii_kpc.astype(int), np.round(best[3], 3))))
