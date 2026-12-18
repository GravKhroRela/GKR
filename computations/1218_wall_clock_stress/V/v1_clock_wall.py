"""1218 / V - Q1. The clock as a real field across the wall (quasi-static, spherical).

Units: K0 = 1, (P/2) lam_kh = 1  ->  Pi0 = 1.  Unknown: dK(r) on a radial grid (any dK profile is realised
by a tilt xi'(r) = -(1/r^2) int_0^r dK r'^2 dr', so dK is a free field; the tilt itself costs nothing
statically: a_i = d_i Phi - d_i xi_dot, beta = 0, and the GR part K_ij K^ij - K^2 is a boundary term).
Energy  E = sum dV [ (1+dK)^2 + lam (W[1+dK])^2 ] - const,  optionally with the constraint  sum dV dK = 0
inside r <= R_f (clock tilt flux confined: global compression), or free (flux to infinity).
Checks:
 (a) K_bar(r) vs local law K0/(1+lam)  -> relaxation length
 (b) E_clock vs int Pi(lam) dV                -> Pi(lam) of 1216 IS the resolved clock energy
 (c) force on the wall: dE/dR_h (finite differences, re-optimised) vs int (W K)^2 |lam'| dV = (1+a)^2 Pi(lam_c) 4 pi R^2
 (d) constrained case: a = A/K0 measured vs predicted; sign of the extra force
"""
import numpy as np
from lib1218 import radial_gauss_matrix


def lam_prof(r, Rh, w):
    return 0.5 * (1 - np.tanh((r - Rh) / w))        # lam: 1 inside -> 0 outside


def solve(r, dr, lam, W, constrained):
    dV = 4 * np.pi * r**2 * dr
    D = np.diag(dV)
    M = D + W.T @ (D * lam[:, None]) @ W            # Hessian/2
    b = -W.T @ (dV * lam * (W @ np.ones_like(r)))   # -grad/2 at dK = 0 (K0 = 1)
    if constrained:
        n = len(r)
        Aug = np.zeros((n + 1, n + 1)); Aug[:n, :n] = M; Aug[:n, n] = -dV; Aug[n, :n] = dV
        sol = np.linalg.solve(Aug, np.concatenate([b, [0.0]]))
        dK, mu = sol[:n], sol[n]
    else:
        dK = np.linalg.solve(M, b); mu = 0.0
    K = 1 + dK
    Kb = W @ K
    E = np.sum(dV * (dK**2 + lam * Kb**2))          # (K0+dK)^2 - K0^2 = dK^2 + 2 dK : linear part = 0 (constrained) / boundary flux
    E_full_sq = np.sum(dV * ((1 + dK)**2 - 1 + lam * Kb**2))
    return dK, Kb, E, E_full_sq, mu, dV


def run(Rh, w, ell, Rf, constrained, n=900):
    r = np.linspace(Rf / n / 2, Rf, n); dr = np.full(n, Rf / n)
    W = radial_gauss_matrix(r, dr, ell)
    lam = lam_prof(r, Rh, w)
    dK, Kb, E, Efs, mu, dV = solve(r, dr, lam, W, constrained)
    return r, lam, dK, Kb, E, Efs, mu, dV, W


if __name__ == "__main__":
    print("Units: K0 = 1, (P/2)lam_kh = 1 => Pi0 = 1. Wall lam = (1 - tanh((r-Rh)/w))/2.\n")
    print("(a,b) relaxation and energy, flux free (isolated domain):")
    print("   Rh     w    ell |  max|Kb - 1/(1+lam)| (all r)  (|r-Rh|>3w+4ell) | E_clock / int Pi(lam) dV  | 10-90% width of Kb vs of lam")
    for (Rh, w, ell) in [(300, 100, 2), (300, 30, 2), (300, 5, 2), (300, 1.0, 5), (300, 1.0, 15), (300, 0.3, 30)]:
        r, lam, dK, Kb, E, Efs, mu, dV, W = run(Rh, w, ell, 1500, False)
        loc = 1 / (1 + lam)
        far = np.abs(r - Rh) > 3 * w + 4 * ell
        Pint = np.sum(dV * lam / (1 + lam))
        def width(y):
            y = (y - y.min()) / (y.max() - y.min())
            if y[0] > y[-1]: y = 1 - y
            return np.interp(0.9, y, r) - np.interp(0.1, y, r)
        print(f" {Rh:5.0f} {w:5.1f} {ell:5.1f} |  {np.max(np.abs(Kb-loc)):.2e}            {np.max(np.abs(Kb-loc)[far]):.2e}       |"
              f"   {E/Pint:.6f}               |  {abs(width(Kb)):6.2f}  {abs(width(lam)):6.2f}")
    print("  -> K_bar follows the local law K0/(1+lam); departures only within ~ell of a lam gradient; no other length.\n")

    print("(c,d) force on the wall: dE/dRh / (4 pi Rh^2)  vs  local  int (W K)^2 |lam'| dV / (4 pi Rh^2)  vs  (1+a)^2 Pi(1)")
    print("  constraint     Rh     w    Rf  | a=A/K0 meas  pred   | dE/dR/4piR^2  local-force  (1+a)^2 int Pi'|lam'|dV/S | sign")
    for (Rh, w, Rf, con) in [(300, 10, 1500, False), (300, 60, 1500, False), (300, 10, 1500, True), (300, 10, 700, True), (300, 60, 600, True), (300, 10, 400, True)]:
        ell = 2.0
        out = []
        for d in (-0.5, 0.5):
            r, lam, dK, Kb, E, Efs, mu, dV, W = run(Rh + d, w, ell, Rf, con)
            out.append(E)
        dEdR = (out[1] - out[0]) / 1.0
        r, lam, dK, Kb, E, Efs, mu, dV, W = run(Rh, w, ell, Rf, con)
        lamp = np.gradient(lam, r)
        local = np.sum(dV * Kb**2 * np.abs(lamp))           # envelope theorem: dE/dlam(x) = (W K)^2 (x)
        # predicted multiplier (ell -> 0): sum dV (A - lam)/(1+lam) = 0
        apred = np.sum(dV * lam / (1 + lam)) / np.sum(dV / (1 + lam)) if con else 0.0
        a = (dK[-1]) if con else 0.0
        S = 4 * np.pi * Rh**2
        geo = (1 + apred)**2 * np.sum(dV / (1 + lam)**2 * np.abs(lamp))
        print(f"   {str(con):9s}  {Rh:5.0f} {w:5.0f} {Rf:5.0f} |  {a:.5f}  {apred:.5f}  |   {dEdR/S:.5f}     {local/S:.5f}     {geo/S:.5f}  | "
              f"{'inward (F up)' if dEdR > 0 else 'outward'}")
    print("  (for a broad wall the force per area at Rh is spread; the integrated identity uses int (W K)^2 |lam'| dr = (1+a)^2 Pi(lam_c).)")
    print("  -> dE/dRh > 0: the clock always resists growth of the polarisable volume; global compression (a > 0)")
    print("     raises K inside to (K0 + A)/2 and pushes the wall INWARD.")

    # (e) radial profile of the clock tilt for a broad wall (aether peculiar flow)
    print("\n(e) tilt (aether peculiar flow) n_r(r) = (1/r^2) int dK r^2 dr, flux free, Rh=300, w=60, ell=2:")
    r, lam, dK, Kb, E, Efs, mu, dV, W = run(300, 60, 2.0, 1500, False)
    nr = np.cumsum(dK * r**2 * (r[1] - r[0])) / r**2
    for x in [50, 150, 300, 450, 800, 1400]:
        i = np.argmin(np.abs(r - x))
        print(f"   r = {x:5.0f}: dK = {dK[i]:+.4f},  n_r = {nr[i]:+.3f}  (units K0 * length; inside law -r/6 = {-x/6:+.2f}; outside ~ r^-2)")
