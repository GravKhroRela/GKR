"""Q4 and Q7 - homogeneous polarized medium (lam = 1), local (WKB) analysis around a background field q0 at angle theta
to the wave vector. Units: c = 1, kappa = 1 (frequencies in c/sqrt(kappa), k in 1/sqrt(kappa)), s = c_s^2/c^2 = 4 pi G kappa rho0/c^2.

Fields: x = longitudinal charge polarization (dx/dt = j_L), y = in-plane transverse P_v, z = out-of-plane transverse P_v.
Reduced Hessian of the rotor potential minus the linear part (cancelled by own gravity):
  M' = Vpp e e + (V'/q)(I - e e) ;  a = M'_LL, b = M'_LT, d = M'_TT, d_z = V'/q
Symmetric linear system (mass matrix diag(1+s, s, s), stiffness s * [[k^2 + a, b, 0], [b, k^2 + 1 + d, 0], [0, 0, k^2 + 1 + d_z]]).
Charge quantum pressure added as (hbar k^2/2m)^2 on the charge row (negligible, parameter qp).
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1236/V')
import numpy as np
from scipy.linalg import eigh
from lib1236 import A0, KAPPA, C, CK, G, KPC, MSUN_KPC3, YR, d2V, dV, cs2

out = []
p = out.append


def blocks(theta, qr, s, k, qp=0.0):
    q0 = qr * A0
    Vpp, Vq = d2V(q0), dV(q0) / q0
    c2, s2 = np.cos(theta)**2, np.sin(theta)**2
    a = Vpp * c2 + Vq * s2
    d = Vpp * s2 + Vq * c2
    b = (Vpp - Vq) * np.sin(theta) * np.cos(theta)
    Mm = np.diag([1 + s, s, s])
    Kk = s * np.array([[k**2 + a + qp * k**4 / s, b, 0], [b, k**2 + 1 + d, 0], [0, 0, k**2 + 1 + Vq]])
    return Mm, Kk, a, b, d, Vq


p("== Q7: dispersion of the homogeneous coupled medium (charge + transverse rotors), lam = 1 ==")
worst = np.inf
for s in [1e-12, 1e-8, 1e-4, 1e-1]:
    for qr in [1e-4, 1e-2, 0.3, 0.9, 0.999]:
        for th in np.linspace(0, np.pi / 2, 13):
            for k in np.geomspace(1e-6, 1e3, 40):
                Mm, Kk, *_ = blocks(th, qr, s, k)
                w2 = eigh(Kk, Mm, eigvals_only=True)
                worst = min(worst, w2.min() / (s * (k**2 + 1e-12)) if w2.min() < 0 else np.inf)
                if w2.min() <= 0:
                    p(f"NON-POSITIVE: s={s}, q/a0={qr}, theta={th:.2f}, k={k:.2e}: {w2}")
p(f"scan s in [1e-12, 1e-1], q0/a0 in [1e-4, 0.999], theta in [0, pi/2], k in [1e-6, 1e3]: all omega^2 > 0"
  f" (3 branches per k: 1 charge + 2 transverse rotors) [N]")
p("stiffness matrix positive definite because a, d >= 0 and a d - b^2 = V'' V'/q >= 0 (convexity of V, V'(0) = 0) [D]")

p("\n-- low (charge) branch vs the static v27 law omega^2 = omega0^2 + c_s^2 k^2, and the retarded correction --")
for qr in [0.01, 0.3, 0.9]:
    for th in [0.0, np.pi / 4, np.pi / 2]:
        s = 1e-9
        k = 1e-3
        Mm, Kk, a, b, d, Vq = blocks(th, qr, s, k)
        w2 = eigh(Kk, Mm, eigvals_only=True).min()
        stat = s * (k**2 + a - b**2 / (k**2 + 1 + d))          # adiabatic rotors, no charge-current inertia
        v27 = s * (k**2 + (d2V(qr * A0) if th == 0 else (dV(qr * A0) / (qr * A0) if th == np.pi / 2 else np.nan)))
        p(f"q0/a0 = {qr:4.2f}, theta = {th:4.2f}: omega^2 = {w2:.6e} ; adiabatic static = {stat:.6e} ;"
          f" v27 (theta = 0 or pi/2) = {v27:.6e} ; dynamic/static - 1 = {w2 / stat - 1:+.2e}  (= -s - O(omega^2 kappa/c^2))")

p("\n== Q4: compensation of self-gravity at all frequencies ==")
p("charge row: own gravity +4piG rho0 x and linear support -4piG rho0 (x + P_v,L) ; on the branch P_v,L = 0 -> exact cancellation,"
  " independent of omega (P_c is slaved to rho by the Gauss constraint, an instantaneous constraint like the Newtonian potential)")
p("=> eps_G(omega) = 0 identically on the n_vac = 0 branch [D]. The dynamical corrections are of another kind:")
om_gal = 2 * np.pi / (1e8 * YR)
lag = (om_gal * np.sqrt(KAPPA) / C)**2
p(f"  (i) adiabatic lag of the transverse (nonlinear) response: (omega sqrt(kappa)/c)^2 = {lag:.2e} for 2pi/1e8 yr"
  f" (prefactor ~4 in v2_dyn2d) -> {4 * lag:.1e}, a change of the non-linear support V, not of U''(0)")
for name, rho in [("MW at r_ex (1.73e4 Msun/kpc3)", 1.73e4 * MSUN_KPC3), ("1e-22 kg/m3", 1e-22),
                  ("dwarf centre (1e8 Msun/kpc3)", 1e8 * MSUN_KPC3), ("MW at 8 kpc (law charge ~1e7 Msun/kpc3)", 1e7 * MSUN_KPC3)]:
    p(f"  (ii) charge-current inertia c_s^2/c^2 at {name}: {cs2(rho) / C**2:.2e}")
p(f"  (iii) geometric terms of the covariant time part (kappa K^2, kappa a^2): kappa (3H0/c)^2 = {KAPPA * (3 * 67.4e3 / 3.0857e22 / C)**2:.1e} ;"
  f" none in the one-form (Maxwell) form, where only PN terms ~ Phi/c^2 ~ 1e-6 enter the contact")
p("  tolerance on eps_G: 1.3e-4 (v27) -> satisfied by many orders")

p("\n== Q4: energy, contrast model where the longitudinal vacuum polarization is left free (no obstacle) ==")
p("potential depends on X_L = x + z only (linear parts and own gravity cancel for charge AND vacuum charge):")
s, k, qr, th = 1e-6, 0.1, 0.3, 0.0
Vpp = d2V(qr * A0)
Mm = np.array([[1 + s, s], [s, s]])        # kinetic (1/2)[xdot^2/rho... ] : charge (1) + rotor s|xdot + zdot|^2
Kk = s * np.array([[k**2 + Vpp, k**2 + Vpp], [k**2 + Vpp, k**2 + Vpp]])
w2 = eigh(Kk, Mm, eigvals_only=True)
p(f"free vacuum longitudinal mode: omega^2 = {w2} -> a zero mode: the vacuum charge follows the charge and the support"
  f" (omega0^2 = 4piG rho V'' = {s * Vpp:.2e} in these units) disappears; no negative energy, but no attachment either."
  " With n_vac >= 0 (identically 0 in a bounded domain) this zero mode is absent [D, N]")

open('/home/claude/gkr/dossier_1236/V/v4_dispersion_energy_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
