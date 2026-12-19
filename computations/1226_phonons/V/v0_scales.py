"""1226 V - scales: pair repulsion q^2/8piG vs background bound, charge phonon (omega0, c_s),
link phonon (posed inertia J_b), retardation windows. Analytic formulas, numbers only."""
import numpy as np
from scipy.optimize import brentq
import lib1226 as L

P = L.PI0
print("== constants")
print(f"Pi0 = {P:.4e} Msun(km/s)^2/kpc^3, ell = sqrt(K_u/Pi0) = {L.ELL:.1f} kpc, V_inf = {L.VINF:.2f} km/s")
print(f"sigma*^2/(2 pi^2 V_inf^2) = {L.SIGS**2/(2*np.pi**2*L.VINF**2):.2f}  ;  sigma*^4/(4 pi G K_u) = {L.SIGS**4/(L.FOURPIG*L.KU):.2f}")
Ubg = P - L.SIGS**2 * L.RHOBAR
print(f"background longitudinal field U_bg(0) = Pi0 - sig*^2 rhobar = {Ubg/P:.4f} Pi0 ; Cooper bound j < 2U_bg = {2*Ubg/P:.3f} Pi0")
print(f"M_c(r_ex) = {L.MC_EX:.3e} Msun")

print("\n== pair repulsion q^2/8piG of the MW labelled charge (Pi0 units)")
for r in [30, 100, 180, 230, 300, 400, 500, 600, 800]:
    q = L.q_mw(r)[0]
    print(f"r = {r:4d} kpc  q/a0 = {q/L.A0:.4f}  q^2/8piG = {q**2/(2*L.FOURPIG)/P:8.3f} Pi0   U1/4piG = {L.U1(q)/L.FOURPIG/P:8.3f} Pi0")
print("radius beyond which the pair channel can turn attractive, q^2/4piG < j  (MW):")
for j in [0.25, 0.5, 1.0, 1.92]:
    f = lambda r: L.q_mw(r)[0]**2 / L.FOURPIG - j * P
    print(f"  j = {j:4.2f} Pi0 -> r > {brentq(f, 100, 5000):.0f} kpc")
print("radius beyond which the pole lam=0 can pair (Cooper): j/2 > Pi0 - sig*^2 rho + (U1+q^2/2)/4piG, rho ~ 0 beyond r_ex:")
for j in [1.0, 1.92]:
    f = lambda r: (P + (L.U1(L.q_mw(r)[0]) + L.q_mw(r)[0]**2 / 2) / L.FOURPIG) - j * P / 2
    try:
        print(f"  j = {j} Pi0 -> {brentq(f, 100, 1e5):.0f} kpc")
    except ValueError:
        print(f"  j = {j} Pi0 -> never (Pi0 alone exceeds j/2 = {j/2})")

print("\n== charge phonon Ph1: omega^2 = omega0^2 + c_s^2 k^2, omega0^2 = 4piG rho V''(q), c_s^2 = 4piG kappa rho")
H0k = L.H0 / 1000.0
print(f"H0 = {H0k:.4f} km/s/kpc")
for r in [10, 30, 60, 100, 140, 180]:
    q = L.q_mw(r)[0]; rho = L.rho_mw(r)[0]
    w0 = np.sqrt(L.FOURPIG * rho * L.d2V(q)); wpar = np.sqrt(2 * L.G * L.MB / r**3)
    cs = np.sqrt(L.FOURPIG * L.KAPPA * rho); lc = np.sqrt(L.KAPPA / L.d2V(q))
    lamph = L.SIGS**2 / (2 * L.VINF**2 * L.d2V(q)) * 0.25
    print(f"r={r:4d} rho={rho:9.3e} q/a0={q/L.A0:.4f} V''={L.d2V(q):.4f} omega0={w0:.4f} (sqrt(2GMb/r^3)={wpar:.4f}) km/s/kpc,"
          f" 1/omega0={L.GYR_PER_KMSKPC/w0:5.2f} Gyr, omega0/H0={w0/H0k:5.2f}, c_s={cs*1e3:.3f} m/s, c_s/omega0={lc:.3f} kpc, lam_ph(1/2)={lamph:7.1f}")
print("retardation: the charge phonon follows a wall of width w moving at v only if v < omega0 w")
w0ex = np.sqrt(L.FOURPIG * L.rho_mw(170)[0] * L.d2V(L.q_mw(170)[0]))
for w in [50, 100, 300, 600]:
    print(f"  w = {w} kpc: v* = omega0(170 kpc) w = {w0ex*w:6.1f} km/s")

print("\n== link phonon Ph2 (posed inertia J_b, same deformation as cohesion):")
print("   L = 4piG[(J_b/2c^2)|dX/dt|^2 - (kappa lam/2)|DX|^2] - U_u(X): omega_X^2 = c^2(U1'' + kappa lam k^2)/J_b")
for Jb in [L.KAPPA, 1.0, 100.0, L.ELL**2]:
    wX = L.C_KMS / np.sqrt(Jb); cph = L.C_KMS * np.sqrt(L.KAPPA / Jb)
    print(f"  J_b = {Jb:10.3g} kpc^2: omega_X = {wX:10.3e} km/s/kpc (1/omega_X = {L.GYR_PER_KMSKPC/wX*1e9:10.3e} yr), c_ph = {cph:9.3e} km/s, static range sqrt(kappa/U1'') <= {np.sqrt(L.KAPPA):.3f} kpc")
print(f"  state-field mode: c/ell = {L.C_KMS/L.ELL:.1f} km/s/kpc ; causality J_b >= kappa (article) <=> c_ph <= c")
lP = 1.616255e-35; c = 2.99792458e8
for kl in [1.0]:
    d = np.sqrt(np.pi / kl) * lP
    print(f"  microscopic lattice: kappa_l d^2 = pi l_P^2, kappa_l = {kl}: d = {d:.3e} m, Debye omega_D ~ c sqrt(kappa_l)/d = {c*np.sqrt(kl)/d:.3e} s^-1")
