"""1226 V - controls for a posed odd phonon of uniform pair coupling j (Pi0 units).
Selection thresholds (q = 0, relaxed clock Pi = Pi0 lam/(1+lam)), background continuity,
dwarf sorting, interior law (lam = 1 stability near r_ex), pairing window in an infalling NFW tail."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
import lib1226 as L

P = L.PI0; Sbar = L.SIGS**2 * L.RHOBAR
print("== thresholds (density in units of the mean charge density), E = Pi(lam) - S lam - (j/2) lam(1-lam)")
for j in [0.0, 0.25, 0.5, 1.0, 1.92]:
    Sb, Sc, Sr = (1 - j / 2), 0.5, (0.25 + j / 2)
    conv = lambda S: S * P / Sbar
    note = "" if Sr < Sc else "  <- return above coexistence: lam=1 unstable at coexistence, intermediate (paired) state"
    print(f"j={j:4.2f}: birth {conv(Sb):6.2f}, coexistence {conv(Sc):6.2f}, return {conv(Sr):6.2f}; ratios 1 : {Sc/Sb:.3f} : {Sr/Sb:.3f}{note}")
print("background continuity needs E''(lam) >= 0 on [0,1]: min_lam [-2 Pi0/(1+lam)^3] + j >= 0  <=>  j >= 2 Pi0 (> bound 1.92 Pi0)")
# intermediate paired minimum example at coexistence density for j = 1
for j in [0.5, 1.0, 1.92]:
    E = lambda l: (P * l / (1 + l) - 0.5 * P * l - 0.5 * j * P * l * (1 - l)) / P
    res = minimize_scalar(E, bounds=(0, 1), method='bounded')
    print(f"  at coexistence density, j={j}: global min lam* = {res.x:.3f}, E = {res.fun:+.4f} Pi0 (E(0)=0, E(1)={E(1.0):+.4f})")

print("\n== dwarfs: uniform -(j/2)A^2 vs latent heat sig*^2 rho of an isothermal halo rho = V^2/(4 pi G r^2)")
for V in [10.0, 15.0, 20.0]:
    for R in [0.5, 1.0, 3.0]:
        S = L.SIGS**2 * V**2 / (L.FOURPIG * R**2)
        print(f"V={V:4.0f} km/s, r={R:3.1f} kpc: sig*^2 rho = {S/P:9.1f} Pi0 ; (j/2)/(sig*^2 rho) for j=1.92 Pi0: {0.96*P/S:.1e}")

print("\n== interior law: E'(1) = Pi0/4 - sig*^2 rho + V(q)/4piG + j/2 must stay < 0 (MW, inside r_ex)")
for r in [60, 100, 140, 170]:
    q = L.q_mw(r)[0]; rho = L.rho_mw(r)[0]
    Ep1 = (P / 4 - L.SIGS**2 * rho + L.V(q) / L.FOURPIG) / P
    print(f"r={r:4d} kpc: E'(1) at j=0 = {Ep1:+9.2f} Pi0  -> lam=1 survives any j < {-2*Ep1:.1f} Pi0")

print("\n== infalling (unlabelled) NFW tail beyond the wall, M200 = 1.2e12, c = 10: where can the pole lam=0 pair?")
M200, cc = 1.2e12, 10.0
r200 = (3 * M200 / (4 * np.pi * 200 * L.RHOCRIT))**(1 / 3); rs = r200 / cc
mfun = np.log(1 + cc) - cc / (1 + cc); rhos = M200 / (4 * np.pi * rs**3 * mfun)
print(f"r200 = {r200:.0f} kpc")
for r in [300, 400, 500, 600, 800]:
    x = r / rs; rho = rhos / (x * (1 + x)**2)
    q = L.q_mw(r)[0]
    U0 = P - L.SIGS**2 * rho + (L.U1(q) + q**2 / 2) / L.FOURPIG
    print(f"r={r:4d}: sig*^2 rho = {L.SIGS**2*rho/P:5.2f} Pi0, U0+q^2/8piG = {U0/P:+6.3f} Pi0 -> Cooper needs j > {2*U0/P:5.2f} Pi0 (bound 1.92)")

print("\n== Goldstone of the azimuth (if posed): stiffness 4 K_u A^2/pi^2 <= K_u/pi^2, only where 0 < lam < 1 (walls)")
print(f"K_u/pi^2 = {L.KU/np.pi**2:.3e} Msun (km/s)^2/kpc ; speed c (L_u Lorentzian); no coupling to metric or baryons")
