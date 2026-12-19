"""Q5, Q6 - numbers for the coupling to the charge current and for the wall.
(1) extra inertia of the polarized charge, c_s^2/c^2 = 4 pi G kappa lam^3 rho / c^2, and the equivalence-principle defect of a
    Milky-Way law charge translated as a whole: eta = M_rot/M_c, M_rot = (4 pi G kappa/3c^2) int_{r<r_ex} |grad P_c|^2 dV.
(2) rotor gap vs galactic frequencies; no Cherenkov emission of rotor waves (phase velocity > c).
(3) wall: (a) Hodge (one-form) minus Bochner (v27) cohesion, energy density at the wall vs Pi0; (b) full cohesion at the wall;
    (c) rotor momentum density of a moving wall vs the charge momentum.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1236/V')
import numpy as np
from scipy.integrate import simpson
import lib1230 as W
from lib1236 import KAPPA, CK, C, FOURPIG, G, KPC, MSUN, MSUN_KPC3, YR, GYR, PI0, cs2, rotor_gap

out = []
p = out.append
conv = 1e6 / W.KPC_M

p("== (1) charge-current inertia and equivalence principle ==")
r = np.geomspace(0.05, W.REX, 6000)                       # kpc
gb = W.MW.gb(r)
q = np.array([W.q_law(g) for g in gb]) * conv            # m/s^2, law charge field (phantom field)
rm = r * KPC
P = q / FOURPIG                                           # kg/m^2
Mc = rm**2 * q / G                                        # kg
rho = np.gradient(Mc, rm) / (4 * np.pi * rm**2)
dP = np.gradient(P, rm)
grad2 = dP**2 + 2 * P**2 / rm**2
Mrot = CK / (3 * C**2) * simpson(grad2 * 4 * np.pi * rm**2, x=rm)
Mtot = Mc[-1]
p(f"MW law charge inside r_ex = {W.REX:.0f} kpc: M_c = {Mtot / MSUN:.2e} Msun ; M_rot = {Mrot / MSUN:.2e} Msun ;"
  f" eta = M_rot/M_c = {Mrot / Mtot:.2e}  (inertial > gravitational, translation of the whole cloud)")
for rr in [1.0, 8.0, 50.0, 180.0]:
    i = np.argmin(abs(r - rr))
    p(f"  r = {rr:5.0f} kpc: rho = {rho[i] / MSUN_KPC3:.2e} Msun/kpc^3, c_s = {np.sqrt(cs2(rho[i])) / 1e3:6.2f} km/s,"
      f" c_s^2/c^2 = {cs2(rho[i]) / C**2:.1e}")
p("only longitudinal (compressive) currents j_L = dP_c/dt carry it; incompressible flows, dust charge of satellites"
  " (lam_s = 0) and stars carry none [D]")

p("\n== (2) rotor gap and galactic frequencies ==")
wr = rotor_gap()
p(f"gap omega_r = c/sqrt(kappa) = {wr:.2e} s^-1 (period {2 * np.pi / wr / YR:.0f} yr)")
for name, per in [("bar pattern (~2pi/(40 km/s/kpc))", 2 * np.pi / (40e3 / KPC)), ("satellite orbit 1 Gyr", GYR),
                  ("10^8 yr", 1e8 * YR)]:
    w = 2 * np.pi / per
    p(f"  {name:34s}: omega/omega_r = {w / wr:.1e}, forced rotor response ~ (omega/omega_r)^2 = {(w / wr)**2:.1e}")
p("rotor waves: omega^2 = c^2 k^2 + omega_r^2 (>= ...), phase velocity > c: a perturber with v < c cannot emit them"
  " (Cherenkov condition v > v_phase never met) -> no new friction channel [D]")

p("\n== (3) wall ==")
walls = [(170.0, 20.0, "mince a r_ex"), (180.0, 100.0, "~230 kpc"), (200.0, 600.0, "large ~500 kpc")]
for r0, w, name in walls:
    rr = np.linspace(max(r0 - 30, 1.0), r0 + w + 30, 20000)
    lam, u, up, upp = W.step_fields(rr, r0, w)
    lamu = 0.5 * np.pi * np.sin(np.pi * u)
    qeq, Meq = W.charge_equilibrium(rr, lam, lamu * up)
    M = np.minimum(Meq, W.N_MW)
    qq = W.G * M / rr**2 * conv
    rs = rr * KPC
    X = lam * qq / FOURPIG
    Xp = np.gradient(X, rs)
    boch = lam * (Xp**2 + 2 * X**2 / rs**2)
    hodge = lam * (Xp + 2 * X / rs)**2
    de = 0.5 * CK * (hodge - boch)
    mid = (lam > 1e-3) & (lam < 1 - 1e-3)
    lamr = np.gradient(lam, rs)
    wall_term = -2 * lamr * X**2 / rs          # Hodge - Bochner = wall term + total derivative (spherical, P_v = 0)
    I1 = simpson((hodge - boch) * 4 * np.pi * rs**2, x=rs); I2 = simpson(wall_term * 4 * np.pi * rs**2, x=rs)
    Bd = 4 * np.pi * (2 * rs[-1] * lam[-1] * X[-1]**2 - 2 * rs[0] * lam[0] * X[0]**2)
    p(f"wall {name:14s}: int(Hodge - Bochner) dV = {I1:.5e} ; wall term int(-2 lam' X^2/r) dV + boundary 4pi[2 r lam X^2] = {I2 + Bd:.5e}")
    p(f"wall {name:14s}: max |Hodge - Bochner| energy density in the wall = {np.abs(de[mid]).max() / PI0:.1e} Pi0 ;"
      f" full cohesion 0.5 C lam |dX|^2 max = {(0.5 * CK * boch[mid]).max() / PI0:.1e} Pi0 (deficit 1.6-76 Pi0)")
    # moving wall at speed V_w: rotor momentum density (C lam/c^2) V_w |dX/dr|^2 ; u-field momentum (K_u/c^2) V_w u'^2 ;
    # charge momentum rho V_w with rho = law density at r_ex (1.7e4 Msun/kpc^3)
    j = np.argmax(np.where(mid, boch, 0))
    up_si = up / KPC
    rho_ref = 1.71e4 * MSUN_KPC3
    p(f"    moving wall (peak of cohesion, r = {rr[j]:.0f} kpc): rotor/u-field momentum = {CK * boch[j] / (4e29 * up_si[j]**2):.1e} ;"
      f" rotor momentum/(rho_ref V_w) = {CK * boch[j] / (rho_ref * C**2):.1e}")

open('/home/claude/gkr/dossier_1236/V/v5_current_wall_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
