"""Q1 - Andreev analogue at the GKR wall.
(A) planar control-volume identity with a conversion vertex attached to the wall:
    push on the wall (outward) = Pi(inside face) - Pi(outside face), Pi = momentum flux (rho v_x^2 + p)
    and the inequality  push + j v0 <= sqrt(2) H_in / sig*   (H_in: energy flux deposited inside as motion)
(B) 'gap' of the GKR domain: hbar*omega_0 (collective gap of the charge) vs m sig*^2 ; BTK Andreev probability E >> Delta
(C) Andreev 'hole' = ejected charge: mass to eject per unit mass entering cold (escape to infinity, NFW)
(D) force on the wall when the charge enters cold (absorbed fall + ejecta recoil), Milky Way, vs deficit
(E) carriers at c (state-field waves, clock): push <= H/c
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1239/V")
import numpy as np
from lib1239 import (G, A0, PI0, SIGS, C_KMS, NFW, MW, REX, N_MW, q_law, d2V, Mdot_F10, v_infall, dv_step, GYR,
                     HBAR, EV, C_SI, phi_nfw, FB, FOURPIG)

print("=== (A) planar identity with a conversion vertex in the wall ===")
s2 = SIGS**2
def run(v0, kA, w_e, massive=True, w=20.0, L=400.0, n=400001):
    x = np.linspace(L, -L, n)                       # stream goes from +L (outside) to -L (inside)
    lam = 0.5 * (1 - np.tanh(x / w))
    lamp = np.abs(np.gradient(lam, x))
    v = np.sqrt(v0**2 + 2 * s2 * lam)
    J = np.exp(-kA * lam)                           # mass flux of unconverted stream, J0 = 1 ; dJ/ds = -kA |lam'| J
    k = kA * lamp
    rho = J / v
    eps = 0.5 * v0**2 + s2                          # energy released per converted mass (enters condensate at rest, level -sig*^2)
    pe = 2 * eps / w_e if massive else eps / w_e    # outward momentum carried per converted mass by the ejecta
    dx = np.abs(np.gradient(x))
    F_pot = np.sum(rho * s2 * lamp * dx)            # latent-heat reaction, outward
    F_vtx = -np.sum(k * J * v * dx)                 # converted quanta stopped: their inward momentum given to the wall
    F_rec = -np.sum(k * J * pe * dx)                # recoil of the outward ejecta
    F = F_pot + F_vtx + F_rec
    A = 1 - J[-1]
    Pi_out = 1.0 * v0 + A * pe                      # incoming stream + outgoing ejecta (both rho v_x^2 > 0)
    Pi_in = J[-1] * v[-1]
    H_in = J[-1] * 0.5 * v[-1]**2                   # kinetic energy flux left in the charge inside (above rest)
    return F, Pi_in - Pi_out, A, H_in, Pi_in

print(" v0   kA   carrier      A(cold)  F(wall)   Pi_in-Pi_out  rel.err   push+j v0   sqrt2*H_in/sig*")
for v0 in (120.0, 200.0):
    for kA in (0.0, 0.5, 2.0, 8.0):
        for w_e, massive, lab in ((300.0, True, "charge@300"), (C_KMS, False, "light-like")):
            F, dPi, A, H, Pin = run(v0, kA, w_e, massive)
            print(f" {v0:4.0f} {kA:4.1f}  {lab:11s}  {A:6.3f}  {F:9.2f}  {dPi:9.2f}  {abs(F-dPi)/abs(dPi):.1e}"
                  f"  {F+v0:9.2f}  {np.sqrt(2)*H/SIGS:9.2f}")
print(" (units: j0 = 1 Msun/kpc^2/(kpc/(km/s)), forces in j0 km/s ; push>0 = outward)")
print(" check: flame limit kA=0 gives F = j(v_in - v0) =", f"{dv_step(200.0):.2f}", "for v0=200")

print("\n=== (B) the 'gap' of a GKR domain ===")
r = 180.0
q = q_law(MW.gb(r))
rho_law = 1.73e4                                     # Msun/kpc^3 at r_ex (1234)
om0_par = np.sqrt(FOURPIG * rho_law * d2V(q))        # km/s/kpc
om0_SI = om0_par * 1e3 / 3.0857e19
E_gap_eV = HBAR * om0_SI / EV
print(f" r = {r} kpc: q = {q:.1f} (km/s)^2/kpc, V''(q) = {d2V(q):.3f}, omega_0 = {om0_par:.3e} km/s/kpc = {om0_SI:.2e} 1/s")
print(f" hbar omega_0 = {E_gap_eV:.2e} eV")
for m in (6e-3, 1e-2, 0.3, 1.8):
    Estep = m * (SIGS / (C_SI / 1e3))**2
    ratio = E_gap_eV / Estep
    A_btk = (ratio / (1 + np.sqrt(1 - ratio**2)))**2      # Z = 0, E > Delta : A = Delta^2/(E+sqrt(E^2-Delta^2))^2
    print(f" m c^2 = {m:7.3f} eV : m sig*^2 = {Estep:.2e} eV ; Delta/E = {ratio:.1e} ; BTK Andreev probability (Z=0) = {A_btk:.1e}")

print("\n=== (C) Andreev 'hole' = charge sent back out: mass to eject per unit mass entering cold ===")
H = NFW(1.2e12)
for R in (220.0, 300.0, 400.0, 550.0):
    v0 = float(v_infall(H, R))
    vesc = float(np.sqrt(-2 * phi_nfw(H, R)))
    for rta in (1000.0, 2000.0):
        v0b = float(v_infall(H, R, r_ta=rta))
        ratio = (v0b**2 + 2 * s2) / (vesc**2 - v0b**2)
        print(f" R={R:5.0f}  r_ta={rta:6.0f}: v0={v0b:6.1f}  v_esc={vesc:6.1f}  m_eject/m_cold >= {ratio:5.2f}"
              f"  -> kept fraction <= {1/(1+ratio):.3f}")
print(" (partner reflected at the wall leaves with v_e >= v_esc ; energy: m_c (v0^2/2 + sig*^2) = m_e (v_e^2 - v0^2)/2)")

print("\n=== (D) force on the wall when the accreted charge enters cold (MW, Fakhouri 2010) ===")
deficit = {220: 6.25, 300: 3.99, 400: 2.19, 550: 1.32}
print(" R    Mdot_c(1e10/Gyr)  flame push (PI0)  cold entry, absorbed fall (PI0)  + ejecta recoil (PI0)   deficit F (PI0)")
for R, F in deficit.items():
    v0 = float(v_infall(H, R)); vesc = float(np.sqrt(-2 * phi_nfw(H, R)))
    out = []
    for kind in ("median", "mean"):
        Mc = (1 - FB) * Mdot_F10(1.2e12, kind)
        j = Mc / GYR / (4 * np.pi * R**2)
        flame = j * dv_step(v0) / PI0
        absorbed = -j * v0 / PI0
        ratio = (v0**2 + 2 * s2) / (vesc**2 - v0**2)
        jm_c = j / (1 + ratio); jm_e = j - jm_c
        recoil = -(j * v0 + jm_e * vesc) / PI0           # incoming momentum absorbed + ejecta leaving at >= v_esc
        out.append((Mc / 1e10, flame, absorbed, recoil))
    print(f" {R:3d}   {out[0][0]:4.2f}-{out[1][0]:4.2f}        {out[0][1]:5.3f}-{out[1][1]:5.3f}"
          f"            {out[0][2]:6.3f} / {out[1][2]:6.3f}             {out[0][3]:6.3f} / {out[1][3]:6.3f}        {F:5.2f}")

print("\n=== (E) energy handed to carriers moving at c (state-field waves, clock fronts) ===")
for R in (300.0, 550.0):
    v0 = float(v_infall(H, R))
    Mc = (1 - FB) * Mdot_F10(1.2e12, "mean")
    j = Mc / GYR / (4 * np.pi * R**2)
    Hflux = j * (0.5 * v0**2 + s2)
    print(f" R={R:.0f}: whole energy flux to inward c-carriers -> push <= H/c = {Hflux/C_KMS/PI0:.2e} PI0"
          f" (flame: {j*dv_step(v0)/PI0:.3f} PI0) ; absorbed fall still -{j*v0/PI0:.3f} PI0")
