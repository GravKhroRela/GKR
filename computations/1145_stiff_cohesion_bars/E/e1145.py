#!/usr/bin/env python3
"""1145 E -- stiff cohesion ("springs between rotors") and bar braking.
Shifted-resonance rule: omega_eff^2 = omega0^2 + c_s^2 k^2, c_s^2 = 4 pi G rho kappa_eff,
k^2 = 6/r^2 (round, l=2), k = 2/R (layer, in-plane, c_s from midplane charge density).
Cold torque of 1115 V evaluated at the shifted resonance(s)."""
import sys, pickle, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1115/V")
from lib1115 import G, A0, GYR, Vp, Vpp, torque_round, torque_sheet, bar_inertia

pr = pickle.load(open("/home/claude/gkr/dossier_1115/V/mw_profiles.pkl", "rb"))
OMP, RCR, VC = 35.5, 6.6, 229.0
out = []
def P(s): print(s); out.append(s)

def kappa_eff(q, form, k):
    if form == "A": return k * np.ones_like(q)
    return k * (1 + Vpp(q)) ** 2

def freqs(p, form, kap, use="round"):
    r, q = p["r"], p["q"]
    rho = p["rho_round"] if use == "round" else p["rho_sph"]
    ke = kappa_eff(q, form, kap)
    cs2 = 4 * np.pi * G * rho * ke
    wpar = np.sqrt(4 * np.pi * G * rho * Vpp(q) + cs2 * 6 / r ** 2)
    wper = np.sqrt(4 * np.pi * G * rho * Vp(q) / q + cs2 * 6 / r ** 2)
    Sig = np.maximum(p["Sigma_layer"], 0); kk = 2 / r
    cL2 = 4 * np.pi * G * p["rho_c_mid"] * ke
    spar = np.sqrt(2 * np.pi * G * Sig * kk * Vpp(q) + cL2 * kk ** 2)
    sper = np.sqrt(2 * np.pi * G * Sig * kk * Vp(q) / q + cL2 * kk ** 2)
    return wpar, wper, spar, sper, np.sqrt(cs2), np.sqrt(cL2), ke

def torques(p, form, kap, Aamp=0.02, use="round", Om=OMP):
    K = Aamp * VC ** 2 / 2
    wp, wq, sp, sq, cs, cL, ke = freqs(p, form, kap, use)
    Tr, dr = torque_round(p["r"], p["rho_round"] if use == "round" else p["rho_sph"], wp, wq, Om, K, RCR)
    Ts, ds = torque_sheet(p["r"], np.maximum(p["Sigma_layer"], 0), sp, sq, Om, K, RCR)
    return Tr, dr, Ts, ds

if __name__ == "__main__":
    pE = pr["E (Rd 2.4, Sthin 33, bulge 1.5e10)"]
    P("Model E: charge sound speed c_s (km/s) and kappa_eff (kpc^2)")
    P("  r    rho_round(Msun/pc3) rho_mid   q/a0  U1''  | A k=0.1: c_s | B k0=0.1: kef  c_s  c_mid | B k0=0.3: kef c_s | need c_s k=2Om_p: c=71 r/sqrt6")
    for i in range(0, len(pE["r"]), 4):
        r = pE["r"][i]; q = pE["q"][i]; rho = pE["rho_round"][i]; rm = pE["rho_c_mid"][i]
        U2 = 1 + Vpp(q)
        csA = np.sqrt(4*np.pi*G*rho*0.1)
        kB1 = 0.1*U2**2; kB3 = 0.3*U2**2
        P(f"  {r:4.1f}  {rho/1e9:.4f}            {rm/1e9:.4f}   {q/A0:.3f}  {U2:5.2f} |  {csA:5.1f}       | {kB1:5.1f} {np.sqrt(4*np.pi*G*rho*kB1):5.1f} {np.sqrt(4*np.pi*G*rm*kB1):5.1f} | {kB3:5.1f} {np.sqrt(4*np.pi*G*rho*kB3):5.1f} | {71*r/np.sqrt(6):5.1f}")
    labs = ["E (Rd 2.4, Sthin 33, bulge 1.5e10)", "D (McKee, Rd 2.0, bulge 1.5e10)", "F (Rd 2.2, bulge 2e10)"]
    grid = {"A": [0.0, 0.1, 1, 3, 10, 30, 100], "B": [0.0, 0.03, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0]}
    res = {}
    for lab in labs:
        p = pr[lab]
        Tr0, _, Ts0, _ = torques(p, "A", 0.0)
        P(f"\n{lab}: cold torques T_round={Tr0:.2e} T_sheet={Ts0:.2e}")
        for form in "AB":
            for kap in grid[form]:
                Tr, dr, Ts, ds = torques(p, form, kap)
                Rr, Rs = Tr / Tr0, Ts / Ts0
                Od = -(12.5 * Rr + 7.5 * Rs); lo = -(10 * Rr + 7 * Rs); hi = -(15 * Rr + 8 * Rs)
                res[(lab, form, kap)] = (Rr, Rs, Od)
                P(f"  form {form} kappa{'0' if form=='B' else ''}={kap:6.2f}: R_round={Rr:.3f} R_sheet={Rs:.3f} "
                  f"Omdot={Od:6.2f} [{hi:.1f},{lo:.1f}]  res round {[(k, round(x,2)) for k,x,_ in dr]} sheet {[(k, round(x,2)) for k,x,_ in ds]}")
    pickle.dump(res, open("e1145_mw.pkl", "wb"))
    open("out_e1145_mw.txt", "w").write("\n".join(out) + "\n")
