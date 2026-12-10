#!/usr/bin/env python3
"""1115 V -- Q1/Q2: torque of the GKR charge on the Milky Way bar (analytic resonant
absorption in the cold, non-rotating charge), and the implied Omega_p-dot.
Bar: Chiba & Schoenrich profile, A = 0.01-0.03 (0.02 central), R_CR = 6.6, b = 0.28."""
import pickle, numpy as np
from lib1115 import *

pr = pickle.load(open("mw_profiles.pkl", "rb"))
OMP, RCR, VC = 35.5, 6.6, 229.0
lines = []
def P(s):
    print(s); lines.append(s)

def freqs(p, k_fac=2.0, use="round"):
    r = p["r"]; q = p["q"]
    rho = p["rho_round"] if use == "round" else p["rho_sph"]
    w_par = np.sqrt(4 * np.pi * G * rho * Vpp(q))
    w_perp = np.sqrt(4 * np.pi * G * rho * Vp(q) / q)
    Sig = np.maximum(p["Sigma_layer"], 0)
    k = k_fac / r
    s_par = np.sqrt(2 * np.pi * G * Sig * k * Vpp(q))
    s_perp = np.sqrt(2 * np.pi * G * Sig * k * Vp(q) / q)
    return w_par, w_perp, s_par, s_perp

def run_all(OMP=35.5, Aamp=0.02, quiet=False, models=None, kfs=(2.0, 3.0, 4.0)):
    res = {}
    K = Aamp * VC ** 2 / 2; I = bar_inertia(Aamp)
    for lab, p in pr.items():
        if models and lab not in models: continue
        for use in ["round", "sph"]:
            wp, wq, _, _ = freqs(p, use=use)
            rho = p["rho_round"] if use == "round" else p["rho_sph"]
            Tr, dr = torque_round(p["r"], rho, wp, wq, OMP, K, RCR)
            outs = []
            for kf in kfs:
                _, _, sp_, sq = freqs(p, k_fac=kf, use=use)
                Ts, ds = torque_sheet(p["r"], np.maximum(p["Sigma_layer"], 0), sp_, sq, OMP, K, RCR)
                outs.append((kf, Ts, ds))
            res[(lab, use)] = (Tr, dr, outs, I)
    return res, K, I

if __name__ == "__main__":
    p = pr["E (Rd 2.4, Sthin 33, bulge 1.5e10)"]
    wp, wq, sp_, sq = freqs(p)
    Om = p["Vc"] / p["r"]
    P("Model E: local frequencies vs 2 Omega_p = 71 km/s/kpc")
    P("   r   Omega  w_par  w_perp (round) | sheet k=2/R: s_par s_perp | V''  V'/q  | Phi2 (A=0.02)")
    K = 0.02 * VC ** 2 / 2
    for i in range(0, len(p["r"]), 4):
        P(f"  {p['r'][i]:4.1f} {Om[i]:6.1f} {wp[i]:6.1f} {wq[i]:6.1f}           | {sp_[i]:6.1f} {sq[i]:6.1f}       | {Vpp(p['q'][i]):5.2f} {Vp(p['q'][i])/p['q'][i]:5.2f} | {Phi2(p['r'][i], K, RCR):7.1f}")
    for Aamp in [0.02, 0.01, 0.03]:
        res, K, I = run_all(Aamp=Aamp)
        P(f"\nA = {Aamp}: K = {K:.0f} (km/s)^2, I_bar = {I:.2e} Msun kpc^2, L_bar = {I*OMP:.2e}")
        for (lab, use), (Tr, dr, outs, I) in res.items():
            Ts = outs[0][1]
            Od_r = -Tr / I * GYR; Od_s = [-(o[1]) / I * GYR for o in outs]
            P(f"  {lab[:30]:30s} [{use:5s}] T_round={Tr:.2e} ({', '.join(f'{k}@{x:.2f}:{t:.1e}' for k,x,t in dr)})"
              f" | T_sheet k=2,3,4/R: {', '.join(f'{o[1]:.1e}' for o in outs)} ({', '.join(f'{k}@{x:.2f}' for k,x,_ in outs[0][2])})"
              f" | dOm/dt round {Od_r:.1f}, sheet {Od_s[0]:.1f}/{Od_s[1]:.1f}/{Od_s[2]:.1f}, total(k=2) {Od_r+Od_s[0]:.1f} km/s/kpc/Gyr")
    # history: torque vs Omega_p (for R(t))
    P("\nModel E, A=0.02: torque vs Omega_p (round sph-density bracket), sheet k=2/R")
    for om in [80, 70, 60, 50, 45, 40, 35.5, 30]:
        res, K, I = run_all(OMP=om, models=["E (Rd 2.4, Sthin 33, bulge 1.5e10)"])
        a = res[("E (Rd 2.4, Sthin 33, bulge 1.5e10)", "round")]; b = res[("E (Rd 2.4, Sthin 33, bulge 1.5e10)", "sph")]
        P(f"  Om_p={om:5.1f}: T_round {a[0]:.2e} (sph {b[0]:.2e}), T_sheet {a[2][0][1]:.2e}  res: {[(k, round(x,2)) for k,x,_ in a[1]]} {[(k, round(x,2)) for k,x,_ in a[2][0][2]]}")
    open("out_gkr_torque.txt", "w").write("\n".join(lines) + "\n")
