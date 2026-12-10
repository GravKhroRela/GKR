#!/usr/bin/env python3
"""1115 V -- linear resonant torques per resonance (MW models, A = 0.02, Om_p = 35.5) and
the non-linearity time of each resonance: t_nl = sqrt(2 omega r_scale / (F |d omega/dr|))
(time for the resonant displacement F t/(2 omega) to exceed the resonance width ~ 1/(t |omega'|)),
and the displacement reached at t_nl compared with r."""
import pickle, numpy as np
from lib1115 import *
from gkr_torque import freqs
pr = pickle.load(open("mw_profiles.pkl", "rb"))
OMP, RCR, VC, A = 35.5, 6.6, 229.0, 0.02
K = A * VC ** 2 / 2; I = bar_inertia(A)
lines = []
def P(s): print(s); lines.append(s)
P(f"A={A}, K={K:.0f}, I_bar={I:.2e}, L_bar={I*OMP:.2e}; 2 Om_p = {2*OMP}")
for lab, p in pr.items():
    for use in ["round", "sph"]:
        wp, wq, sp_, sq = freqs(p, use=use)
        rho = p["rho_round"] if use == "round" else p["rho_sph"]
        Tr, dr = torque_round(p["r"], rho, wp, wq, OMP, K, RCR)
        Ts, ds = torque_sheet(p["r"], np.maximum(p["Sigma_layer"], 0), sp_, sq, OMP, K, RCR)
        for comp, det, wpar, wperp in [("round", dr, wp, wq), ("layer", ds, sp_, sq)]:
            if comp == "layer" and use == "sph": continue
            for kind, x, T in det:
                wi = wpar if kind == "par" else wperp
                dw = abs(np.interp(x, p["r"], np.gradient(wi, p["r"])))
                F = abs(dPhi2(x, K, RCR)) if kind == "par" else abs(2 * Phi2(x, K, RCR) / x)
                tnl = np.sqrt(2 * 2 * OMP / (F * dw))                 # kpc/(km/s)
                xi_nl = F * tnl / (2 * 2 * OMP)
                P(f"  {lab[:24]:24s} {use:5s} {comp:5s} {kind:4s} r={x:5.2f}  T_lin={T:.2e}  dOm/dt_lin={-T/I*GYR:8.1f}"
                  f"  F={F:6.0f}  |w'|={dw:5.1f}  t_nl={tnl/GYR*1e3:5.0f} Myr  xi(t_nl)={xi_nl:.2f} kpc")
open("out_linear_breakdown.txt", "w").write("\n".join(lines) + "\n")
