#!/usr/bin/env python3
"""1145 V -- Q3: braking factor F(kappa) = eta_GKR/eta_halo for the 1115 V family of barred discs
(R_d = 3, R_CR = 4.8, g(R_CR)/a0 = 0.31-5.2), with cohesion forms A and B.
Two readings of the GKR torque with cohesion:
  'rule'   : eta(k) = eta_sat(0) [f_r R_r + f_c R_c]  (protocol: saturated cold value x linear ratio
             per medium; f_r, f_c = round/layer split of the 1115 V saturated oscillator runs)
  'linear' : eta(k) = T_lin(k)/(I Om^2)  (steady radiating response, valid when xi/r << 1)
R after 5 Gyr: R = 1.2 (1 + eta Om0 t)^beta, beta = 1, 1/2 (1115 V q3_scaling convention)."""
import pickle, json
import numpy as np
import lib1145 as L

fam = pickle.load(open("/home/claude/gkr/dossier_1115/V/family.pkl", "rb"))
# 1115 V saturated runs (0.5-1.5 Gyr): (eta_GKR, T_round, T_layer, eta_halo)
SAT = {"Md=2e+09": (0.0488, 1.73e10, 8.70e9, 0.0104), "Md=5e+09": (0.0388, 2.83e10, 3.38e10, 0.0070),
       "Md=1e+10": (0.0281, 2.92e10, 8.03e10, 0.0072), "Md=2e+10": (0.0263, 1.11e11, 1.54e11, 0.0050),
       "Md=4e+10": (0.0194, 2.53e11, 2.95e11, 0.0037), "Md=7e+10": (0.0123, 4.07e11, 4.51e11, 0.0044),
       "Md=1e+11": (0.0081, 7.22e11, 7.14e11, 0.0022)}
lines = []
def P(s):
    print(s, flush=True); lines.append(s)

AMP = 0.02
r = np.linspace(0.2, 30.0, 50000)
forms = [("A", k) for k in (0.0, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)] + \
        [("B", k) for k in (0.03, 0.1, 0.3, 1.0, 3.0, 10.0)]
out = {}
T5 = 5 * L.GYR
for key, p in fam.items():
    RCR = p["RCR"]; L.RCR = RCR
    VCR = np.interp(RCR, p["r"], p["Vc"]); Om = VCR / RCR
    K = AMP * VCR ** 2 / 2; I = 1.24 * 4 * K * RCR ** 3 / (3 * L.G)
    e = L.extend(p, r)
    etaS, TrS, TcS, etaH = SAT[key]
    fr, fc = TrS / (TrS + TcS), TcS / (TrS + TcS)
    g = p["gRCR"]
    P(f"\n== {key}: g(R_CR)/a0={g:.2f}, Om_p={Om:.1f}, eta_sat(0)={etaS}, eta_halo={etaH}, split round/layer {fr:.2f}/{fc:.2f}")
    P("  form kap  | R_r   R_c(cen) | eta_rule  F_rule | eta_lin(cen)  F_lin | xi/r(perp) | R5 rule b=1/0.5 | R5 lin b=1/0.5")
    base = None
    for form, kap in forms:
        wp2, wt2, cp2, ct2 = L.round_freqs(e, form, kap)
        Tr = 0; xr = np.nan
        for kind, w02, c2 in [("par", wp2, cp2), ("perp", wt2, ct2)]:
            if kap == 0:
                T, det = L.delta_round(r, e["rho_round"], w02, kind, K, Om_p=Om)
            else:
                T, u = L.forced_round(e, w02, c2, kind, K, 0.005 * 2 * Om, Om_p=Om, r_sponge=22.0, sponge=2 * Om)
                if kind == "perp":
                    _, det = L.delta_round(r, e["rho_round"], w02 + 6 * c2 / r ** 2, kind, K, Om_p=Om)
                    if det:
                        x0 = max(det, key=lambda d: d[1])[0]
                        m = np.abs(r - x0) < 0.5
                        xr = np.max(np.abs(u[m])) / x0
            Tr += T
        fr_, H = L.layer_freqs(e, form, kap, variant="central")
        Tc = sum(L.delta_layer(r, np.maximum(e["Sigma_layer"], 0), fr_[k][1], k, K, Om_p=Om)[0] for k in ("par", "perp"))
        if base is None:
            base = (Tr, Tc)
        Rr, Rc = Tr / base[0], Tc / base[1]
        eta_rule = etaS * (fr * Rr + fc * Rc)
        eta_lin = (Tr + Tc) / (I * Om ** 2)
        R5 = lambda eta: (1.2 * (1 + eta * Om * T5), 1.2 * (1 + eta * Om * T5) ** 0.5)
        a, b = R5(eta_rule); c, d = R5(eta_lin)
        P(f"  {form:4s} {kap:5.2f} | {Rr:.3f} {Rc:.3f} | {eta_rule:.4f} {eta_rule/etaH:5.2f} | {eta_lin:.4f} {eta_lin/etaH:6.2f} | {xr:5.2f} |"
          f" {a:5.2f} {b:5.2f} | {c:5.2f} {d:5.2f}")
        out[f"{key}|{form}|{kap}"] = dict(g=g, Rr=Rr, Rc=Rc, eta_rule=eta_rule, eta_lin=eta_lin, etaH=etaH,
                                          F_rule=eta_rule / etaH, F_lin=eta_lin / etaH, xr=xr,
                                          R5_rule=(a, b), R5_lin=(c, d))
json.dump(out, open("/home/claude/gkr/dossier_1145/V/q3_family.json", "w"), indent=1)
open("/home/claude/gkr/dossier_1145/V/out_q3_family.txt", "w").write("\n".join(lines) + "\n")
