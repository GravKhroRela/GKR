#!/usr/bin/env python3
"""1145 V -- Q2: linear torques with cohesion for MW models E, D, F (A = 0.02; linear torques
scale as A^2, I as A, so the linear dOm/dt scales as A).
Round part: forced 1D solution (validated against the shifted delta rule in q1_forced).
Layer: shifted delta rule, k = 2/R, variants 'low' and 'central' (see lib1145.layer_freqs).
Outputs R_round, R_layer (ratios to kappa = 0), protocol rule dOm = -(12.5 R_r + 7.5 R_c),
and the full linear dOm/dt, with the steady-amplitude diagnostic xi/r at the main round root."""
import numpy as np, json
from lib1145 import *

lines = []
def P(s):
    print(s, flush=True); lines.append(s)

A = 0.02; K = A * VC ** 2 / 2; I = bar_inertia(A)
w = 2 * OMP
r = np.linspace(0.3, 30.0, 60000)
cases = [("A", k) for k in (0.0, 0.1, 0.3, 1.0, 3.0, 10.0, 20.0, 30.0, 50.0, 100.0)] + \
        [("B", k) for k in (0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 10.0)] + \
        [("Blit", k) for k in (0.03, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0)]
res = {}
for mk in ["E", "D", "F"]:
    e = extend(PR[MODELS[mk]], r)
    P(f"\n=== model {mk}; A={A}; I={I:.2e}.  dOm/dt in km/s/kpc/Gyr")
    P("form  kap  | round par (r*, dOm) | round perp (r*, dOm, xi/r, xi/l) | layer low: par, perp | layer central: par, perp (H) "
      "| R_r  R_c(low/cen) | rule(low/cen) | linear total (low/cen)")
    base = None
    for form, kap in cases:
        wp2, wt2, cp2, ct2 = round_freqs(e, form, kap)
        out = {}
        for kind, w02, c2 in [("par", wp2, cp2), ("perp", wt2, ct2)]:
            if kap == 0:
                T, det = delta_round(r, e["rho_round"], w02, kind, K)
                u = None
            else:
                T, u = forced_round(e, w02, c2, kind, K, 0.005 * w, r_sponge=22.0, sponge=w)
                _, det = delta_round(r, e["rho_round"], w02 + 6 * c2 / r ** 2, kind, K)
            x0 = max(det, key=lambda d: d[1])[0] if det else np.nan
            diag = (np.nan, np.nan)
            if u is not None and det:
                weff2 = w02 + 6 * c2 / r ** 2
                dD = abs(np.interp(x0, r, np.gradient(weff2, r))); ell = (np.interp(x0, r, c2) / dD) ** (1 / 3)
                m = np.abs(r - x0) < 3 * ell
                um = np.max(np.abs(u[m]))
                diag = (um / x0, um / ell)
            out["r_" + kind] = (x0, T, diag)
        lay = {}
        for var in ("low", "central"):
            fr, H = layer_freqs(e, form, kap, variant=var)
            Tl = 0; rts = []
            for kind in ("par", "perp"):
                T, det = delta_layer(r, np.maximum(e["Sigma_layer"], 0), fr[kind][1], kind, K)
                Tl += T; rts.append((kind, [round(x, 2) for x, _ in det], T))
            lay[var] = (Tl, rts, float(np.interp(4.0, r, H)))
        Tr = out["r_par"][1] + out["r_perp"][1]
        if base is None:
            base = (Tr, lay["low"][0])
        Rr = Tr / base[0]; Rcl = lay["low"][0] / base[1]; Rcc = lay["central"][0] / base[1]
        rule_l = -(12.5 * Rr + 7.5 * Rcl); rule_c = -(12.5 * Rr + 7.5 * Rcc)
        lin_l = -(Tr + lay["low"][0]) / I * GYR; lin_c = -(Tr + lay["central"][0]) / I * GYR
        f = lambda T: -T / I * GYR
        lp = lay["low"][1]; lc = lay["central"][1]
        P(f"{form:4s} {kap:6.2f} | {out['r_par'][0]:5.2f} {f(out['r_par'][1]):6.1f} | "
          f"{out['r_perp'][0]:5.2f} {f(out['r_perp'][1]):7.1f} {out['r_perp'][2][0]:5.2f} {out['r_perp'][2][1]:5.2f} | "
          f"{lp[0][1]}{f(lp[0][2]):6.1f} {lp[1][1]}{f(lp[1][2]):7.1f} | "
          f"{lc[0][1]}{f(lc[0][2]):6.1f} {lc[1][1]}{f(lc[1][2]):7.1f} (H4={lay['central'][2]:.2f}) | "
          f"{Rr:.3f} {Rcl:.3f}/{Rcc:.3f} | {rule_l:6.1f}/{rule_c:6.1f} | {lin_l:7.1f}/{lin_c:7.1f}")
        res[f"{mk}|{form}|{kap}"] = dict(Rr=Rr, Rcl=Rcl, Rcc=Rcc, rule_low=rule_l, rule_cen=rule_c,
                                         lin_low=lin_l, lin_cen=lin_c,
                                         round_par=(out['r_par'][0], f(out['r_par'][1])),
                                         round_perp=(out['r_perp'][0], f(out['r_perp'][1]), out['r_perp'][2]),
                                         layer_low=[(k_, x_, f(t_)) for k_, x_, t_ in lp],
                                         layer_cen=[(k_, x_, f(t_)) for k_, x_, t_ in lc])
json.dump(res, open("/home/claude/gkr/dossier_1145/V/q2_scan.json", "w"), indent=1)
open("/home/claude/gkr/dossier_1145/V/out_q2_scan.txt", "w").write("\n".join(lines) + "\n")
