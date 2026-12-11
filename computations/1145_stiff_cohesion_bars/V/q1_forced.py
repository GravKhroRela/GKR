#!/usr/bin/env python3
"""1145 V -- Q1: forced 1D radial problem (round part, model E, A = 0.02) with cohesion,
compared with the 'shifted delta' rule (cold torque formula evaluated where
w0^2 + c^2 k^2 = 4 Om_p^2, k^2 = 6/r^2, Jacobian d w_eff/dr).  Also the steady
amplitude at the turning point vs the Airy width (linearity of the steady response)."""
import numpy as np
from lib1145 import *

lines = []
def P(s):
    print(s, flush=True); lines.append(s)

A = 0.02; K = A * VC ** 2 / 2; I = bar_inertia(A)
p = PR[MODELS["E"]]
w = 2 * OMP

def run(form, kap, kind, eps_frac, N=60000, rin=0.3, rout=30.0, rsp=22.0):
    r = np.linspace(rin, rout, N)
    e = extend(p, r)
    wp2, wt2, cp2, ct2 = round_freqs(e, form, kap)
    w02, c2 = (wp2, cp2) if kind == "par" else (wt2, ct2)
    weff2 = w02 + 6 * c2 / r ** 2
    Td, det = delta_round(r, e["rho_round"], weff2, kind, K)
    Tf, u = forced_round(e, w02, c2, kind, K, eps_frac * w, r_sponge=rsp, sponge=1.0 * w)
    # steady amplitude and Airy width at the main (largest-torque) turning point
    info = ""
    if det and kap > 0:
        x0 = max(det, key=lambda d: d[1])[0]
        dD = abs(np.interp(x0, r, np.gradient(weff2, r)))
        cc = np.interp(x0, r, c2)
        ell = (cc / dD) ** (1 / 3)
        m = np.abs(r - x0) < 3 * ell
        umax = np.max(np.abs(u[m])) if m.any() else np.nan
        info = f" | Airy l={ell:.3f} kpc, |u|max={umax:.3f} kpc, |u|/l={umax/ell:.2f}"
    return Td, det, Tf, info

P(f"Model E, A={A}, K={K:.0f}, I={I:.2e}; torques in Msun (km/s)^2; dOm/dt = -T/I (km/s/kpc/Gyr)")
P("form kappa  kind | delta rule (shifted): roots r*, T | forced 1D (eps/w = 0.02, 0.01, 0.005) | ratio forced(0.005)/delta")
cases = [("A", 0.0)] + [("A", k) for k in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)] + \
        [("B", k) for k in (0.01, 0.03, 0.1, 0.3, 1.0)] + [("Blit", k) for k in (0.03, 0.1, 0.3)]
summary = []
for form, kap in cases:
    for kind in ("par", "perp"):
        Tfs = []
        for ef in (0.02, 0.01, 0.005):
            Td, det, Tf, info = run(form, kap, kind, ef)
            Tfs.append(Tf)
        rs = ", ".join(f"{x:.2f}:{t:.2e}" for x, t in det)
        ratio = Tfs[-1] / Td if Td > 0 else np.nan
        P(f"{form:4s} {kap:5.2f} {kind:4s} | {rs:34s} T={Td:.2e} ({-Td/I*GYR:7.1f}) | "
          f"{Tfs[0]:.2e} {Tfs[1]:.2e} {Tfs[2]:.2e} ({-Tfs[2]/I*GYR:7.1f}) | {ratio:5.2f}{info}")
        summary.append((form, kap, kind, Td, Tfs[2]))
# grid convergence for one case
P("\nGrid check (A, kappa=1, perp; B, kappa0=0.1, perp), eps/w=0.005:")
for form, kap in [("A", 1.0), ("B", 0.1)]:
    for N in (30000, 60000, 120000):
        Td, det, Tf, info = run(form, kap, "perp", 0.005, N=N)
        P(f"  {form} {kap} N={N}: forced T={Tf:.3e}, delta T={Td:.3e}")
P("\nSponge/outer-boundary check (B, 0.1, perp): rsp=22/rout=30 vs rsp=30/rout=40")
for rsp, rout in [(22, 30), (30, 40)]:
    Td, det, Tf, info = run("B", 0.1, "perp", 0.005, N=int(2000 * rout), rout=rout, rsp=rsp)
    P(f"  rsp={rsp} rout={rout}: forced T={Tf:.3e}, delta T={Td:.3e}")
open("/home/claude/gkr/dossier_1145/V/out_q1_forced.txt", "w").write("\n".join(lines) + "\n")
