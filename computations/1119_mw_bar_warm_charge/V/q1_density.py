#!/usr/bin/env python3
"""1119 V -- Q1: charge density required at corotation, spherical charge.
rho_c = (4 pi G r^2)^-1 d[r (Vc^2 - Vbar^2)]/dr, Vbar = McMillan 2017 baryons in the plane,
Vc = (a) Eilers et al. 2019, (b) the GKR law on the same baryons (midplane algebraic form),
(c) McMillan 2017 total (NFW).  Disc mass +-20 % variants.  Saves profiles for Q2/Q3."""
import pickle
import numpy as np
import mw1119 as M

L = []
def P(s=""):
    print(s); L.append(s)

r = np.unique(np.concatenate([np.geomspace(0.01, 1, 120), np.linspace(1, 30, 581), np.geomspace(30, 400, 120)]))
RCR = 6.6
prof = {}
for lab, fd in [("McM17", 1.0), ("disc-20%", 0.8), ("disc+20%", 1.2)]:
    B = M.Baryons(fdisc=fd)
    comp = B.V2_components(r)
    Vb2 = sum(comp.values())
    dVb2 = B.dV2(r)
    gb = Vb2 / r
    rho_law, q = M.rho_law(r, Vb2, dVb2)
    Vlaw2 = r * (gb + q)
    Mc_law = r ** 2 * q / M.G
    Vn2 = Vb2 + M.V2_nfw(r)
    Mb_sph = B.Menc_sph(r[::10])
    prof[lab] = dict(r=r, Vb2=Vb2, dVb2=dVb2, comp=comp, gb=gb, q=q, Vlaw2=Vlaw2, rho_law=rho_law, Mc_law=Mc_law,
                     Vnfw2=Vn2, rs=r[::10], Mb_sph=Mb_sph, mass=B.mass)
    P(f"== baryons {lab}: masses " + ", ".join(f"{k} {v:.3e}" for k, v in B.mass.items()) + f"; total {sum(B.mass.values()):.3e}")

P()
P("Midplane rotation curves (km/s): Vbar components, law, McMillan total (NFW), Eilers 2019")
P("   R   bulge  thin  thick  HI    H2    Vbar | Vlaw  Vnfw  Eilers | g_b/a0  q/a0")
pr = prof["McM17"]
for R in [0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 6.6, 7, 8, 8.122, 10, 12, 15, 20, 25, 30, 50, 100]:
    i = np.argmin(abs(r - R))
    c = {k: np.sqrt(max(np.interp(R, r, v), 0)) for k, v in pr["comp"].items()}
    vb = np.sqrt(np.interp(R, r, pr["Vb2"]))
    e = f"{M.V_eilers(R):6.1f}" if 5 <= R <= 25 else "   -  "
    P(f" {R:5.2f} {c['bulge']:5.1f} {c['thin']:5.1f} {c['thick']:5.1f} {c['HI']:5.1f} {c['H2']:5.1f} {vb:6.1f} | "
      f"{np.sqrt(np.interp(R, r, pr['Vlaw2'])):5.1f} {np.sqrt(np.interp(R, r, pr['Vnfw2'])):5.1f} {e} | "
      f"{np.interp(R, r, pr['gb'])/M.A0:6.2f} {np.interp(R, r, pr['q'])/M.A0:5.3f}")
P(f"  law asymptote (G Mb a0)^1/4 = {(M.G*sum(pr['mass'].values())*M.A0)**0.25:.1f} km/s")

# law vs Eilers on 5-25 kpc
RR = np.linspace(5, 25, 81)
for lab in prof:
    d = np.sqrt(np.interp(RR, r, prof[lab]["Vlaw2"])) - M.V_eilers(RR)
    sl = np.polyfit(RR, np.sqrt(np.interp(RR, r, prof[lab]["Vlaw2"])), 1)[0]
    P(f"  law({lab}) - Eilers on 5-25 kpc: mean {d.mean():+.1f}, rms {np.sqrt((d**2).mean()):.1f} km/s; law slope {sl:+.2f} km/s/kpc (Eilers -1.7)")

P()
P("Q1 -- required spherical charge density at R_CR = 6.6 kpc  [Msun/pc^3]")
def rho_obs(R, B_lab, V=None, slope=-1.7):
    """from Eilers: d(R Vc^2)/dR = Vc^2 + 2 R Vc Vc' ; baryons: numerical derivative."""
    pr = prof[B_lab]
    V = M.V_eilers(R) if V is None else V
    dRV2 = V ** 2 + 2 * R * V * slope
    dRVb2 = np.interp(R, r, pr["Vb2"] + r * pr["dVb2"])
    return (dRV2 - dRVb2) / (4 * np.pi * M.G * R ** 2) / M.PC3, dRV2, dRVb2
rn = M.rho_nfw(RCR) / M.PC3
rhoE_1115 = 0.0113 * (6.5 / 6.6) ** 1.9   # 1115 V model E shell average rho_sph(6.5)=0.0113; local slope ~ -1.9..-2.2
P(f"  McMillan NFW halo: {rn:.4f};   1115 law density (model E, exact axisymmetric, shell average): ~{rhoE_1115:.4f} (0.0113 at 6.5)")
P("  baryons   | Eilers (V=231.6, slope -1.7) | law (algebraic, midplane) | ratio obs/NFW  law/NFW")
res = {}
for lab in prof:
    ro, dv, db = rho_obs(RCR, lab)
    rl = np.interp(RCR, r, prof[lab]["rho_law"]) / M.PC3
    res[lab] = (ro, rl)
    P(f"  {lab:9s} | {ro:.4f}   [d(RV^2)/dR: tot {dv:.0f}, bar {db:.0f}] | {rl:.4f} | {ro/rn:.2f}  {rl/rn:.2f}")
P("  sensitivity to the observed curve (McM17 baryons):")
for V, sl in [(231.6, -1.7), (231.6 * 0.97, -1.7), (231.6 * 1.03, -1.7), (231.6, -1.2), (231.6, -2.2), (231.6, 0.0)]:
    P(f"    Vc(6.6)={V:6.1f}, dV/dR={sl:+.1f}:  rho_c = {rho_obs(RCR, 'McM17', V, sl)[0]:.4f}")

P()
P("Profiles rho_c(r) [Msun/pc^3]: law (McM17, -20%, +20%), Eilers-based (McM17), NFW;  area-law ratio G Mc/(a0 r^2) (=q_sph/a0)")
P("    r    law    law-20%  law+20%   Eilers   NFW    | q_sph/a0 (law)")
for R in [0.05, 0.1, 0.2, 0.5, 1.0, 1.1, 1.6, 2, 3, 4, 4.3, 5, 5.1, 6, 6.6, 8, 10, 11, 15, 20, 30, 50, 100]:
    vals = [np.interp(R, r, prof[l]["rho_law"]) / M.PC3 for l in prof]
    eo = rho_obs(R, "McM17")[0] if 5 <= R <= 25 else np.nan
    sl = np.interp(R, r, np.gradient(np.log(prof["McM17"]["rho_law"]), np.log(r)))
    qs = M.G * np.interp(R, r, prof["McM17"]["Mc_law"]) / (M.A0 * R ** 2)
    P(f"  {R:5.2f} {vals[0]:.4f}  {vals[1]:.4f}  {vals[2]:.4f}   {eo:.4f}  {M.rho_nfw(R)/M.PC3:.4f} | {qs:.3f}  slope(law) {sl:+.2f}")
P("  inner limit of the law: q -> a0, rho_c -> a0/(2 pi G r) = %.4f / r[kpc] Msun/pc^3 (area-law bound saturated)" % (M.A0 / (2 * np.pi * M.G) / M.PC3))
# monopole vs midplane baryon force
P()
P("Baryon force: monopole G Mb(<r)/r^2 vs midplane Vbar^2/r (ratio)")
pr = prof["McM17"]
for R in [0.5, 1, 2, 4, 6.6, 10, 20]:
    i = np.argmin(abs(pr["rs"] - R))
    P(f"  r={pr['rs'][i]:5.2f}: Mb_sph={pr['Mb_sph'][i]:.3e}  monopole/midplane = {M.G*pr['Mb_sph'][i]/pr['rs'][i]**2/np.interp(pr['rs'][i], r, pr['gb']):.3f}")
pickle.dump(dict(prof=prof, res=res), open("q1_profiles.pkl", "wb"))
open("out_q1_density.txt", "w").write("\n".join(L) + "\n")
