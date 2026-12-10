"""1120 V -- Q2: heat-flux push (1117) on the charge and its effect on g_obs in inner parts.
Exact local (spherical) equilibrium with an outward force a_P on the charge per unit mass:
    support balances g - a_P  ->  V'(q) = g_b - a_P,   g = g_b + q
(same structure as the tau pressure of the article: g = g_b + psi((1-tau) g)).
a_P = 2 (sigma/m) L(<r) / (4 pi r^2 vbar) from 1117 V (eddington_profile, self-consistent vbar).
Imports /home/claude/gkr/dossier_1117/V/v1117.py (functions only)."""
import sys, numpy as np
from scipy.special import i0, i1, k0, k1
sys.path.insert(0, "/home/claude/gkr/dossier_1117/V")
import v1117 as M
from v1120_solver import Vp, Vpp, Vp_inv, A0, G

def g_disc(R, Md, Rd):
    y = R / (2 * Rd); S0 = Md / (2 * np.pi * Rd**2)
    return 4 * np.pi * G * S0 * Rd * y**2 * (i0(y) * k0(y) - i1(y) * k1(y)) / R
def g_hern(R, Mb, a):
    return G * Mb / (R + a) ** 2

GALS = {  # name: (Md, Rd, Mbul, abul, Mgas, V_for_opacity)
  "MW-like barred HSB": (5e10, 2.6, 1e10, 0.5, 1e10, 200.0),
  "LSB disc":           (4e9, 4.0, 0.0, 0.1, 6e9, 90.0),
  "dwarf":              (3e8, 1.0, 0.0, 0.1, 1e9, 50.0),
}
# heating luminosities into the charge, Msun (km/s)^2/Gyr (see RAPPORT_V for sources)
def L_sources(name):
    if name.startswith("MW"):
        Mc10 = 175**2 * 10 / 4.30e-6
        return {"bar, protocol 500 (km/s)^2/Gyr x M_c(<10kpc)": 500 * Mc10,
                "bar, 1117 GKR braking": 5.9e13, "bar, observed braking": 1.5e13,
                "clump drag (GMCs in layer, upper)": 4e12}
    if name.startswith("LSB"):
        return {"clump drag / weak bar (upper)": 5e11}
    return {"feedback dwarf 0.1 Gyr cycle (1117)": 2e11}

out = []
def P(s): print(s, flush=True); out.append(s)
kpc = M.kpc
for name, (Md, Rd, Mb, ab, Mg, Vop) in GALS.items():
    R = np.linspace(0.2 * Rd, 6 * Rd, 59)
    gb = g_disc(R, Md, Rd) + g_disc(R, Mg, 2 * Rd) + (g_hern(R, Mb, ab) if Mb > 0 else 0)
    q0 = Vp_inv(gb); g0 = gb + q0
    P(f"\n=== {name}: Md={Md:.1e} Rd={Rd} Mbul={Mb:.1e} Mgas={Mg:.1e}; V(2Rd)={np.sqrt(np.interp(2*Rd,R,g0)*2*Rd):.0f}"
      f" V(6Rd)={np.sqrt(g0[-1]*R[-1]):.0f} km/s ; opacity V={Vop}")
    P(f"    g_b/a0 at 0.5,1,2,4,6 Rd: " + " ".join(f"{np.interp(x*Rd,R,gb)/A0:.2f}" for x in (0.5,1,2,4,6))
      + " ; V''(q) there: " + " ".join(f"{float(Vpp(np.interp(x*Rd,R,q0))):.2f}" for x in (0.5,1,2,4,6)))
    for src, L in L_sources(name).items():
        P(f"  -- source: {src}: L = {L:.2e} Msun (km/s)^2/Gyr (all enclosed: L(<r)=L, upper bound inside source)")
        P("     m(eV)   a_P/g(0.5Rd)  a_P/g(2Rd)  a_P/g(6Rd)  f_n(0.5Rd)  tau(0.5Rd) | delta(dex): 0.5Rd   1Rd    2Rd    4Rd    6Rd | <in 0.2-2> <out 3-6> in-out")
        for m in (6e-3, 8e-3, 1e-2, 1.2e-2, 1.5e-2):
            rows = M.eddington_profile(m, Vop * 1e3, L * M.UNIT_L, list(R * kpc), "")
            apg_sis = np.array([r[6] for r in rows]); fn = np.array([r[3] for r in rows]); tau = np.array([r[7] for r in rows])
            aP = apg_sis * Vop**2 / R          # (km/s)^2/kpc
            arg = gb - aP
            q = np.where(arg > 0, Vp_inv(np.maximum(arg, 1e-30)), 0.0)
            g = gb + q
            d = np.log10(g / g0)
            x = R / Rd
            din = d[(x >= 0.2) & (x <= 2)].mean(); dout = d[(x >= 3) & (x <= 6)].mean()
            ap = aP / g0
            P(f"     {m:7.4f}  {np.interp(0.5,x,ap):9.2e}  {np.interp(2,x,ap):9.2e}  {np.interp(6,x,ap):9.2e}"
              f"  {np.interp(0.5,x,fn):8.1e}  {np.interp(0.5,x,tau):8.1e} |"
              + "".join(f" {np.interp(xx,x,d):+.4f}" for xx in (0.5,1,2,4,6))
              + f" | {din:+.4f} {dout:+.4f} {din-dout:+.4f}" + ("  [a_P>g_b somewhere: law broken]" if (arg<=0).any() else ""))
open("out_q2.txt", "w").write("\n".join(out) + "\n")
