"""Dossier 1142 (E): r_ex inventory (Kravtsov x1, x2) and lensing chi2 vs Mistele+2024 for 'law to r_ex, then Newtonian
with the domain's total charge'. Reuses the halo/inventory helpers of dossier 1114 (verifier code, another dossier)."""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1114/V")
from lib1114 import *
from q2_scan import inventory
out = []
def say(s): print(s, flush=True); out.append(s)
say("Q1: r_ex (kpc) and wall radius")
for Mb in (3e9, 1e10, 3e10, 6e10, 1e11):
    row = f"Mb={Mb:.0e}:"
    for fac in (1, 2):
        h, rex = inventory(Mb, fac)
        row += f"  x{fac}: M200={h.M200:.2e} R_wall={h.Rw:.0f} r_ex={rex:.0f} Mc_dom={h.Mc_tot:.2e}"
    say(row)
rows = [l for l in open("/home/claude/depot_gkr/data/web/mistele24_table1_mrt.txt").read().splitlines() if l[:24].strip() == "All"]
fld = lambda l, a, b: float(l[a-1:b].strip()) if l[a-1:b].strip() else np.nan
R = np.array([fld(l, 26, 32) for l in rows])
bins = []
for (a, b, c, d) in [(34, 39, 41, 46), (55, 60, 62, 67), (76, 81, 83, 88), (97, 102, 104, 109)]:
    V = np.array([fld(l, a, b) for l in rows]); es = np.array([fld(l, c, d) for l in rows]); sy = np.array([fld(l, d+2, d+7) for l in rows])
    bins.append((V, np.sqrt(es**2 + sy**2)))
def model(Mb, fac, r, law_only=False):
    h, rex = inventory(Mb, fac)
    gb = G * h.Mbar(r) / r**2
    Ml = r**2 * law_q(gb) / G
    if not law_only:
        Ml = np.minimum(Ml, h.Mc_tot)
    return np.sqrt(G * (Ml + h.Mbar(r)) / r)
say("\nQ2: lensing chi2 (Mistele+24 All). M_b per bin fitted on the law (R<=300), then models.")
for fac in (1, 2):
    tot = {"law3": 0, "mod3": 0, "law1": 0, "mod1": 0, "n3": 0, "n1": 0}
    for (V, e) in bins:
        s3 = (R <= 300) & np.isfinite(V); s1 = (R <= 1000) & np.isfinite(V)
        Mbs = np.logspace(9, 12, 300)
        c = [np.sum(((V - model(m, fac, R, True)) / e)[s3]**2) for m in Mbs]
        Mb = Mbs[int(np.argmin(c))]
        ml = model(Mb, fac, R, True); mm = model(Mb, fac, R)
        tot["law3"] += np.sum(((V - ml) / e)[s3]**2); tot["mod3"] += np.sum(((V - mm) / e)[s3]**2)
        tot["law1"] += np.sum(((V - ml) / e)[s1]**2); tot["mod1"] += np.sum(((V - mm) / e)[s1]**2)
        tot["n3"] += s3.sum(); tot["n1"] += s1.sum()
        h, rex = inventory(Mb, fac)
        say(f"  x{fac} bin Mb={Mb:.2e} r_ex={rex:.0f}")
    say(f"x{fac}: chi2(<=300, {tot['n3']} pts) law={tot['law3']:.1f} theory={tot['mod3']:.1f} | chi2(<=1Mpc, {tot['n1']} pts) law={tot['law1']:.1f} theory={tot['mod1']:.1f}")
open("/home/claude/gkr/dossier_1142/E/out_e1142.txt", "w").write("\n".join(out) + "\n")
