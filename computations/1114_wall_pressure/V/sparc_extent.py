"""SPARC: last measured radius vs V_f (Lelli+2016), for comparison with the pocket edge."""
import numpy as np, os
SP = "/home/claude/depot_gkr/data/sparc"
def load(qmax=3):
    T = {}
    for l in open(SP + "/SPARC_Lelli2016c.mrt").readlines()[98:]:
        p = l.split()
        if len(p) < 18: continue
        try: T[p[0]] = dict(Vf=float(p[15]), Q=int(p[17]))
        except ValueError: pass
    out = []
    for n, t in T.items():
        f = f"{SP}/rotmod/{n}_rotmod.dat"
        if t["Q"] > qmax or not os.path.exists(f): continue
        d = np.loadtxt(f)
        Vf = t["Vf"] if t["Vf"] > 0 else np.median(d[-3:, 1])
        out.append((n, Vf, d[-1, 0], t["Vf"] > 0))
    return out
if __name__ == "__main__":
    G = load()
    Vf = np.array([g[1] for g in G]); Rl = np.array([g[2] for g in G])
    print(f"N = {len(G)} (Q<=3)")
    for lo, hi in [(0, 30), (30, 50), (50, 75), (75, 100), (100, 150), (150, 200), (200, 250), (250, 400)]:
        s = (Vf >= lo) & (Vf < hi)
        if s.sum():
            print(f"V_f {lo:3d}-{hi:3d}: n={s.sum():3d}  R_last median {np.median(Rl[s]):6.1f}  90% {np.percentile(Rl[s], 90):6.1f}  max {Rl[s].max():6.1f} kpc")
