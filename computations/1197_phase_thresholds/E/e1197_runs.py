"""Dossier 1197 / E: runs quoted in ANALYTIQUE.md (shared compute kernel, 17 Dec 2026)."""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/claude/gkr/dossier_1197/E")
sys.path.insert(0, "/home/claude/gkr/dossier_1193/E")
import e1197 as M  # noqa: E402

D = "/home/claude/depot_gkr/data"


def halos():
    T = pd.DataFrame([M.summary(M.halo(10 ** lm)) for lm in np.arange(11, 15.01, 0.25)])
    print(T.round(3).to_string(index=False))
    for kw in (dict(charge_frac=1.0), dict(gas_scale=0.7), dict(gas_scale=1.3)):
        print(kw, [round(M.summary(M.halo(10 ** l, **kw))["h/p@R500"], 2) for l in np.arange(11, 15.01, 0.25)])


def observed():
    G, A0, E = M.G, M.A0, M.E
    g = pd.read_csv(f"{D}/web/gastaldello07_table4.csv", comment="#")
    for _, x in g.iterrows():
        r = x.r_D_kpc
        mt = x.M_D_1e13 * 1e13
        mb = x.fgas_D * mt + x.LK_1e11 * 1e11 * 0.8
        b, h = G * mb / r ** 2 / A0, G * (mt - mb) / r ** 2 / A0
        p = E.pstar(np.array([b]))[0]
        print(x["name"], (b + h) / (b + p), h / p)
    xc = pd.read_csv(f"{D}/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv", comment="#")
    for _, x in xc.iterrows():
        for r, mt, fg in ((x.R500_Mpc * 1e3, x.Mtot500 * 1e14, x.fgas500), (x.R200_Mpc * 1e3, x.Mtot200 * 1e14, x.fgas200)):
            mb = (fg + 0.016) * mt
            b, h = G * mb / r ** 2 / A0, G * (mt - mb) / r ** 2 / A0
            p = E.pstar(np.array([b]))[0]
            print(x["name"], r, (b + h) / (b + p), h / p)


if __name__ == "__main__":
    halos()
    observed()
