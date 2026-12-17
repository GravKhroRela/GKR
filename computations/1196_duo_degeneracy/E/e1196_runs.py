"""Dossier 1196 / E: runs quoted in ANALYTIQUE.md (executed in the shared compute kernel, 17 Dec 2026)."""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/claude/gkr/dossier_1196/E")
import e1196 as E  # noqa: E402

D = E.DATA


def run():
    for dil in (1.0, 2.0):
        S = E.sparc_rows(dil)
        S.to_csv(f"/home/claude/gkr/dossier_1196/E/e1196_sparc_D{int(dil)}.csv", index=False)
        for col in ("data_min", "nfw_min"):
            s = S[col].dropna()
            print(dil, col, s.min(), S.loc[s.idxmin(), "name"], E.m_threshold(s.min()))
    g = pd.read_csv(f"{D}/web/gastaldello07_table4.csv", comment="#")
    for _, x in g.iterrows():
        rho, M = E.nfw_rho(np.array([x.r_D_kpc]), x.M_D_1e13 * 1e13, x.c_D, x.Delta)
        sig = np.sqrt(E.G * M[0] / x.r_D_kpc) / np.sqrt(2)
        dd = E.nl3(rho[0] * (1 - x.fgas_D - 0.016), sig)
        print(x["name"], dd, E.m_threshold(dd))
    mg = pd.read_csv(f"{D}/astro/content/07_clusters_groups_xcop/author_milgrom10_groups.csv")
    md = 10 ** mg.log10_Mdyn * (1 - mg.f_gas) - 10 ** mg.log10_Mstar
    dd = E.nl3(md / (4 / 3 * np.pi * mg.R_proj_kpc ** 3), mg.sigma_obs_kms)
    print(list(zip(mg.name, dd, E.m_threshold(dd))))
    xc = pd.read_csv(f"{D}/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv", comment="#")
    for _, x in xc.iterrows():
        for r in (0.1 * x.R500_Mpc * 1e3, x.R500_Mpc * 1e3, x.R200_Mpc * 1e3):
            rho, M = E.nfw_rho(np.array([r]), x.Mtot200 * 1e14, x.c200)
            sig = np.sqrt(E.G * M[0] / r) / np.sqrt(2)
            print(x["name"], r, E.nl3(rho[0] * (1 - x.fgas500 - 0.016), sig))
    for f in ("astro/dsph_847.csv", "astro/isolated_855.csv"):
        dw = pd.read_csv(f"{D}/{f}", comment="#")
        rcol = "rh_sph" if "rh_sph" in dw.columns else "rh"
        r12 = 4 / 3 * dw[rcol].astype(float) / 1000
        s = dw["sig"].astype(float)
        print(f, np.nanmin(E.nl3((3 * s ** 2 * r12 / E.G) / (4 / 3 * np.pi * r12 ** 3), s)))


if __name__ == "__main__":
    run()
