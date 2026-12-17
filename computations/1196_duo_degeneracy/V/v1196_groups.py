"""V 1196 -- groups (Gastaldello 2007, Milgrom groups), X-COP clusters, dwarfs, generic NFW.

Run: python3 -I v1196_groups.py   (writes out/*.csv and out/groups_summary.json)
"""
import os
import sys
import csv
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v1196_common import (G, RHO_CRIT, nl3, m_crit, ZETA32, DATA, nfw_rho, nfw_mass,
                          nfw_from_Delta, nfw_rDelta, c200_DM14, mu)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
M0 = 2.0
FSTAR = 0.016
SQ2 = np.sqrt(2)


def read_csv(path):
    with open(path, encoding="utf-8") as f:
        lines = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(lines))


def write(name, rows):
    keys = list(rows[0].keys())
    with open(os.path.join(OUT, name), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.5g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


def at_r(r, rs, rhos, fdark):
    rho = nfw_rho(r, rs, rhos) * fdark
    Vc = np.sqrt(G * nfw_mass(r, rs, rhos) / r)
    return rho, Vc / SQ2


# ------------------------------------------------------------ Gastaldello groups
def gastaldello():
    rows = []
    for d in read_csv(os.path.join(DATA, "web", "gastaldello07_table4.csv")):
        Delta, c, rD, MD = float(d["Delta"]), float(d["c_D"]), float(d["r_D_kpc"]), float(d["M_D_1e13"]) * 1e13
        fg = float(d["fgas_D"])
        rs, rhos, rD_chk = nfw_from_Delta(MD, Delta, c)
        r500 = nfw_rDelta(rs, rhos, 500)
        r2500 = nfw_rDelta(rs, rhos, 2500)
        M500 = nfw_mass(r500, rs, rhos)
        fd = 1 - fg - FSTAR
        row = dict(name=d["name"], Delta=Delta, rD=rD, rD_check=rD_chk, M500=M500, r500=r500)
        for tag, r in [("rD", rD), ("r2500", r2500), ("r500", r500), ("0.1r500", 0.1 * r500)]:
            rho, sig = at_r(r, rs, rhos, fd)
            row["nl3_" + tag] = float(nl3(rho, sig, M0))
            row["mc_" + tag] = float(m_crit(row["nl3_" + tag], M0))
        rho, sig = at_r(rD, rs, rhos, fd)
        row["rho_rD"], row["sig_rD"] = float(rho), float(sig)
        # variant: f_star from central K luminosity (Upsilon_K = 1)
        fsK = float(d["LK_1e11"]) * 1e11 / nfw_mass(rD, rs, rhos)
        row["fstarK"] = fsK
        row["nl3_rD_fsK"] = float(nl3(nfw_rho(rD, rs, rhos) * (1 - fg - fsK), sig, M0))
        # variant: sigma = V_c (not V_c/sqrt2)
        row["nl3_rD_sigVc"] = row["nl3_rD"] / SQ2**3
        row["cls"] = "non-polarise (M500>1.7e13)" if M500 > 1.7e13 else "intermediaire (<1.7e13)"
        rows.append(row)
    write("groups_gastaldello.csv", rows)
    return rows


# ------------------------------------------------------------ Milgrom groups
def milgrom():
    rows = []
    for d in read_csv(os.path.join(DATA, "astro", "content", "07_clusters_groups_xcop",
                                   "author_milgrom10_groups.csv")):
        s, R = float(d["sigma_obs_kms"]), float(d["R_proj_kpc"])
        Ms, Md = 10 ** float(d["log10_Mstar"]), 10 ** float(d["log10_Mdyn"])
        fg = float(d["f_gas"])
        fd = 1 - fg - Ms / Md
        rho_mean = Md / (4 / 3 * np.pi * R**3) * fd
        rho_sis = s**2 / (2 * np.pi * G * R**2) * fd  # local density of an SIS with this sigma
        Vc = np.sqrt(G * Md / R)
        row = dict(name=d["name"], Mdyn=Md, sigma=s, R=R, sigma_MOND=float(d["sigma_MOND_kms"]),
                   excess=bool(s > float(d["sigma_MOND_kms"])),
                   Mdyn_over_s2R=Md / (s**2 * R / G))
        row["nl3_mean"] = float(nl3(rho_mean, s, M0))
        row["nl3_mean_sigVc"] = float(nl3(rho_mean, Vc / SQ2, M0))
        row["nl3_sis"] = float(nl3(rho_sis, s, M0))
        for k in ["nl3_mean", "nl3_mean_sigVc", "nl3_sis"]:
            row["mc_" + k[4:]] = float(m_crit(row[k], M0))
        rows.append(row)
    write("groups_milgrom.csv", rows)
    return rows


# ------------------------------------------------------------ X-COP clusters
def xcop():
    rows = []
    for d in read_csv(os.path.join(DATA, "astro", "content", "07_clusters_groups_xcop", "xcop_eckert19.csv")):
        c, R200, R500 = float(d["c200"]), float(d["R200_Mpc"]) * 1e3, float(d["R500_Mpc"]) * 1e3
        M200 = 200 * RHO_CRIT * 4 / 3 * np.pi * R200**3
        rs = R200 / c
        rhos = M200 / (4 * np.pi * rs**3 * mu(c))
        row = dict(name=d["name"], M200_fromR=M200, MHSE200=float(d["MHSE200"]) * 1e14,
                   M500=float(d["MHSE500"]) * 1e14, M500_nfw=nfw_mass(R500, rs, rhos))
        for tag, r, fg in [("0.1R500", 0.1 * R500, float(d["fgas500"])),
                           ("R500", R500, float(d["fgas500"])),
                           ("R200", R200, float(d["fgas200"]))]:
            rho, sig = at_r(r, rs, rhos, 1 - fg - FSTAR)
            row["nl3_" + tag] = float(nl3(rho, sig, M0))
            row["mc_" + tag] = float(m_crit(row["nl3_" + tag], M0))
            row["sig_" + tag] = float(sig)
            row["rho_" + tag] = float(rho)
        rows.append(row)
    write("clusters_xcop.csv", rows)
    return rows


# ------------------------------------------------------------ dwarfs (Wolf et al.)
def dwarfs(fname, col_r, tag):
    rows = []
    for d in read_csv(os.path.join(DATA, "astro", fname)):
        Re = float(d[col_r]) / 1e3
        s = float(d["sig"])
        r12 = 4 * Re / 3
        M12 = 3 * s**2 * r12 / G
        rho = M12 / (4 / 3 * np.pi * r12**3)
        Mst = 10 ** float(d["logMs"]) / 2
        rho_d = max(M12 - Mst, 0) / (4 / 3 * np.pi * r12**3)
        row = dict(name=d["nom"], kind=tag, r12_pc=r12 * 1e3, sigma=s, M12=M12, rho=rho)
        row["nl3"] = float(nl3(rho, s, M0))
        row["mc"] = float(m_crit(row["nl3"], M0))
        row["nl3_darkonly"] = float(nl3(rho_d, s, M0)) if rho_d > 0 else float("nan")
        row["nl3_sigVc"] = float(nl3(rho, np.sqrt(3) * s / SQ2, M0))  # V_c(r12)=sqrt(3) sigma
        rows.append(row)
    return rows


# ------------------------------------------------------------ generic NFW (DM14) vs M500
def generic():
    out = []
    for lM200 in np.arange(11.0, 15.61, 0.05):
        M200 = 10**lM200
        c = c200_DM14(M200)
        rs, rhos, r200 = nfw_from_Delta(M200, 200, c)
        r500 = nfw_rDelta(rs, rhos, 500)
        M500 = nfw_mass(r500, rs, rhos)
        row = dict(M200=M200, M500=M500, c200=c, r500=r500)
        for tag, r in [("0.1r500", 0.1 * r500), ("r500", r500), ("r200", r200)]:
            rho, sig = at_r(r, rs, rhos, 1 - 0.157)  # cosmic baryon fraction removed (V's choice)
            row["nl3_" + tag] = float(nl3(rho, sig, M0))
            row["mc_" + tag] = float(m_crit(row["nl3_" + tag], M0))
        out.append(row)
    write("generic_nfw.csv", out)
    return out


def transition_M500(gen, tag, m):
    """M500 where n lambda^3 (at radius tag) = 2.612 for boson mass m."""
    lM = np.log10([g["M500"] for g in gen])
    lq = np.log10([g["nl3_" + tag] * (M0 / m) ** 4 for g in gen])
    # n lambda^3 decreases with mass
    if lq[-1] > np.log10(ZETA32) or lq[0] < np.log10(ZETA32):
        return float("nan")
    return float(10 ** np.interp(np.log10(ZETA32), lq[::-1], lM[::-1]))


def main():
    ga, mi, xc = gastaldello(), milgrom(), xcop()
    dw = dwarfs("dsph_847.csv", "rh_sph", "satellite")
    iso = []
    for d in read_csv(os.path.join(DATA, "astro", "isolated_855.csv")):
        d["sig"] = d["sig"]
    iso = dwarfs("isolated_855.csv", "rh", "isolee")
    write("dwarfs.csv", dw + iso)
    gen = generic()

    summ = {}
    npol_g = [g for g in ga if g["M500"] > 1.7e13]
    for tag in ["rD", "r2500", "r500", "0.1r500"]:
        v = sorted(npol_g, key=lambda g: -g["mc_" + tag])
        summ["gast_mmin_" + tag] = [(g["name"], round(g["mc_" + tag], 3), round(g["nl3_" + tag], 3)) for g in v[:3]]
    for tag in ["mean", "mean_sigVc", "sis"]:
        v = sorted(mi, key=lambda g: -g["mc_" + tag])
        summ["milg_mmin_" + tag] = [(g["name"], round(g["mc_" + tag], 3), round(g["nl3_" + tag], 3)) for g in v[:3]]
        vx = sorted([g for g in mi if g["excess"]], key=lambda g: -g["mc_" + tag])
        summ["milg_excess_mmin_" + tag] = [(g["name"], round(g["mc_" + tag], 3)) for g in vx[:2]]
    for tag in ["0.1R500", "R500", "R200"]:
        v = sorted(xc, key=lambda g: -g["mc_" + tag])
        summ["xcop_mmin_" + tag] = [(g["name"], round(g["mc_" + tag], 3), round(g["nl3_" + tag], 3)) for g in v[:3]]
    for tag in ["0.1r500", "r500", "r200"]:
        summ["transition_M500_" + tag] = {m: transition_M500(gen, tag, m) for m in [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]}
    summ["dwarf_min_mc"] = min((d["mc"], d["name"]) for d in dw + iso)
    json.dump(summ, open(os.path.join(OUT, "groups_summary.json"), "w"), indent=1, default=str)
    for k, v in summ.items():
        print(k, v)


if __name__ == "__main__":
    main()
