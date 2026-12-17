"""Dossier 1193 / E, Q1: complement rule g = g_b + max(p*(g_b), g_c) on SPARC.

Charge = NFW halo predicted from stellar mass (Moster+2013 SHMR, Dutton & Maccio 2014 c-M), diluted by D.
Units: kpc, km/s, Msun.
"""
import os
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6  # (km/s)^2/kpc
RHOC = 136.0
H = 0.7
DATA = "/home/claude/depot_gkr/data/sparc"
UD, UB = 0.5, 0.7


def read_master():
    rows = {}
    for ln in open(f"{DATA}/SPARC_Lelli2016c.mrt").read().splitlines():
        t = ln.split()
        if len(t) < 18:
            continue
        try:
            name = t[0]; inc = float(t[5]); L36 = float(t[7]); MHI = float(t[13]); Vf = float(t[15]); Q = int(t[17])
        except ValueError:
            continue
        rows[name] = dict(inc=inc, L36=L36 * 1e9, MHI=MHI * 1e9, Vflat=Vf, Q=Q)
    return rows


def read_rot(name):
    a = np.loadtxt(f"{DATA}/rotmod/{name}_rotmod.dat", comments="#")
    return dict(r=a[:, 0], v=a[:, 1], e=a[:, 2], vg=a[:, 3], vd=a[:, 4], vb=a[:, 5])


def vp(p):
    return 2 * p * ((1 - p / A0) ** -0.5 - 1)


def pstar(gb):
    out = np.zeros_like(gb)
    for i, g in enumerate(gb):
        if g > 0:
            out[i] = brentq(lambda p: vp(p) - g, 0.0, A0 * (1 - 1e-15))
    return out


def moster_mstar(m200):
    m1, n, beta, gamma = 10 ** 11.590, 0.0351, 1.376, 0.608
    return m200 * 2 * n / ((m200 / m1) ** -beta + (m200 / m1) ** gamma)


def halo_from_mstar(mstar):
    return 10 ** brentq(lambda lm: np.log10(moster_mstar(10 ** lm)) - np.log10(mstar), 8.0, 16.0)


def nfw_mass(r, m200):
    c = 10 ** (0.905 - 0.101 * np.log10(m200 / (1e12 / H)))
    r200 = (3 * m200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
    rs = r200 / c
    f = lambda x: np.log(1 + x) - x / (1 + x)
    return m200 * f(r / rs) / f(c), c, r200


def galaxy(name, m, d, dil_list=(1.0, 1.5, 2.0, 3.0)):
    keep = (d["vg"] * np.abs(d["vg"]) + UD * d["vd"] * np.abs(d["vd"]) + UB * d["vb"] * np.abs(d["vb"])) > 0
    d = {k: v[keep] for k, v in d.items()}
    r = d["r"]
    vb2 = d["vg"] * np.abs(d["vg"]) + UD * d["vd"] * np.abs(d["vd"]) + UB * d["vb"] * np.abs(d["vb"])
    gb = np.clip(vb2, 0, None) / r
    ps = pstar(gb)
    vlaw = np.sqrt(np.clip(vb2 + ps * r, 0, None))
    lbul = d["vb"][-1] ** 2 * r[-1] / G
    mstar = UD * max(m["L36"] - lbul, 0.0) + UB * lbul
    m200 = halo_from_mstar(max(mstar, 1e6))
    mh, c, r200 = nfw_mass(r, m200)
    gc = G * mh / r ** 2
    res = dict(name=name, mstar=mstar, m200=m200, c=c, N=len(r))
    chi_law = np.sum((vlaw - d["v"]) ** 2 / d["e"] ** 2)
    res["chi2n_law"] = chi_law / len(r)
    for D in dil_list:
        vr = np.sqrt(np.clip(vb2 + np.maximum(ps, gc / D) * r, 0, None))
        dev = vr / vlaw - 1
        res[f"dev_{D}"] = dev.max()
        res[f"dchi2n_{D}"] = (np.sum((vr - d["v"]) ** 2 / d["e"] ** 2) - chi_law) / len(r)
        res[f"lastdev_{D}"] = dev[-1]
    ratio = gc / np.where(ps > 0, ps, np.inf)
    # minimal dilution so that rule within 5% of law everywhere
    lo, hi = 0.01, 1e3
    def ok(D):
        vr = np.sqrt(np.clip(vb2 + np.maximum(ps, gc / D) * r, 0, None))
        return np.all(vr / vlaw - 1 <= 0.05)
    if ok(lo):
        res["Dmin"] = lo
    else:
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            lo, hi = (lo, mid) if ok(mid) else (mid, hi)
        res["Dmin"] = hi
    res["max_ratio"] = ratio.max()
    return res


def run():
    master = read_master()
    sel = [n for n, m in master.items() if m["Q"] <= 2 and m["inc"] >= 30 and os.path.exists(f"{DATA}/rotmod/{n}_rotmod.dat")]
    return [galaxy(n, master[n], read_rot(n)) for n in sorted(sel)]


if __name__ == "__main__":
    import pandas as pd
    df = pd.DataFrame(run())
    df.to_csv("e1193_sparc.csv", index=False)
    print(len(df))
