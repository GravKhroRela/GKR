"""Dossier 1196 / E: Bose degeneracy n lambda^3 of a boson of mass m (the six-rotor duo) across systems.

n lambda^3 = (rho/m) * (h / (sqrt(2 pi) m sigma))^3, threshold 2.612. Scales as m^-4.
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/claude/gkr/dossier_1193/E")
import e1193  # noqa: E402
from e1193 import read_master, read_rot, halo_from_mstar, nfw_mass, G, UD, UB  # noqa: E402

DATA = "/home/claude/depot_gkr/data"
HP, EV, C, MSUN, KPC = 6.62607e-34, 1.602177e-19, 2.998e8, 1.989e30, 3.0857e19
RHOC = 136.0
THR = 2.612


def nl3(rho_msun_kpc3, sigma_kms, m_ev=2.0):
    m = m_ev * EV / C ** 2
    n = rho_msun_kpc3 * MSUN / KPC ** 3 / m
    lam = HP / (np.sqrt(2 * np.pi) * m * sigma_kms * 1e3)
    return n * lam ** 3


def m_threshold(d_at_2ev):
    """mass (eV) at which a system with n l^3 = d at 2 eV reaches the threshold (d m^-4 scaling)."""
    return 2.0 * (d_at_2ev / THR) ** 0.25


def nfw_rho(r, m200, c200, delta=200):
    rD = (3 * m200 / (4 * np.pi * delta * RHOC)) ** (1 / 3)
    rs = rD / c200
    f = lambda x: np.log(1 + x) - x / (1 + x)
    rhos = m200 / (4 * np.pi * rs ** 3 * f(c200))
    x = r / rs
    return rhos / (x * (1 + x) ** 2), m200 * f(x) / f(c200)


def sparc_rows(dilution=1.0):
    master = read_master()
    sel = [n for n, m in master.items() if m["Q"] <= 2 and m["inc"] >= 30
           and os.path.exists(f"{e1193.DATA}/rotmod/{n}_rotmod.dat")]
    rows = []
    for name in sorted(sel):
        d = read_rot(name)
        m = master[name]
        vb2 = d["vg"] * abs(d["vg"]) + UD * d["vd"] * abs(d["vd"]) + UB * d["vb"] * abs(d["vb"])
        r, v = d["r"], d["v"]
        md = r * (v ** 2 - vb2) / G
        ok = md > 0
        dens, sig = [], []
        if ok.sum() >= 3:
            lr, lm = np.log(r[ok]), np.log(md[ok])
            k = 5 if ok.sum() >= 7 else 3
            ker = np.ones(k) / k
            lms = np.convolve(np.pad(lm, (k // 2, k // 2), mode="edge"), ker, mode="valid")
            slope = np.gradient(lms, lr)
            rho = np.exp(lms) * slope / (4 * np.pi * r[ok] ** 3)
            good = rho > 0
            dens = rho[good] / dilution
            sig = v[ok][good] / np.sqrt(2)
        lbul = d["vb"][-1] ** 2 * r[-1] / G
        ms = UD * max(m["L36"] - lbul, 0) + UB * lbul
        m200 = min(halo_from_mstar(max(ms, 1e6)), max(ms, 1e6) / 0.0351)
        c200 = 10 ** (0.905 - 0.101 * np.log10(m200 / (1e12 / 0.7)))
        rho_n, mn = nfw_rho(r, m200, c200)
        vc = np.sqrt(G * (mn + np.clip(vb2, 0, None) * r / G) / r)
        dn = nl3(rho_n / dilution, vc / np.sqrt(2))
        row = dict(name=name, ms=ms, nfw_min=dn.min(), nfw_last=dn[-1])
        if len(dens):
            dd = nl3(dens, sig)
            row.update(data_min=dd.min(), data_last=dd[-1], npts=len(dd))
        rows.append(row)
    return pd.DataFrame(rows)
