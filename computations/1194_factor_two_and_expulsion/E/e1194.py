"""Dossier 1194 / E.

Q1-Q3: reduced density of the 'minimum collectif' note,
  E = 72[F_A(y) - F_A(0) + (z-y)^2/2 - n z/12 + c q y/12],  g = 6 z,
  F_A(y) - F_A(0) = y^2/2 - (A/9)[I(y) - I(0)],  I(y) = [(1+9y^2)^{3/2} - |3y|^3]/3.
Q4: SPARC with rule g = g_b + max(p*, g_c/2), three halo-mass prescriptions.
Q5: groups and clusters with the factor 2.
"""
import os
import sys
import numpy as np

sys.path.insert(0, "/home/claude/gkr/dossier_1193/E")
import e1193  # noqa: E402
from e1193 import read_master, read_rot, pstar, moster_mstar, nfw_mass, halo_from_mstar, G, A0, RHOC, UD, UB  # noqa: E402


def algebra(n=0.7, q=0.3, c=1.0):
    """Quadratic case A = 0: stationarity is linear in (y, z). Hand result, checked numerically.
    No coupling:  y - (z - y) = 0, (z - y) - n/12 = 0  =>  y = n/12, z = n/6, g = 6z = n, relay 2a = 6y = n/2.
    Coupling c:   2y - z + c q/12 = 0, z = y + n/12   =>  y = (n - c q)/12, g = 6z = n - c q/2 = b + (1 - c/2) q.
    """
    out = {}
    M = np.array([[2.0, -1.0], [-1.0, 1.0]])
    y, z = np.linalg.solve(M, [0.0, n / 12])
    out["A0_nocoupling_g_over_n"] = 6 * z / n
    out["A0_nocoupling_relay_over_n"] = 6 * y / n
    y, z = np.linalg.solve(M, [-c * q / 12, n / 12])
    out["A0_coupling_g"] = 6 * z
    out["A0_coupling_expected_b_plus_q_over_2"] = (n - q) + q / 2
    return out


def g_of_A(b, q, A, c=1.0):
    """Total field for given contrast A (reduced model, weak-field units a0)."""
    from scipy.optimize import brentq
    neff = b + (1 - c) * q
    if neff <= 0:
        a = 0.0
    else:
        f = lambda a: 4 * a * (1 - A * (np.sqrt(1 + a * a) - a)) - neff
        a = brentq(f, 0, neff + 10)
    return 2 * a + (b + q) / 2


def sparc(variant):
    master = read_master()
    sel = [n for n, m in master.items() if m["Q"] <= 2 and m["inc"] >= 30
           and os.path.exists(f"{e1193.DATA}/rotmod/{n}_rotmod.dat")]
    rows = []
    for name in sorted(sel):
        m = master[name]
        d = read_rot(name)
        vb2 = d["vg"] * abs(d["vg"]) + UD * d["vd"] * abs(d["vd"]) + UB * d["vb"] * abs(d["vb"])
        k = vb2 > 0
        d = {kk: v[k] for kk, v in d.items()}
        vb2 = vb2[k]
        r = d["r"]
        gb = vb2 / r
        ps = pstar(gb)
        vlaw = np.sqrt(vb2 + ps * r)
        lbul = d["vb"][-1] ** 2 * r[-1] / G
        ms = UD * max(m["L36"] - lbul, 0) + UB * lbul
        mb = ms + 1.33 * m["MHI"]
        if variant == "moster":
            m200 = halo_from_mstar(max(ms, 1e6))
        elif variant == "capped":
            m200 = min(halo_from_mstar(max(ms, 1e6)), max(ms, 1e6) / 0.0351)
        else:  # V200 = Vflat
            vf = m["Vflat"] if m["Vflat"] > 0 else d["v"][-1]
            # V200^2 = G M200 / R200, R200 = (3 M200 / (4 pi 200 rhoc))^(1/3)
            m200 = (vf ** 2 / G) ** 1.5 / np.sqrt(4 * np.pi * 200 * RHOC / 3)
        gc = G * nfw_mass(r, m200)[0] / r ** 2
        v = np.sqrt(vb2 + np.maximum(ps, gc / 2) * r)
        rows.append(dict(name=name, mb=mb, ms=ms, m200=m200, dev=(v / vlaw - 1).max(),
                         vlast_rule=v[-1], vlast_law=vlaw[-1], vlast_obs=d["v"][-1]))
    return rows


def cluster(m200, fg_scale=1.0):
    r200 = (3 * m200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
    rr = np.logspace(-1, np.log10(r200), 3000)
    mr = nfw_mass(rr, m200)[0]
    r500 = rr[np.argmin(abs(mr / (4 / 3 * np.pi * rr ** 3) - 500 * RHOC))]
    m500 = nfw_mass(r500, m200)[0]
    fg = fg_scale * 0.125 * (m500 / 1e15) ** 0.135
    mgas = fg * m500
    a = 0.015 * r200
    mst = moster_mstar(m200) * r500 ** 2 / (r500 + a) ** 2
    gb = G * (mgas + mst) / r500 ** 2
    ps = pstar(np.array([gb]))[0]
    gc = G * m500 / r500 ** 2
    g_rule = gb + max(ps, gc / 2)
    g_law = gb + ps
    g_lcdm = gb + gc
    return dict(m200=m200, r500=r500, fgas=fg,
                rule_over_lcdm=g_rule / g_lcdm, rule_over_law=g_rule / g_law,
                excess_over_gas=max(0, gc / 2 - ps) * r500 ** 2 / G / mgas)
