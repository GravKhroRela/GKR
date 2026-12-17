"""Dossier 1197 / E: phase thresholds in the new architecture (charge in free fall, rotors carry the law).

Halo model: NFW charge (Dutton & Maccio c200), Moster stars (Hernquist a = 0.015 R200), hot gas for M500 > 3e12.
Open where h < p and rho_c > rho_coex (latent heat beats expansion penalty) and h < 1; field b + p there, b + h elsewhere.
"""
import sys
import numpy as np

sys.path.insert(0, "/home/claude/gkr/dossier_1195/E")
import e1195 as E  # noqa: E402
from e1193 import moster_mstar  # noqa: E402

G, A0 = E.G, E.A0
RHOC = 136.0
RHO_MEAN_C = 0.26 * RHOC
RHO_COEX = 12.6 * RHO_MEAN_C
FB = 0.157


def halo(m200, charge_frac=1 - FB, gas_scale=1.0):
    c = 10 ** (0.905 - 0.101 * np.log10(m200 / (1e12 / 0.7)))
    r200 = (3 * m200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
    rs = r200 / c
    f = lambda x: np.log(1 + x) - x / (1 + x)
    rhos = m200 / (4 * np.pi * rs ** 3 * f(c))
    rr = np.logspace(-1, np.log10(r200), 4000)
    mr = m200 * f(rr / rs) / f(c)
    r500 = rr[np.argmin(abs(mr / (4 / 3 * np.pi * rr ** 3) - 500 * RHOC))]
    m500 = m200 * f(r500 / rs) / f(c)
    ms = moster_mstar(m200)
    a = 0.015 * r200
    fg = gas_scale * 0.125 * (m500 / 1e15) ** 0.135 if m500 > 3e12 else 0.0
    rc = 0.1 * r500
    shape = lambda x: x - np.arctan(x)

    def profiles(r):
        r = np.asarray(r, float)
        mc = charge_frac * m200 * f(r / rs) / f(c)
        rho_c = charge_frac * rhos / ((r / rs) * (1 + r / rs) ** 2)
        mst = ms * r ** 2 / (r + a) ** 2
        mg = fg * m500 * shape(r / rc) / shape(r500 / rc) if fg > 0 else 0 * r
        b = G * (mst + mg) / r ** 2 / A0
        h = G * mc / r ** 2 / A0
        return b, h, rho_c
    return dict(m200=m200, m500=m500, r200=r200, r500=r500, c=c, fgas=fg, prof=profiles)


def summary(H):
    r = np.logspace(-1, np.log10(3 * H["r200"]), 3000)
    b, h, rho = H["prof"](r)
    p = E.pstar(b)
    opn = (h < p) & (rho > RHO_COEX) & (h < 1)
    out = dict(m200=H["m200"], m500=H["m500"])
    for lab, x in (("0.1R500", 0.1 * H["r500"]), ("R500", H["r500"]), ("R200", H["r200"])):
        bb, hh, rr_ = H["prof"](np.array([x]))
        pp = E.pstar(bb)
        o = (hh < pp) & (rr_ > RHO_COEX) & (hh < 1)
        g_pred = np.where(o, bb + pp, bb + hh)
        out[f"h/p@{lab}"] = float(hh[0] / pp[0])
        out[f"Mpred/Mlaw@{lab}"] = float(g_pred[0] / (bb[0] + pp[0]))
        out[f"open@{lab}"] = bool(o[0])
    ir = np.where(rho > RHO_COEX)[0]
    out["r_coex/R200"] = r[ir[-1]] / H["r200"] if len(ir) else 0.0
    out["open_fraction_inside_R500"] = float(opn[r <= H["r500"]].mean())
    return out
