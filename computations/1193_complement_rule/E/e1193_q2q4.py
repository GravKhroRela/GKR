"""Dossier 1193 / E, Q2-Q4 (run in the shared compute kernel, 17 Dec 2026; numbers in ANALYTIQUE.md).

Q2: where the charge (NFW, Moster SHMR, Dutton-Maccio c) exceeds the law supplement p*, halos 1e10-1e15.
    Baryons: stars (Hernquist a = 0.015 R200) + hot gas for M500 > 3e12 (beta = 2/3, r_c = 0.1 R500,
    f_gas,500 = 0.125 (M500/1e15)^0.135, posed, range x0.7-x1.3).
Q3: linear regime, g_i = (3/2) Omega_i(z) H(z)^2 delta_i / k, ratio sqrt(a0 g_b)/g_c.
Q4: circular speed 100-1000 kpc with and without a wall at 450 kpc.
"""
import numpy as np
from e1193 import pstar, moster_mstar, nfw_mass, halo_from_mstar, G, A0, RHOC


def relay(m200, fg_scale=1.0):
    r200 = (3 * m200 / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
    r = np.logspace(-1, np.log10(r200), 400)
    mh = nfw_mass(r, m200)[0]
    ms = moster_mstar(m200)
    a = 0.015 * r200
    mst = ms * r ** 2 / (r + a) ** 2
    rr = np.logspace(-1, np.log10(r200), 2000)
    mr = nfw_mass(rr, m200)[0]
    r500 = rr[np.argmin(abs(mr / (4 / 3 * np.pi * rr ** 3) - 500 * RHOC))]
    m500 = nfw_mass(r500, m200)[0]
    mg = np.zeros_like(r)
    fg = 0.0
    if m500 > 3e12:
        fg = fg_scale * 0.125 * (m500 / 1e15) ** 0.135
        rc = 0.1 * r500
        shape = lambda x: x - np.arctan(x)
        mg = fg * m500 * shape(r / rc) / shape(r500 / rc)
    gb = G * (mst + mg) / r ** 2
    ps = pstar(gb)
    gc = G * mh / r ** 2
    i = np.argmin(abs(r - r500))
    over = gc > ps
    return dict(m200=m200, m500=m500, r500=r500, fgas=fg,
                r_cross=r[np.argmax(over)] if over.any() else np.nan,
                ratio500=gc[i] / ps[i])


def linear_ratio(z, lam_com_kpc, dc, db, h0=67.7e-3, om=0.31, ob=0.049, zeq=3400):
    hz = h0 * np.sqrt(om * (1 + z) ** 3 * (1 + (1 + z) / (1 + zeq)) + 0.69)
    omz = om * (1 + z) ** 3 * (1 + (1 + z) / (1 + zeq)) * h0 ** 2 / hz ** 2
    k = 2 * np.pi * (1 + z) / lam_com_kpc
    fac = 1.5 * hz ** 2 / k
    gc = fac * omz * (om - ob) / om * dc
    gb = fac * omz * ob / om * db
    return gc, gb, np.sqrt(A0 * gb) / gc


def beyond(ms, wall=None, radii=(100, 200, 300, 450, 600, 800, 1000)):
    m200 = halo_from_mstar(ms)
    out = []
    for r in radii:
        mh = nfw_mass(np.array([r]), m200)[0][0]
        gb = G * ms / r ** 2
        ps = pstar(np.array([gb]))[0]
        gc = G * mh / r ** 2
        g = gb + (max(ps, gc) if (wall is None or r <= wall) else gc)
        out.append(np.sqrt(g * r))
    return m200, out
