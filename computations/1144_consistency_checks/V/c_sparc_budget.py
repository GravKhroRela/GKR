"""Dossier 1144 / V, point C: SPARC charge budget.
Domain charge (Kravtsov 2018 SHMR x1, x2; Dutton-Maccio 2014 c; charge = 0.84 NFW; wall at 12.55 rhobar)
versus phantom mass of the law at the last measured radius, M_ph = R^2 psi_ph(g_b)/G.
Baryons: Upsilon_d = 0.5, Upsilon_b = 0.7, gas x1 (rotmod Vgas already includes He)."""
import sys, glob, os
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
import numpy as np
from scipy.optimize import brentq
from core import G, law_q, RHOBAR
import halo as H

MRT = "/home/claude/depot_gkr/data/sparc/SPARC_Lelli2016c.mrt"
ROT = "/home/claude/depot_gkr/data/sparc/rotmod/"

def read_mrt():
    out = {}
    for line in open(MRT):
        p = line.split()
        if len(p) < 18: continue
        try:
            name = p[0]; L = float(p[7]); MHI = float(p[13]); Q = int(p[17]); float(p[1])
        except ValueError:
            continue
        out[name] = (L * 1e9, MHI * 1e9, Q)
    return out

def domain(Mb, fac):
    h = H.Halo.__new__(H.Halo)
    h.Mb = Mb; h.M200 = fac * H.M200_of_Mb(Mb); h.c = H.c200_DM14(h.M200)
    h.R200 = (3 * h.M200 / (4 * np.pi * 200 * H.RHOCRIT))**(1/3); h.rs = h.R200 / h.c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    h.rhos = h.M200 / (4 * np.pi * h.rs**3 * m(h.c)); h.a = 2.0 * (Mb / 1e10)**0.3
    h.Rw = brentq(lambda r: h.rho_c(r) - 12.55 * RHOBAR, h.rs, 100 * h.R200)
    h.Mc_tot = h.Mc(h.Rw)
    return h

tab = read_mrt()
rows = []
for f in sorted(glob.glob(ROT + "*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    d = np.loadtxt(f)
    R, Vg, Vd, Vb = d[-1, 0], d[-1, 3], d[-1, 4], d[-1, 5]
    Vbar2 = Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)
    gb = max(Vbar2, 1e-9) / R
    Mph = R**2 * law_q(np.array([gb]))[0] / G
    L, MHI, Q = tab[name]
    fb = Vb**2 / max(Vd**2 + Vb**2, 1e-9)            # bulge light fraction proxy
    Mb = (0.5 * (1 - fb) + 0.7 * fb) * L + 1.33 * MHI
    Mb_rot = max(Vbar2, 0) * R / G                   # enclosed baryons at R_last (alternative)
    res = [name, R, Mb, Mph]
    for fac in (1, 2):
        h = domain(Mb, fac)
        res += [h.Mc_tot, float(h.Mc(min(R, h.Rw)))]
    h1b = domain(max(Mb_rot, 1e6), 1)
    res += [h1b.Mc_tot, Q]
    rows.append(res)

N = len(rows)
names = [r[0] for r in rows]
A = np.array([r[1:] for r in rows], float)
R, Mb, Mph, Mt1, Mi1, Mt2, Mi2, Mt1r, Q = A.T
print(f"N galaxies = {N}")
for lab, M in [("x1 total domain charge", Mt1), ("x2 total domain charge", Mt2),
               ("x1 total, Mb from rotmod(<R_last)", Mt1r),
               ("x1 inherited charge inside R_last", Mi1), ("x2 inherited charge inside R_last", Mi2)]:
    ok = M >= Mph
    print(f"{lab:38s}: covered {ok.sum():3d}/{N}   (Q<=2: {(ok & (Q <= 2)).sum()}/{(Q <= 2).sum()})")
fail1 = [(names[i], R[i], Mph[i] / Mt1[i], Mph[i] / Mt2[i], Mb[i], int(Q[i])) for i in range(N) if Mt1[i] < Mph[i] or Mt2[i] < Mph[i]]
print("\nGalaxies not covered by x1 or x2 (name, R_last kpc, Mph/Mdom x1, Mph/Mdom x2, Mb, Q):")
for x in sorted(fail1, key=lambda t: -t[2]):
    print(f"  {x[0]:12s} {x[1]:6.1f} {x[2]:6.2f} {x[3]:6.2f} {x[4]:.2e} {x[5]}")
ratio = Mph / Mt1
print("\nMph/Mdom(x1) quantiles 50/90/97/100%:", np.round(np.quantile(ratio, [.5, .9, .97, 1.]), 3))
