"""Q4: observed dark mass as charge: h_obs/p at r_D (Gastaldello 07 groups) and R500, R200 (X-COP)."""
import numpy as np
import csv
from core import *

DATA = "/home/claude/depot_gkr/data/"


def read(path):
    with open(path) as f:
        rows = [l for l in f if not l.startswith("#")]
    return list(csv.DictReader(rows))


def hp(Mtot, Mb, r):
    b = G * Mb / (A0 * r**2)
    h = G * (Mtot - Mb) / (A0 * r**2)
    p = float(pstar(b)[0])
    return b, h, p


print("Gastaldello et al. 2007 groups (M_D in 1e13 Msun, r_D kpc, L_K in 1e11 Lsun); baryons = f_gas M_D + Y_K L_K")
gr = read(DATA + "web/gastaldello07_table4.csv")
print(f"{'name':>12} {'Delta':>5} {'r_D':>5} {'M_D':>6} | " + " | ".join(f"Y_K={y}: b      h      p   h/p  M/Ml" for y in (0.6, 0.8, 1.0)))
allhp = {0.6: [], 0.8: [], 1.0: []}
for g in gr:
    r = float(g["r_D_kpc"]); M = float(g["M_D_1e13"]) * 1e13
    fg = float(g["fgas_D"]); LK = float(g["LK_1e11"]) * 1e11
    s = f"{g['name']:>12} {g['Delta']:>5} {r:5.0f} {M/1e13:6.2f} | "
    parts = []
    for y in (0.6, 0.8, 1.0):
        Mb = fg * M + y * LK
        b, h, p = hp(M, Mb, r)
        allhp[y].append(h / p)
        parts.append(f"{b:.4f} {h:.4f} {p:.4f} {h/p:5.2f} {(b+h)/(b+p):5.2f}")
    print(s + " | ".join(parts))
for y in allhp:
    a = np.array(allhp[y])
    print(f"  Y_K={y}: h/p min {a.min():.2f}, median {np.median(a):.2f}, max {a.max():.2f}; all >1: {bool((a>1).all())}")

print("\nX-COP (Eckert+19): charge = M - M_gas - M_*, M_gas = f_gas * M_HSE, M_* = f* M")
xc = read(DATA + "astro/content/07_clusters_groups_xcop/xcop_eckert19.csv")
for which in ["Mtot", "MHSE"]:
    for fstar in (0.0, 0.015, 0.03):
        res5, res2, ml5, ml2 = [], [], [], []
        for c in xc:
            for D, R, res, ml in (("500", "R500_Mpc", res5, ml5), ("200", "R200_Mpc", res2, ml2)):
                r = float(c[R]) * 1000
                Mh = float(c["MHSE" + D]) * 1e14
                M = float(c[which + D]) * 1e14
                Mb = float(c["fgas" + D]) * Mh + fstar * M
                b, h, p = hp(M, Mb, r)
                res.append(h / p); ml.append((b + h) / (b + p))
        res5, res2, ml5, ml2 = map(np.array, (res5, res2, ml5, ml2))
        print(f"  {which}, f*={fstar}: h/p R500: min {res5.min():.2f} med {np.median(res5):.2f} max {res5.max():.2f} | "
              f"R200: min {res2.min():.2f} med {np.median(res2):.2f} max {res2.max():.2f} | "
              f"M/M_law R500 med {np.median(ml5):.2f} [{ml5.min():.2f}-{ml5.max():.2f}], R200 med {np.median(ml2):.2f} [{ml2.min():.2f}-{ml2.max():.2f}]")
print("\nX-COP per cluster (Mtot, f*=0.015):")
for c in xc:
    out = []
    for D, R in (("500", "R500_Mpc"), ("200", "R200_Mpc")):
        r = float(c[R]) * 1000; Mh = float(c["MHSE" + D]) * 1e14; M = float(c["Mtot" + D]) * 1e14
        Mb = float(c["fgas" + D]) * Mh + 0.015 * M
        b, h, p = hp(M, Mb, r)
        out.append(f"R{D}: b={b:.4f} h={h:.4f} p={p:.4f} h/p={h/p:.2f} M/Ml={(b+h)/(b+p):.2f}")
    print(f"  {c['name']:>8}  " + "  ".join(out))

print("\nIdentity check: M/M_law = (b+h)/(b+p) > 1  <=>  h > p (exact algebra).")
