"""SPARC loader and selection for V_1211 (independent code).
Selection: Q <= 2, Inc >= 30 deg, errV/Vobs < 0.1, R > 0, g_bar(nominal) > 0."""
import os
import numpy as np

SPARC_DIR = "/home/claude/depot_gkr/data/sparc"


def read_table1():
    gal = {}
    with open(os.path.join(SPARC_DIR, "SPARC_Lelli2016c.mrt")) as f:
        lines = f.read().splitlines()
    for ln in lines:
        f = ln.split()
        if len(f) < 18:
            continue
        try:
            name = f[0]; dist = float(f[2]); inc = float(f[5]); q = int(f[17])
            int(f[1])
        except ValueError:
            continue
        if not name:
            continue
        gal[name] = dict(Inc=inc, Q=q, D=dist)
    return gal


def load(ups_d=0.5, ups_b=0.7, verbose=True):
    t1 = read_table1()
    rows = []
    names = []
    for name in sorted(t1):
        meta = t1[name]
        if meta["Q"] > 2 or meta["Inc"] < 30:
            continue
        fn = os.path.join(SPARC_DIR, "rotmod", f"{name}_rotmod.dat")
        if not os.path.exists(fn):
            continue
        d = np.loadtxt(fn, comments="#")
        d = np.atleast_2d(d)
        R, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        ok = (R > 0) & (V > 0) & (eV / V < 0.1)
        gbar = (Vg * np.abs(Vg) + ups_d * Vd * np.abs(Vd) + ups_b * Vb * np.abs(Vb)) / np.where(R > 0, R, 1)
        ok &= gbar > 0
        if ok.sum() == 0:
            continue
        gi = len(names)
        names.append(name)
        for j in np.where(ok)[0]:
            rows.append((gi, R[j], V[j], eV[j], Vg[j], Vd[j], Vb[j]))
    a = np.array(rows)
    data = dict(gal=a[:, 0].astype(int), R=a[:, 1], V=a[:, 2], eV=a[:, 3],
                Vg=a[:, 4], Vd=a[:, 5], Vb=a[:, 6], names=names)
    if verbose:
        n_sel = sum(1 for n in t1 if t1[n]["Q"] <= 2 and t1[n]["Inc"] >= 30)
        print(f"SPARC: {len(t1)} galaxies in table; {n_sel} pass Q<=2 & Inc>=30; "
              f"{len(names)} keep >=1 point; {len(a)} points")
    return data


def gbar_of(data, ups_d, ups_b):
    return (data["Vg"] * np.abs(data["Vg"]) + ups_d * data["Vd"] * np.abs(data["Vd"])
            + ups_b * data["Vb"] * np.abs(data["Vb"])) / data["R"]
