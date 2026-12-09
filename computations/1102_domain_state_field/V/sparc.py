"""SPARC objects for Q2-Q3: charge from the law, edge at rho = 12.55 rhobar_c."""
import sys, glob, os; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *

SP = "/home/claude/depot_gkr/data/sparc"

def table():
    T = {}
    with open(SP + "/SPARC_Lelli2016c.mrt") as f:
        lines = f.readlines()
    for l in lines[98:]:
        p = l.split()
        if len(p) < 18:
            continue
        try:
            T[p[0]] = dict(Vf=float(p[15]), Q=int(p[17]), L=float(p[7]))
        except ValueError:
            pass
    return T

def rotmod(name):
    d = np.loadtxt(f"{SP}/rotmod/{name}_rotmod.dat")
    return d

def make(name, info, mode="obs", n=700, relaxed=False, Yd=0.5, Yb=0.7, thr=12.55):
    d = rotmod(name)
    rr, Vo, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    Vbar2 = Vg * np.abs(Vg) + Yd * Vd * np.abs(Vd) + Yb * Vb * np.abs(Vb)
    Vf = info["Vf"] if info["Vf"] > 0 else np.median(Vo[-3:])
    if mode == "obs":
        Mc = rr * (Vo**2 - Vbar2) / G
    else:  # smooth: phantom mass predicted by the law from baryons
        gN = np.maximum(Vbar2, 0) / rr
        Mc = rr**2 * law_q(gN) / G
    Mc = np.maximum.accumulate(np.maximum(Mc, 0))
    rl = rr[-1]
    R = max(Vf / np.sqrt(FOURPIG * thr * RHOBAR), 1.5 * rl)
    r = np.concatenate([[0.0], np.geomspace(0.05 * rr[0], R, n)])
    M = np.interp(r, rr, Mc)
    inner = r < rr[0]
    M[inner] = Mc[0] * (r[inner] / rr[0])**3
    out = r > rl
    # isothermal continuation at V_f; make sure no jump downwards
    M[out] = Mc[-1] + Vf**2 * (r[out] - rl) / G
    dM = np.diff(M) / np.diff(r)
    rm = 0.5 * (r[1:] + r[:-1])
    rhoe = dM / (4 * np.pi * rm**2)
    rho = np.zeros_like(r)
    rho[1:-1] = 0.5 * (rhoe[1:] + rhoe[:-1]); rho[0] = rhoe[0]; rho[-1] = rhoe[-1]
    q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
    o = Obj(r, rho, q, name, relaxed)
    o.robs = rr; o.R = R; o.Vf = Vf
    return o

def lam_profile(o, K):
    f, u = o.minimise(K)
    uu = np.append(u, 0.0)
    lam = np.sin(np.pi * uu / 2)**2
    return f, np.interp(o.robs, o.r, lam), o.r, lam

def galaxies(qmax=2):
    T = table()
    names = sorted(n for n in T if T[n]["Q"] <= qmax and os.path.exists(f"{SP}/rotmod/{n}_rotmod.dat"))
    return T, names
