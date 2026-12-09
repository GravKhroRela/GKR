"""Window machinery shared by Q1-Q3."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from prof import *
D16 = read_table()
SP = np.loadtxt("/home/claude/gkr/dossier_1103/V/out_sparc_ks_q2.txt", usecols=4)
SPN = np.loadtxt("/home/claude/gkr/dossier_1103/V/out_sparc_ks_q2.txt", usecols=0, dtype=str)

def ksp_all(mode="read", Vh=200.0, fac=2.0, n=500, pert=None):
    """pert: dict name -> (rho150, M200, rp) overrides."""
    out = {}
    for d in D16:
        rho150, M200, rp = d["rho150"], d["M200"], d.get("rp")
        if pert and d["name"] in pert:
            rho150, M200, rp = pert[d["name"]]
        p = profile(d, mode, rho150, M200)
        if p is None:
            out[d["name"]] = np.nan; continue
        R = jacobi_R(p, rp, Vh, fac) if d["type"] == "dSph" else edge_R(p)
        out[d["name"]] = make_obj(p, R, n).K_spont()
    return out

def window(ks, exclude=()):
    lo = max(ks[d["name"]] for d in D16 if d["type"] == "dSph" and d["name"] not in exclude)
    up = np.concatenate([[ks[d["name"]] for d in D16 if d["type"] == "dIrr"], SP])
    hi = np.quantile(up, 0.05)
    return lo, hi
