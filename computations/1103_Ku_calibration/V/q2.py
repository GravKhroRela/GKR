"""Q2 checks at candidate Ku (Vinf list), relaxed penalty; Q4 pre-infall dSph (no truncation, edge 12.55 rhobar)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V"); sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from win import *
import sparc as SPm
mode = sys.argv[1]; VL = [float(v) for v in sys.argv[2].split(",")]; dosparc = len(sys.argv) > 3
def lam_at(o, K, rr):
    f, u = o.minimise(K); uu = np.append(u, 0.0); lam = np.sin(np.pi * uu / 2)**2
    return np.interp(rr, o.r, lam), lam.max()
print(f"# mode={mode}; lambda from minimiser started at u=1, relaxed penalty D lam/(1+lam)")
for d in D16:
    p = profile(d, mode)
    objs = []
    if d["type"] == "dSph":
        objs.append(("tronque RJ", make_obj(p, jacobi_R(p, d["rp"]), 400)))
        objs.append(("Q4 avant chute", make_obj(p, edge_R(p), 400)))
    else:
        objs.append(("isolee", make_obj(p, edge_R(p), 400)))
    for lab, o in objs:
        s = f"{d['name']:9s} {lab:14s} R={o.r[-1]:7.2f} Vinf(Ksp)={vinf(o.K_spont()):6.2f} :"
        for v in VL:
            l12, lmax = lam_at(o, K1 * v**2, d["R12"])
            s += f"  [V={v}: lam(R12)={l12:.3f} max={lmax:.3f}]"
        print(s, flush=True)
if dosparc:
    T, names = SPm.galaxies(2)
    fr = []
    for nm in names:
        o = SPm.make(nm, T[nm], mode="obs", relaxed=True)
        Ks = o.K_spont(); row = []
        for v in VL:
            K = K1 * v**2
            if K >= Ks: row.append(0.0); continue
            f, lo, r, lam = SPm.lam_profile(o, K); row.append(np.mean(lo >= 0.9))
        fr.append(row)
    fr = np.array(fr)
    for j, v in enumerate(VL):
        bad = [names[i] for i in np.where(fr[:, j] < 0.9)[0]]
        print(f"# SPARC Q1-2 Vinf={v}: {np.mean(fr[:, j] >= 0.9):.3f} ({np.sum(fr[:, j] >= 0.9)}/{len(fr)}) ; echecs: {' '.join(bad)}")
