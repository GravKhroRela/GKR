"""1121 V -- Q5: per-galaxy chi^2 of the exact field law (calibrated sheet) vs the local law.
Fixed: Ud=0.5, Ub=0.7, D and i from the table. Free: log Ud, log Ub (prior 0.1 dex), D (prior e_D), i (prior e_Inc).
D scales R and V_bar^2 by f_D (g_bar, Sigma, R/Rd invariant); i rescales V_obs and errV by sin(i0)/sin(i)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
import numpy as np, pickle
from scipy.optimize import least_squares
from v1121_core import *
from v1121_q4 import gals, delta_cal
out = []
def P(s=""): print(s, flush=True); out.append(s)
def model_V2(g, Ud, Ub, fD, exact, gasfac=1.0):
    R = g["R"]
    Vb2 = Ud * g["Vd"] * np.abs(g["Vd"]) + Ub * g["Vb"] ** 2 + g["Vg"] * np.abs(g["Vg"])
    gb = np.maximum(Vb2 / R, 1e-30)
    gl = law(gb)
    if exact:
        Sig = Ud * g["SBd"] + gasfac * g["SgA"]
        gl = gl * 10 ** delta_cal(gb, Sig, R / g["Rd"])
    return fD * R * gl, gb
def fit(g, exact, free, sel=None):
    k = np.ones(len(g["R"]), bool) if sel is None else sel
    i0 = np.radians(g["Inc"]); hasB = g["hasB"]
    def res(p):
        lu, lb, ld, di = p
        Ud, Ub, fD = 0.5 * 10 ** lu, 0.7 * 10 ** lb, 10 ** ld
        inc = i0 + np.radians(di)
        sc = np.sin(i0) / np.sin(np.clip(inc, np.radians(5), np.radians(90)))
        V2, _ = model_V2(g, Ud, Ub, fD, exact)
        Vm = np.sqrt(np.maximum(V2, 0))
        r = ((g["Vo"] * sc - Vm) / (g["eV"] * sc))[k]
        pri = [lu / 0.1, lb / 0.1 if hasB else lb * 100, ld / max(g["eD"] / g["D"] / np.log(10), 1e-3), di / max(g["eInc"], 0.5)]
        return np.concatenate([r, pri]) if free else r
    if not free:
        r = res([0, 0, 0, 0]); return np.sum(r ** 2), [0, 0, 0, 0]
    s = least_squares(res, [0, 0, 0, 0], method="trf", x_scale=[0.1, 0.1, 0.05, 3])
    return np.sum(s.fun ** 2), s.x
rows = []
for gi, g in enumerate(gals):
    ok = (g["Vo"] > 0) & (g["eV"] > 0)
    if ok.sum() < 4: continue
    r = dict(name=g["name"], hasB=g["hasB"], N=ok.sum())
    for exact in (0, 1):
        for free in (0, 1):
            c2, p = fit(g, exact, free, ok)
            r[f"c2_{exact}{free}"] = c2; r[f"p_{exact}{free}"] = p
    rows.append(r)
pickle.dump(rows, open("/home/claude/gkr/dossier_1121/V/q5_rows.pkl", "wb"))
N = np.array([r["N"] for r in rows]); hb = np.array([r["hasB"] for r in rows])
def summ(lab, m):
    for free in (0, 1):
        cL = np.array([r[f"c2_0{free}"] for r in rows])[m]; cE = np.array([r[f"c2_1{free}"] for r in rows])[m]
        nu = np.maximum(N[m] - (0 if free == 0 else 0), 1)
        d = cE - cL
        P(f"  {lab:10s} {'free' if free else 'fixed'}: Ngal={m.sum():3d} median chi2_nu local {np.median(cL/nu):6.2f} exact {np.median(cE/nu):6.2f} | "
          f"exact better in {np.sum(d<0):3d}/{m.sum()} (|dchi2|>6: better {np.sum(d<-6)}, worse {np.sum(d>6)}) | sum dchi2 {d.sum():+.0f}, median {np.median(d):+.2f}")
P("per-galaxy chi^2 (all points with errV>0; chi2_nu = chi2/N incl. priors when free)")
summ("all", np.ones(len(rows), bool)); summ("no bulge", ~hb); summ("bulge", hb)
# fitted Upsilon shifts
for exact in (0, 1):
    lu = np.array([r[f"p_{exact}1"][0] for r in rows]); lb = np.array([r[f"p_{exact}1"][1] for r in rows])[hb]
    ld = np.array([r[f"p_{exact}1"][2] for r in rows])
    P(f"  {'exact' if exact else 'local'} free: median log(Ud/0.5) {np.median(lu):+.3f} (16-84 {np.percentile(lu,16):+.3f}..{np.percentile(lu,84):+.3f}); "
      f"median log(Ub/0.7) {np.median(lb):+.3f}; median log fD {np.median(ld):+.3f}")
dlu = np.array([r["p_11"][0] - r["p_01"][0] for r in rows])
P(f"  exact - local fitted log Ud: median {np.median(dlu):+.3f}, mean {dlu.mean():+.3f} (Upsilon absorbs the field-law offset)")
# RAR dispersion
def rar(free, ecut=None):
    rl, re_ = [], []
    for r, g in zip(rows, [gg for gg in gals if (gg["Vo"] > 0).sum() >= 4 and ((gg["Vo"] > 0) & (gg["eV"] > 0)).sum() >= 4]):
        pass
    return
res = {0: [], 1: []}; res_cut = {0: [], 1: []}
names = {r["name"]: r for r in rows}
for g in gals:
    if g["name"] not in names: continue
    r = names[g["name"]]
    for free in (0, 1):
        for exact in (0, 1):
            lu, lb, ld, di = r[f"p_{exact}{free}"]
            Ud, Ub, fD = 0.5 * 10 ** lu, 0.7 * 10 ** lb, 10 ** ld
            i0 = np.radians(g["Inc"]); sc = np.sin(i0) / np.sin(i0 + np.radians(di))
            V2, gb = model_V2(g, Ud, Ub, fD, exact)
            ok = (g["Vo"] > 0) & (gb > 1e-20)
            gobs = (g["Vo"] * sc) ** 2 / (fD * g["R"])
            gm = V2 / (fD * g["R"])
            d = np.log10(gobs[ok] / gm[ok])
            cut = (g["eV"][ok] / np.sqrt(V2[ok]) < 0.1)
            res.setdefault((free, exact), []).append(d); res_cut.setdefault((free, exact), []).append(d[cut])
P("\nRAR scatter of log(g_obs/g_model) over all points (std, and robust 1.4826*MAD)")
for free in (0, 1):
    for exact in (0, 1):
        a = np.concatenate(res[(free, exact)]); b = np.concatenate(res_cut[(free, exact)])
        mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
        P(f"  {'free ' if free else 'fixed'} {'exact' if exact else 'local'}: all {len(a)} pts std {a.std():.4f} MAD {mad(a):.4f} mean {a.mean():+.4f} | errV/V_mod<0.1: {len(b)} pts std {b.std():.4f} MAD {mad(b):.4f}")
open("/home/claude/gkr/dossier_1121/V/out_q5.txt", "w").write("\n".join(out) + "\n")
