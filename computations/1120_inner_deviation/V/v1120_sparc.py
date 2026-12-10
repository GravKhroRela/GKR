"""1120 V -- SPARC test of (A): observed inner-vs-outer residual to the algebraic law
compared with the sheet prediction  delta_A = c_curl * log10[nu(|W0|)/nu(g_bar)],
|W0| = sqrt(g_bar^2 + (2 pi G Sigma_disc)^2), Sigma_disc = Ud*SBdisk + Sigma_gas(est.),
c_curl = 0.6-0.75 from the exact solver (out_thin.txt).  Data read with numpy only."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1120/V")
import numpy as np, glob, os
from v1120_solver import Vp_inv, A0, G, PC2
from v1120_thin import nu, delta_sheet
D = "/home/claude/depot_gkr/data/sparc/"
lines = open(D + "SPARC_Lelli2016c.mrt").read().splitlines()
start = max(i for i, l in enumerate(lines) if l.startswith("-----")) + 1
tab = {}
for l in lines[start:]:
    p = l.split()
    if len(p) < 18: continue
    tab[p[0]] = dict(T=int(p[1]), D=float(p[2]), Inc=float(p[5]), L=float(p[7]), Rd=float(p[11]),
                     SBd=float(p[12]), MHI=float(p[13]), RHI=float(p[14]), Vf=float(p[15]), Q=int(p[17]))
def gas_sigma(R, MHI, RHI):
    """1.33*HI exponential with Sigma_HI(RHI)=1 Msun/pc2 (crude; no central hole)."""
    if MHI <= 0 or RHI <= 0: return 0 * R
    M = MHI * 1e9
    f = lambda Rg: M / (2 * np.pi * (Rg * 1e3) ** 2) * np.exp(-RHI / Rg) - 1.0
    from scipy.optimize import brentq
    try: Rg = brentq(f, 0.05 * RHI, 5 * RHI)
    except ValueError: Rg = RHI / 3
    return 1.33 * M / (2 * np.pi * (Rg * 1e3) ** 2) * np.exp(-R / Rg)
out = []
def P(s): print(s, flush=True); out.append(s)
def law(gb): return gb + Vp_inv(gb)
rows = []
for f in sorted(glob.glob(D + "rotmod/*_rotmod.dat")):
    nm = os.path.basename(f).replace("_rotmod.dat", "")
    t = tab.get(nm)
    if t is None or t["Q"] > 2 or t["Inc"] < 30: continue
    d = np.loadtxt(f)
    if d.ndim == 1 or len(d) < 5: continue
    R, Vo, eV, Vg, Vd, Vb, SBd, SBb = d.T[:8]
    for i in range(len(R)):
        rows.append((nm, t["T"], R[i], Vo[i], eV[i], Vg[i], Vd[i], Vb[i], SBd[i], SBb[i], t["Rd"], t["MHI"], t["RHI"],
                     t["SBd"], t["Vf"], t["L"], int(np.any(Vb > 0))))
nms = np.array([r[0] for r in rows]); A = np.array([r[1:] for r in rows], float)
T, R, Vo, eV, Vg, Vd, Vb, SBd, SBb, Rd, MHI, RHI, SB0, Vf, L, hasB = A.T
P(f"SPARC Q<=2, Inc>=30: {len(set(nms))} galaxies, {len(R)} points")
Sg = np.zeros_like(R)
for nm in set(nms):
    k = nms == nm; Sg[k] = gas_sigma(R[k], MHI[k][0], RHI[k][0])
fgas = MHI * 1.33 / (MHI * 1.33 + 0.5 * L)
def analyse(Ud, Ub, gasfac, ccurl, label, sel=None, verbose=True):
    gbar = (Ud * Vd * np.abs(Vd) + Ub * Vb**2 + Vg * np.abs(Vg)) / R
    gobs = Vo**2 / R
    ok = (gbar > 0) & (Vo > 0) & (eV / np.maximum(Vo, 1e-9) < 0.1) & (R > 0)
    if sel is not None: ok &= sel
    dobs = np.log10(gobs / law(np.maximum(gbar, 1e-30)))
    Sig = Ud * SBd + gasfac * Sg
    dA = ccurl * delta_sheet(np.maximum(gbar, 1e-30), Sig)
    inn = ok & (R < 2 * Rd); outr = ok & (R >= 2 * Rd)
    # per-galaxy differences (inner mean - outer mean), galaxies with both
    diffs_o, diffs_A, gl = [], [], []
    for nm in sorted(set(nms[ok])):
        k = nms == nm
        a, b = inn & k, outr & k
        if a.sum() >= 2 and b.sum() >= 2:
            diffs_o.append(dobs[a].mean() - dobs[b].mean()); diffs_A.append(dA[a].mean() - dA[b].mean()); gl.append(nm)
    diffs_o, diffs_A = np.array(diffs_o), np.array(diffs_A)
    n = len(diffs_o)
    res = dict(n=n, Do=np.median(diffs_o), DA=np.median(diffs_A), Do_m=diffs_o.mean(), DA_m=diffs_A.mean(),
               eDo=diffs_o.std() / np.sqrt(n), Dres=np.median(diffs_o - diffs_A), Dres_m=(diffs_o-diffs_A).mean(),
               pts_in_o=dobs[inn].mean(), pts_out_o=dobs[outr].mean(), pts_in_A=dA[inn].mean(), pts_out_A=dA[outr].mean(),
               rms_in_o=dobs[inn].std(), rms_in_corr=(dobs - dA)[inn].std(),
               slope=np.polyfit(diffs_A, diffs_o, 1)[0] if n > 5 else np.nan,
               rho=np.corrcoef(diffs_A, diffs_o)[0, 1] if n > 5 else np.nan)
    if verbose:
        P(f"  {label:58s} N_gal={n:3d} | inner-outer per galaxy: obs median {res['Do']:+.3f} (mean {res['Do_m']:+.3f}+-{res['eDo']:.3f})"
          f"  pred(A) median {res['DA']:+.3f} (mean {res['DA_m']:+.3f}) | obs-pred median {res['Dres']:+.3f} (mean {res['Dres_m']:+.3f})"
          f" | slope obs~pred {res['slope']:+.2f}, r={res['rho']:+.2f} | inner-pts rms {res['rms_in_o']:.3f} -> {res['rms_in_corr']:.3f}")
    return res, diffs_o, diffs_A, gl
P("\nvertical residual to the algebraic law at fixed Upsilon; inner = R < 2 R_d, outer = R >= 2 R_d; err(V)/V<0.1")
for Ud in (0.4, 0.5, 0.6):
    for gasfac in (1.0, 0.0):
        analyse(Ud, 0.7, gasfac, 0.7, f"Ud={Ud} Ub=0.7 gas x{gasfac:g} c_curl=0.7")
P("\n-- subsamples (Ud=0.5, gas x1, c_curl=0.7)")
for lab, sel in (("no bulge", hasB == 0), ("with bulge", hasB == 1), ("HSB SB0>200 L/pc2", SB0 > 200),
                 ("LSB SB0<100 L/pc2", SB0 < 100), ("T<=4 (Sa-Sbc)", T <= 4), ("T 5-7 (Sc-Sd)", (T >= 5) & (T <= 7)),
                 ("T>=8 (Sdm-BCD)", T >= 8), ("f_gas<0.3", fgas < 0.3), ("f_gas>0.6", fgas > 0.6)):
    analyse(0.5, 0.7, 1.0, 0.7, lab, sel=sel)
P("\n-- c_curl bracket (Ud=0.5, gas x1): 0.6 and 0.75")
for cc in (0.6, 0.75): analyse(0.5, 0.7, 1.0, cc, f"c_curl={cc}")
# Q4-preparatory: residual after (A), versus T and gas fraction (Spearman), per galaxy
from scipy.stats import spearmanr
res, do, dA, gl = analyse(0.5, 0.7, 1.0, 0.7, "reference for correlations", verbose=False)
Tg = np.array([tab[g]["T"] for g in gl]); fg = np.array([1.33*tab[g]["MHI"]/(1.33*tab[g]["MHI"]+0.5*tab[g]["L"]) for g in gl])
SBg = np.array([tab[g]["SBd"] for g in gl])
r = do - dA
P("\n-- per-galaxy (inner-outer) residual after removing (A): Spearman correlations")
for lab, v in (("Hubble T", Tg), ("gas fraction", fg), ("log SB0", np.log10(SBg))):
    s1 = spearmanr(v, do); s2 = spearmanr(v, r)
    P(f"   vs {lab:13s}: obs rho={s1.correlation:+.2f} (p={s1.pvalue:.2g}) ; after (A) rho={s2.correlation:+.2f} (p={s2.pvalue:.2g})")
open("out_sparc.txt", "w").write("\n".join(out) + "\n")
