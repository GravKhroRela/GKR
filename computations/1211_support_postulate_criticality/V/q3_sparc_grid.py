"""V_1211 Q3: per-galaxy log-likelihood grids for the deformed law on SPARC.

Model: g_obs = g_b + q,  eps q + a0 V'(q/a0) = g_b  (law in units of a0).
Likelihood: Gaussian in log10 g_obs, var = sigma_obs^2 + sigma_int^2,
sigma_obs = (2/ln10) errV/Vobs.
Mode A : Upsilon_d = 0.5, Upsilon_b = 0.7 fixed (also systematic variants via argv).
Mode B : Upsilon_d, Upsilon_b free per galaxy, log-normal prior 0.1 dex around 0.5/0.7,
         MARGINALISED on a grid (not profiled).
Output: LL[galaxy, eps, a0, sigma] (float64) in ll_<mode>.npz
usage: python3 q3_sparc_grid.py A [ups_d ups_b]   |   python3 q3_sparc_grid.py B [prior centre ups_d ups_b]
"""
import sys
import time
import numpy as np
from gkr_law import LawTable, A0_KPC
import sparc_data as sd

LN10 = np.log(10.0)
mode = sys.argv[1]
data = sd.load()
ngal = len(data["names"])
gal = data["gal"]
logg_obs = np.log10(data["V"] ** 2 / data["R"])
sig_obs = (2.0 / LN10) * data["eV"] / data["V"]

if mode == "A":
    ups_d = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
    ups_b = float(sys.argv[3]) if len(sys.argv) > 3 else 0.7
    eps_grid = np.round(np.arange(-0.20, 0.40001, 0.005), 4)
    a0_grid = A0_KPC * 10 ** (0.01 * np.arange(-20, 21))
    sig_grid = np.round(np.arange(0.08, 0.17001, 0.0025), 5)
    gb = sd.gbar_of(data, ups_d, ups_b)
    ycut = float(sys.argv[4]) if len(sys.argv) > 4 else None
    if ycut is not None:   # keep only weak-field points g_bar < ycut * a0 (nominal a0)
        keep = gb < ycut * A0_KPC
        for k_ in ["gal", "R", "V", "eV", "Vg", "Vd", "Vb"]:
            data[k_] = data[k_][keep]
        gb = gb[keep]; logg_obs = logg_obs[keep]; sig_obs = sig_obs[keep]
        # re-index galaxies that keep points
        ug, gal_new = np.unique(data["gal"], return_inverse=True)
        data["gal"] = gal_new; data["names"] = [data["names"][i] for i in ug]
        gal = gal_new; ngal = len(ug)
        print(f"weak-field cut g_bar < {ycut} a0: {len(gb)} points, {ngal} galaxies")
    # virtual points = real points, one "combo" per galaxy
    v_gal, v_logg, v_s2, v_gb = gal, logg_obs, sig_obs ** 2, gb
    combo_of_seg = np.arange(ngal)          # segment -> galaxy
    seg_start = np.r_[0, np.where(np.diff(gal))[0] + 1]
    logw_seg = np.zeros(ngal)
    tag = f"A_{ups_d:g}_{ups_b:g}" + (f"_ycut{ycut:g}" if ycut is not None else "")
elif mode == "B":
    cd_ = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5   # prior centre Upsilon_d
    cb_ = float(sys.argv[3]) if len(sys.argv) > 3 else 0.7   # prior centre Upsilon_b
    eta_ = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0  # global baryon renormalisation g_bar -> g_bar/eta (gas included)
    eps_grid = np.round(np.arange(-0.20, 0.30001, 0.01), 4)
    a0_grid = A0_KPC * 10 ** (0.02 * np.arange(-10, 11))
    sig_grid = np.round(np.arange(0.03, 0.08001, 0.0025), 5)
    ud = np.linspace(-0.35, 0.35, 29)      # step 0.025 dex
    ub = np.linspace(-0.35, 0.35, 15)      # step 0.05 dex
    prior_sd = 0.1
    lw_d = -0.5 * (ud / prior_sd) ** 2
    lw_b = -0.5 * (ub / prior_sd) ** 2
    v_gal, v_logg, v_s2, v_gb, seg_gal, logw = [], [], [], [], [], []
    n_clip = 0
    for g in range(ngal):
        m = gal == g
        has_b = np.any(data["Vb"][m] > 0)
        combos = [(a, b) for a in range(len(ud)) for b in (range(len(ub)) if has_b else [None])]
        lwn = np.array([lw_d[a] + (lw_b[b] if b is not None else 0.0) for a, b in combos])
        lwn -= np.log(np.sum(np.exp(lwn)))   # normalised discrete prior
        for (a, b), lwc in zip(combos, lwn):
            Ud = cd_ * 10 ** ud[a]
            Ub = cb_ * 10 ** ub[b] if b is not None else cb_
            gbv = (data["Vg"][m] * np.abs(data["Vg"][m]) + Ud * data["Vd"][m] * np.abs(data["Vd"][m])
                   + Ub * data["Vb"][m] * np.abs(data["Vb"][m])) / data["R"][m]
            n_clip += np.sum(gbv <= 0)
            gbv = np.maximum(gbv / eta_, 1e-6 * A0_KPC)
            v_gal.append(np.full(m.sum(), g)); v_logg.append(logg_obs[m]); v_s2.append(sig_obs[m] ** 2)
            v_gb.append(gbv); seg_gal.append(g); logw.append(lwc)
    seg_len = np.array([len(x) for x in v_gb])
    seg_start = np.r_[0, np.cumsum(seg_len)[:-1]]
    v_gal = np.concatenate(v_gal); v_logg = np.concatenate(v_logg); v_s2 = np.concatenate(v_s2)
    v_gb = np.concatenate(v_gb)
    combo_of_seg = np.array(seg_gal); logw_seg = np.array(logw)
    print(f"mode B: {len(v_gb)} virtual points, {len(seg_start)} (galaxy,Upsilon) segments; clipped g_bar<=0: {n_clip}")
    tag = "B" if (cd_, cb_, eta_) == (0.5, 0.7, 1.0) else f"B_{cd_:g}_{cb_:g}" + (f"_eta{eta_:g}" if eta_ != 1.0 else "")
else:
    raise SystemExit("mode A or B")

table = LawTable(eps_grid)
ncs = np.bincount(combo_of_seg, minlength=ngal).max()
# index matrix for logsumexp over combos of each galaxy
order = np.argsort(combo_of_seg, kind="stable")
pos = np.zeros(len(combo_of_seg), int)
cnt = np.zeros(ngal, int)
for sidx in order:
    gg = combo_of_seg[sidx]; pos[sidx] = cnt[gg]; cnt[gg] += 1

LL = np.empty((ngal, len(eps_grid), len(a0_grid), len(sig_grid)))
var = v_s2[:, None] + sig_grid[None, :] ** 2
logvar = np.log(var)
t0 = time.time()
for ie in range(len(eps_grid)):
    for ia, a0 in enumerate(a0_grid):
        logy = np.log10(v_gb / a0)
        logg_mod = np.log10(a0) + table.logg_of(ie, logy)
        r2 = (v_logg - logg_mod) ** 2
        ll = -0.5 * (r2[:, None] / var + logvar + np.log(2 * np.pi)) + 0.0  # [vpt, sig]
        # natural-log likelihood of log10 g (density in dex)
        segsum = np.add.reduceat(ll, seg_start, axis=0) + logw_seg[:, None]   # [seg, sig]
        if mode == "A":
            LL[:, ie, ia, :] = segsum
        else:
            M = np.full((ngal, ncs, len(sig_grid)), -np.inf)
            M[combo_of_seg, pos, :] = segsum
            mx = M.max(axis=1)
            LL[:, ie, ia, :] = mx + np.log(np.exp(M - mx[:, None, :]).sum(axis=1))
    if ie % 10 == 0:
        print(f"  eps={eps_grid[ie]:+.3f} done, {time.time()-t0:.0f}s", flush=True)

np.savez_compressed(f"ll_{tag}.npz", LL=LL.astype(np.float64), eps=eps_grid, a0=a0_grid, sig=sig_grid,
                    names=np.array(data["names"]), npts=np.bincount(gal, minlength=ngal))
print("saved", f"ll_{tag}.npz", LL.shape, f"{time.time()-t0:.0f}s")
