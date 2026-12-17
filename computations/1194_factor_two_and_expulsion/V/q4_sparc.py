"""Q4 of dossier 1194: SPARC test of the rule g = g_b + max(p*(g_b), g_c/2).

Sample: SPARC (Lelli+2016), Q <= 2, Inc >= 30 deg, Upsilon_disk = 0.5, Upsilon_bul = 0.7.
Charge: NFW halo with Dutton & Maccio 2014 concentration; three halo masses
 (a) Moster 2013 (z=0) inverted from M*,
 (b) min(Moster, M*/0.0351)  [protocol (b), posed],
 (c) V200 = Vflat (Vobs at last point if Vflat missing)  [sensitivity, circular].
Law: g* = g_b + p*(g_b), with 2p[(1-p)^(-1/2) - 1] = g_b (units a0).
"""
import os
import numpy as np
from scipy.optimize import brentq

A0 = 1.132e-10                 # m/s^2
G = 4.30091e-6                 # kpc (km/s)^2 / Msun
RHOC = 136.0                   # Msun / kpc^3
KPC = 3.0857e19                # m
CONV = 1e6 / KPC / A0          # (km/s)^2/kpc -> a0
LOGM1, NMO, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608
UPS_D, UPS_B = 0.5, 0.7

ROOT = "/home/claude/depot_gkr/data/sparc"
OUT = "/home/claude/gkr/dossier_1194/V"


def pstar(b):
    """Vectorised solution of 2p[(1-p)^(-1/2)-1] = b via s = sqrt(1-p):
    f(s) = 2(1-s)^2(1+s) - b s, strictly decreasing on (0,1)."""
    b = np.atleast_1d(np.asarray(b, float))
    lo = np.zeros_like(b)
    hi = np.ones_like(b)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        f = 2 * (1 - m) ** 2 * (1 + m) - b * m
        lo = np.where(f > 0, m, lo)
        hi = np.where(f > 0, hi, m)
    s = 0.5 * (lo + hi)
    return 1 - s * s


def read_mrt(path):
    lines = open(path).read().splitlines()
    # data begin after the last separator line
    idx = max(i for i, l in enumerate(lines) if l.startswith("-----"))
    rows = []
    for l in lines[idx + 1:]:
        f = l.split()
        if len(f) < 17:
            continue
        rows.append(dict(
            name=f[0], T=int(f[1]), D=float(f[2]), Inc=float(f[5]), L=float(f[7]),
            MHI=float(f[13]), Vflat=float(f[15]), Q=int(f[17]) if len(f) > 17 else int(f[16])))
    return rows


def moster_ratio(M):
    x = M / 10 ** LOGM1
    return 2 * NMO / (x ** -BETA + x ** GAMMA)


def moster_M200(Ms):
    f = lambda lm: np.log10(10 ** lm * moster_ratio(10 ** lm)) - np.log10(Ms)
    return 10 ** brentq(f, 8.0, 17.0)


def c200(M):
    return 10 ** (0.905 - 0.101 * np.log10(M / (1e12 / 0.7)))


def R200_of(M):
    return (3 * M / (4 * np.pi * 200 * RHOC)) ** (1 / 3)


def mu(x):
    return np.log1p(x) - x / (1 + x)


def g_nfw(R, M):
    """NFW acceleration in a0 at radius R (kpc) for halo M200 = M."""
    R2 = R200_of(M)
    c = c200(M)
    rs = R2 / c
    Menc = M * mu(R / rs) / mu(c)
    return G * Menc / R ** 2 * CONV


def M200_from_V200(V):
    # V^2 = G M / R200, R200 = (3M/(800 pi rhoc))^(1/3)  ->  M = V^3 / sqrt(G^3 * 800 pi rhoc / 3)
    return V ** 3 / np.sqrt(G ** 3 * 800 * np.pi * RHOC / 3)


def main():
    rows = read_mrt(os.path.join(ROOT, "SPARC_Lelli2016c.mrt"))
    sel = [r for r in rows if r["Q"] <= 2 and r["Inc"] >= 30]
    lines = [f"SPARC rows read: {len(rows)} ; selected (Q<=2, Inc>=30): {len(sel)}"]
    gals = []
    nskip_pts = 0
    for r in sel:
        d = np.loadtxt(os.path.join(ROOT, "rotmod", r["name"] + "_rotmod.dat"), comments="#")
        R, Vobs, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        Vb2 = Vg * np.abs(Vg) + UPS_D * Vd * np.abs(Vd) + UPS_B * Vb * np.abs(Vb)
        gb = Vb2 / R * CONV
        ok = gb > 0
        nskip_pts += int((~ok).sum())
        # stellar mass: bulge luminosity from Vbul at last point (Upsilon = 1)
        Lbul = min(Vb[-1] ** 2 * R[-1] / G / 1e9, r["L"])
        Ms = 1e9 * (UPS_D * (r["L"] - Lbul) + UPS_B * Lbul)
        Mb = Ms + 1e9 * 1.33 * r["MHI"]
        Vf = r["Vflat"] if r["Vflat"] > 0 else Vobs[-1]
        Ma = moster_M200(Ms)
        Mbcap = min(Ma, Ms / NMO)
        Mc = M200_from_V200(Vf)
        gals.append(dict(name=r["name"], R=R[ok], gb=gb[ok], Vobs=Vobs[ok], Ms=Ms, Mb=Mb,
                         M=dict(a=Ma, b=Mbcap, c=Mc), Vflat_missing=r["Vflat"] <= 0))
    lines.append(f"points with g_b <= 0 excluded: {nskip_pts}; galaxies without Vflat (Vobs_last used in (c)): "
                 f"{sum(g['Vflat_missing'] for g in gals)}")
    capped = sum(g["M"]["b"] < g["M"]["a"] for g in gals)
    lines.append(f"(b): cap M*/0.0351 active for {capped}/{len(gals)} galaxies")

    # law at last point (common to all halo choices)
    logMb = np.array([np.log10(g["Mb"]) for g in gals])
    Vlaw = np.array([np.sqrt((g["gb"][-1] + pstar(g["gb"][-1])[0]) / CONV * g["R"][-1]) for g in gals])
    Vobs_last = np.array([g["Vobs"][-1] for g in gals])

    def tf(logV):
        A = np.vstack([logMb, np.ones_like(logMb)]).T
        coef, *_ = np.linalg.lstsq(A, logV, rcond=None)
        res = logV - A @ coef
        return coef[0], np.sqrt(np.mean(res ** 2))

    sl_law, sc_law = tf(np.log10(Vlaw))
    sl_obs, sc_obs = tf(np.log10(Vobs_last))
    lines.append(f"TF law (last point): slope {sl_law:.4f} (1/slope {1/sl_law:.3f}), rms {sc_law:.4f} dex")
    lines.append(f"TF observed Vobs (last point), for context: slope {sl_obs:.4f}, rms {sc_obs:.4f} dex")

    table = []
    per_gal = {}
    for key, label in [("a", "Moster 2013"), ("b", "Moster capped M*/0.0351"), ("c", "V200 = Vflat")]:
        devmax_g, devmax_v, frac_charge = [], [], []
        Vpred = []
        logM = []
        for g in gals:
            M = g["M"][key]
            logM.append(np.log10(M))
            gc = g_nfw(g["R"], M)
            p = pstar(g["gb"])
            gstar = g["gb"] + p
            gpred = g["gb"] + np.maximum(p, gc / 2)
            dg = gpred / gstar - 1
            devmax_g.append(dg.max())
            devmax_v.append(np.sqrt(gpred / gstar).max() - 1)
            frac_charge.append(np.mean(gc / 2 > p))
            Vpred.append(np.sqrt(gpred[-1] / CONV * g["R"][-1]))
        devmax_g = np.array(devmax_g)
        devmax_v = np.array(devmax_v)
        Vpred = np.array(Vpred)
        sl, sc = tf(np.log10(Vpred))
        dlog = np.log10(Vpred / Vlaw)
        added = np.sqrt(max(sc ** 2 - sc_law ** 2, 0.0))
        row = dict(key=key, label=label,
                   medlogM=np.median(logM),
                   f5g=np.mean(devmax_g <= 0.05), f5v=np.mean(devmax_v <= 0.05),
                   med_dev=np.median(devmax_g), med_devv=np.median(devmax_v),
                   p90=np.percentile(devmax_g, 90),
                   fcharge=np.mean(frac_charge),
                   slope=sl, rms=sc, added=added,
                   dlog_mean=dlog.mean(), dlog_std=dlog.std())
        table.append(row)
        per_gal[key] = devmax_g

    lines.append("")
    lines.append("| halo | median log M200 | frac. max dev(g) <= 5% | frac. max dev(V) <= 5% | median max dev g | p90 | "
                 "frac. points charge-dominated | TF slope | TF rms | added (quad.) | mean/std dlogV vs law |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for t in table:
        lines.append(f"| ({t['key']}) {t['label']} | {t['medlogM']:.2f} | {100*t['f5g']:.1f} % | {100*t['f5v']:.1f} % | "
                     f"{100*t['med_dev']:.1f} % | {100*t['p90']:.0f} % | {100*t['fcharge']:.1f} % | {t['slope']:.4f} | "
                     f"{t['rms']:.4f} | {t['added']:.4f} | {t['dlog_mean']:+.4f} / {t['dlog_std']:.4f} |")
    lines.append(f"| law alone | - | 100 % | 100 % | 0 | 0 | 0 | {sl_law:.4f} | {sc_law:.4f} | 0 | 0 |")

    # dependence on mass for (b): which galaxies fail?
    lines.append("")
    devb = per_gal["b"]
    Ms = np.array([g["Ms"] for g in gals])
    for lo, hi in [(6, 8), (8, 9), (9, 10), (10, 10.5), (10.5, 12)]:
        m = (np.log10(Ms) >= lo) & (np.log10(Ms) < hi)
        if m.sum():
            lines.append(f"(b) log M* in [{lo},{hi}): N={m.sum():3d}, frac <=5% (g) {100*np.mean(devb[m]<=0.05):5.1f} %, "
                         f"median max dev {100*np.median(devb[m]):6.1f} %")
    deva = per_gal["a"]
    for lo, hi in [(6, 8), (8, 9), (9, 10), (10, 10.5), (10.5, 12)]:
        m = (np.log10(Ms) >= lo) & (np.log10(Ms) < hi)
        if m.sum():
            lines.append(f"(a) log M* in [{lo},{hi}): N={m.sum():3d}, frac <=5% (g) {100*np.mean(deva[m]<=0.05):5.1f} %, "
                         f"median max dev {100*np.median(deva[m]):6.1f} %")

    # sanity check on NFW / Moster
    M = 1e12
    lines.append("")
    lines.append(f"check: M200=1e12 -> R200={R200_of(M):.1f} kpc, c200={c200(M):.2f}, "
                 f"V200={np.sqrt(G*M/R200_of(M)):.1f} km/s, Moster M*/M={moster_ratio(M):.4f}")
    xpk = (BETA / GAMMA) ** (1 / (BETA + GAMMA))
    lines.append(f"Moster peak efficiency: {moster_ratio(xpk*10**LOGM1):.4f} at log M = {np.log10(xpk)+LOGM1:.3f} "
                 f"(N = {NMO} is the value at M = M1)")
    lines.append(f"pstar check: b=1 -> p*={pstar(1.0)[0]:.6f}; 2p[(1-p)^-1/2-1] = "
                 f"{2*pstar(1.0)[0]*((1-pstar(1.0)[0])**-0.5-1):.6f}")

    txt = "\n".join(lines)
    open(os.path.join(OUT, "q4_out.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
