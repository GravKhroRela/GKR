"""Q1: complement rule vs SPARC. Own code, V_1193."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import G, A0, pstar, m200_from_mstar, NFW

SP = "/home/claude/depot_gkr/data/sparc"
OUT = os.path.dirname(os.path.abspath(__file__))
UD, UB = 0.5, 0.7
DS = [1.0, 1.5, 2.0, 3.0]
TOL = 0.05


def read_master():
    lines = open(os.path.join(SP, "SPARC_Lelli2016c.mrt")).read().splitlines()
    # data start after last dashed line
    idx = max(i for i, l in enumerate(lines) if l.startswith("-----"))
    rows = {}
    for l in lines[idx + 1:]:
        if len(l.strip()) == 0:
            continue
        t = l.split()
        assert len(t) >= 18, l
        name = t[0]
        rows[name] = dict(T=int(t[1]), D=float(t[2]), Inc=float(t[5]), L=float(t[7]),
                          MHI=float(t[13]), Vflat=float(t[15]), Q=int(t[17]))
    return rows


def read_rotmod(name):
    a = np.loadtxt(os.path.join(SP, "rotmod", f"{name}_rotmod.dat"), comments="#")
    a = np.atleast_2d(a)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]


def main():
    tab = read_master()
    sel = [n for n, r in tab.items() if r["Q"] <= 2 and r["Inc"] >= 30.0]
    res = []
    for n in sorted(sel):
        R, Vo, eV, Vg, Vd, Vb = read_rotmod(n)
        Lb = min(Vb[-1] ** 2 * R[-1] / G / 1e9, tab[n]["L"])  # bulge lum (1e9 Lsun), spherical, at last point
        Ld = tab[n]["L"] - Lb
        Ms = (UD * Ld + UB * Lb) * 1e9
        Mb = Ms + 1.33 * tab[n]["MHI"] * 1e9
        m200 = m200_from_mstar(Ms)
        h = NFW(m200)
        gb = (Vg * np.abs(Vg) + UD * Vd * np.abs(Vd) + UB * Vb * np.abs(Vb)) / R
        p = pstar(gb)
        gc = h.g(R)
        Vlaw2 = R * (gb + p)
        ok = Vlaw2 > 0
        Vlaw = np.sqrt(np.clip(Vlaw2, 0, None))
        chi_law = np.sum(((Vo - Vlaw) / eV) ** 2)
        d = dict(name=n, Ms=Ms, Mb=Mb, M200=m200, c200=h.c, r200=h.r200, rs=h.rs, npt=len(R),
                 nbad=int((~ok).sum()), Rlast=R[-1], Vobs_last=Vo[-1], Vlaw_last=Vlaw[-1],
                 chi2_law=chi_law, Lbul=Lb * 1e9)
        # D_crit (no clipping): rule within 5% of law at all points iff D >= D_crit
        den = (1 + TOL) ** 2 * (gb + p) - gb
        dcrit = np.max(gc[ok] / den[ok]) if ok.any() else np.nan
        d["Dcrit"] = dcrit
        d["frac_pts_gc_gt_p_D1"] = float(np.mean(gc > p))
        # where (radius) the charge exceeds the supplement at D=1
        d["gc_over_p_max"] = float(np.max(gc[ok] / np.where(p[ok] > 0, p[ok], np.nan)))
        for D in DS:
            Vr2 = R * (gb + np.maximum(p, gc / D))
            Vr = np.sqrt(np.clip(Vr2, 0, None))
            dev = np.max(Vr[ok] / Vlaw[ok] - 1) if ok.any() else np.nan
            d[f"dev_{D}"] = dev
            d[f"chi2_{D}"] = np.sum(((Vo - Vr) / eV) ** 2)
            d[f"Vr_last_{D}"] = Vr[-1]
            # deviation from observed in last point
        res.append(d)
    json.dump(res, open(os.path.join(OUT, "q1_results.json"), "w"), indent=1, default=float)
    return res


def summarize(res):
    out = []
    P = lambda x, q: np.nanpercentile(x, q)
    N = len(res)
    out.append(f"N galaxies = {N} (Q<=2, i>=30)")
    out.append(f"points with V_law^2<=0 excluded from deviation: {sum(r['nbad'] for r in res)}")
    dcrit = np.array([r["Dcrit"] for r in res])
    lMb = np.log10([r["Mb"] for r in res])
    out.append("\n| D | frac <=5% | dev max med | q16 | q84 | q90 | max | dchi2 med (rule-law) | dchi2 q16 | dchi2 q84 | frac dchi2>0 |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for D in DS:
        dev = np.array([r[f"dev_{D}"] for r in res])
        dchi = np.array([r[f"chi2_{D}"] - r["chi2_law"] for r in res])
        out.append(f"| {D} | {np.mean(dev <= TOL):.3f} | {P(dev,50):.3f} | {P(dev,16):.3f} | {P(dev,84):.3f} | {P(dev,90):.3f} | {np.max(dev):.2f} | {P(dchi,50):.1f} | {P(dchi,16):.1f} | {P(dchi,84):.1f} | {np.mean(dchi>0):.2f} |")
    dmin = np.maximum(dcrit, 1.0)
    out.append("\nD_min per galaxy (clipped at 1): median %.2f, q16 %.2f, q84 %.2f, q90 %.2f, max %.2f" %
               (P(dmin, 50), P(dmin, 16), P(dmin, 84), P(dmin, 90), np.max(dmin)))
    out.append("D_crit unclipped: median %.2f q16 %.2f q84 %.2f" % (P(dcrit, 50), P(dcrit, 16), P(dcrit, 84)))
    for t in [1, 1.5, 2, 3, 5, 10]:
        out.append(f"  frac D_crit <= {t}: {np.mean(dcrit <= t):.3f}")
    out.append("D needed for 80%% of galaxies within 5%%: %.2f" % P(dcrit, 80))
    # by mass bins
    out.append("\nBy baryonic mass bin: N, median D_crit, frac within 5% at D=1, median dev D=1")
    bins = [7, 9, 9.5, 10, 10.5, 11, 12]
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (lMb >= lo) & (lMb < hi)
        if m.sum() == 0:
            continue
        dev1 = np.array([r["dev_1.0"] for r in res])[m]
        out.append(f"  logMb [{lo},{hi}): N={m.sum()}, Dcrit med={np.median(dcrit[m]):.2f}, frac5%={np.mean(dev1<=TOL):.2f}, dev med={np.median(dev1):.3f}")
    # Tully-Fisher
    out.append("\nTully-Fisher at last point: Delta = log V_rule - log V_law")
    vl = np.log10([r["Vlaw_last"] for r in res])
    vo = np.log10([r["Vobs_last"] for r in res])
    def fit(x, y):
        A = np.vstack([x, np.ones_like(x)]).T
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        return c, np.std(y - A @ c)
    (s, _), sc = fit(lMb, vl)
    out.append(f"  law: slope dlogV/dlogMb = {s:.4f} (=> BTF slope {1/s:.2f}), scatter in logV {sc:.4f} dex")
    (s, _), sc = fit(lMb, vo)
    out.append(f"  obs: slope dlogV/dlogMb = {s:.4f} (=> BTF slope {1/s:.2f}), scatter {sc:.4f} dex")
    for D in DS:
        vr = np.log10([r[f"Vr_last_{D}"] for r in res])
        dl = vr - vl
        (s, _), sc = fit(lMb, vr)
        (sd, _), _ = fit(lMb, dl)
        out.append(f"  D={D}: Delta median {np.median(dl):.4f}, mean {np.mean(dl):.4f}, std {np.std(dl):.4f}, max {np.max(dl):.3f}, frac Delta>0.021 (5%) {np.mean(dl>np.log10(1.05)):.2f}; slope dDelta/dlogMb {sd:.4f}; rule: dlogV/dlogMb {s:.4f} (BTF slope {1/s:.2f}), scatter {sc:.4f}; rms(logVobs - logVrule) {np.sqrt(np.mean((vo-vr)**2)):.4f} vs law {np.sqrt(np.mean((vo-vl)**2)):.4f}")
    # list worst
    out.append("\nWorst 10 galaxies by D_crit: name, logM*, logM200, c200, Dcrit, dev(D=1)")
    for r in sorted(res, key=lambda r: -r["Dcrit"])[:10]:
        out.append(f"  {r['name']}: {np.log10(r['Ms']):.2f} {np.log10(r['M200']):.2f} {r['c200']:.1f} {r['Dcrit']:.2f} {r['dev_1.0']:.3f}")
    out.append("\nMedian fraction of points with g_c > p_star at D=1: %.2f" % np.median([r["frac_pts_gc_gt_p_D1"] for r in res]))
    return "\n".join(out)


if __name__ == "__main__":
    res = main()
    s = summarize(res)
    print(s)
    open(os.path.join(OUT, "q1_summary.txt"), "w").write(s)
