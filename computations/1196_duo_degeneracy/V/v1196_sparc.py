"""V 1196 -- SPARC: n lambda^3 of the dark charge along the observed rotation curves.

Run: python3 -I v1196_sparc.py   (writes out/sparc_*.csv)
"""
import os
import sys
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v1196_common import (G, nl3, m_crit, ZETA32, DATA, nfw_rho, nfw_mass,
                          nfw_from_Delta, c200_DM14, moster_invert, N_MOS)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
UPS_D, UPS_B = 0.5, 0.7
M0 = 2.0
rng = np.random.default_rng(1196)


def read_mrt():
    path = os.path.join(DATA, "sparc", "SPARC_Lelli2016c.mrt")
    lines = open(path, encoding="latin-1").read().splitlines()
    # data start after the last dashed line
    last = max(i for i, l in enumerate(lines) if l.startswith("-----"))
    gals = []
    for l in lines[last + 1:]:
        if not l.strip():
            continue
        t = l.split()
        gals.append(dict(name=t[0], T=int(t[1]), D=float(t[2]), Inc=float(t[5]),
                         L36=float(t[7]), Rdisk=float(t[11]), MHI=float(t[13]),
                         Vflat=float(t[15]), Q=int(t[17])))
    return gals


def read_rotmod(name):
    path = os.path.join(DATA, "sparc", "rotmod", f"{name}_rotmod.dat")
    a = np.loadtxt(path, comments="#")
    a = np.atleast_2d(a)
    return dict(R=a[:, 0], Vobs=a[:, 1], eV=a[:, 2], Vgas=a[:, 3], Vdisk=a[:, 4], Vbul=a[:, 5])


def vbar2(rc):
    sq = lambda v: v * np.abs(v)
    return sq(rc["Vgas"]) + UPS_D * sq(rc["Vdisk"]) + UPS_B * sq(rc["Vbul"])


def smooth_deriv(r, y, w):
    """Local quadratic least-squares fit over w neighbours; returns dy/dr at each r.
    w = 0 -> plain np.gradient (no smoothing)."""
    n = len(r)
    if w == 0 or n < 3:
        return np.gradient(y, r) if n >= 2 else np.full(n, np.nan)
    w = min(w, n if n % 2 == 1 else n - 1)
    h = w // 2
    d = np.empty(n)
    for i in range(n):
        lo = max(0, min(i - h, n - w))
        sl = slice(lo, lo + w)
        x = r[sl] - r[i]
        deg = 2 if w >= 4 else 1
        p = np.polyfit(x, y[sl], deg)
        d[i] = p[-2]  # derivative at x = 0
    return d


def rho_dark(rc, w, vobs=None):
    R = rc["R"]
    V = rc["Vobs"] if vobs is None else vobs
    Md = R * (V**2 - vbar2(rc)) / G
    dM = smooth_deriv(R, Md, w)
    return dM / (4 * np.pi * R**2)


def analyse(rc, w=5, dil=1.0, sig_fac=1 / np.sqrt(2), nmc=200):
    R, V = rc["R"], rc["Vobs"]
    rho = rho_dark(rc, w) * dil
    sig = V * sig_fac
    ok = (rho > 0) & (V > 0)
    # Monte Carlo significance of rho_d (errV independent per point)
    if nmc:
        sims = np.array([rho_dark(rc, w, V + rng.normal(0, 1, len(V)) * rc["eV"]) * dil
                         for _ in range(nmc)])
        sd = np.std(sims, axis=0)
        S = np.where(sd > 0, rho / sd, np.inf)
    else:
        S = np.full(len(R), np.nan)
    q = nl3(np.where(ok, rho, np.nan), sig, M0)
    return R, rho, sig, ok, q, S


def main():
    gals = read_mrt()
    sel = [g for g in gals if g["Q"] <= 2 and g["Inc"] >= 30]
    print("SPARC total", len(gals), "selected Q<=2, i>=30:", len(sel))
    rows = []
    for g in sel:
        rc = read_rotmod(g["name"])
        res = {}
        R, rho, sig, ok, q, S = analyse(rc, w=5)
        row = dict(name=g["name"], N=len(R), Npos=int(ok.sum()), Vflat=g["Vflat"],
                   L36=g["L36"], Rlast=R[-1])
        if ok.any():
            i = np.nanargmin(q)
            row.update(nl3_min=q[i], r_min=R[i], rho_min=rho[i], sig_min=sig[i], S_min=S[i])
            j = np.where(ok)[0][-1]
            row.update(nl3_last=q[j], last_is_last=bool(j == len(R) - 1), r_last_ok=R[j])
            # robust minimum: only points with rho_d detected at >= 2 sigma
            good = ok & (S >= 2)
            row["nl3_min_S2"] = np.nanmin(q[good]) if good.any() else np.nan
            row["nl3_median"] = np.nanmedian(q[ok])
            for thr in (1, 3):
                gd = ok & (S >= thr)
                row[f"nl3_min_S{thr}"] = np.nanmin(q[gd]) if gd.any() else np.nan
            gd = np.where(ok & (S >= 2))[0]
            row["nl3_last_S2"] = q[gd[-1]] if len(gd) else np.nan
        else:
            row.update(nl3_min=np.nan, nl3_last=np.nan, nl3_min_S2=np.nan)
        # robust alternative: mean dark density inside r, local ~ mean/3 (isothermal)
        Md = R * (rc["Vobs"]**2 - vbar2(rc)) / G
        rbar = Md / (4 / 3 * np.pi * R**3) / 3.0
        qb = nl3(np.where(rbar > 0, rbar, np.nan), sig, M0)
        row["nl3_min_mean3"] = np.nanmin(qb) if np.isfinite(qb).any() else np.nan
        row["nl3_last_mean3"] = qb[-1]
        # variants
        for tag, kw in [("w7", dict(w=7)), ("w0", dict(w=0)), ("dil2", dict(w=5, dil=0.5)),
                        ("sigV", dict(w=5, sig_fac=1.0))]:
            _, _, _, okv, qv, _ = analyse(rc, nmc=0, **kw)
            row["nl3_min_" + tag] = np.nanmin(qv) if okv.any() else np.nan
            row["nl3_last_" + tag] = qv[np.where(okv)[0][-1]] if okv.any() else np.nan
        # NFW inherited charge: Moster 2013 (capped M200 <= M*/N) + Dutton & Maccio 2014
        Ms = 0.5 * g["L36"] * 1e9
        M200u = moster_invert(Ms)
        for tag, M200 in [("nfwcap", min(M200u, Ms / N_MOS)), ("nfwfree", M200u)]:
            c = c200_DM14(M200)
            rs, rhos, r200 = nfw_from_Delta(M200, 200, c)
            rn = nfw_rho(R, rs, rhos)
            Vc = np.sqrt(G * nfw_mass(R, rs, rhos) / R + np.clip(vbar2(rc), 0, None))
            qn = nl3(rn, Vc / np.sqrt(2), M0)
            row["M200_" + tag] = M200
            row["nl3_min_" + tag] = qn.min()
            row["nl3_last_" + tag] = qn[-1]
            row["nl3_min_" + tag + "_dil2"] = qn.min() * 0.5
        row["cap_binding"] = bool(Ms / N_MOS < M200u)
        rows.append(row)

    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "name", k))
    with open(os.path.join(OUT, "sparc_nl3.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")

    # --- summary
    def mmax(col):
        v = np.array([r.get(col, np.nan) for r in rows], float)
        names = [r["name"] for r in rows]
        good = np.isfinite(v)
        mc = m_crit(v[good], M0)
        order = np.argsort(mc)
        nm = [names[k] for k in np.where(good)[0][order]]
        return dict(col=col, n=int(good.sum()), m_max=float(mc[order[0]]),
                    lowest5=[(nm[k], float(mc[order[k]]), float(v[good][order[k]])) for k in range(5)],
                    n_nondeg_2eV=int((v[good] < ZETA32).sum()),
                    n_nondeg_3eV=int((v[good] * (2 / 3) ** 4 < ZETA32).sum()),
                    median_nl3=float(np.median(v[good])),
                    p5_mcrit=float(np.percentile(mc, 5)), median_mcrit=float(np.median(mc)))
    summ = {c: mmax(c) for c in ["nl3_min", "nl3_last", "nl3_min_S2", "nl3_min_w7", "nl3_min_w0",
                                 "nl3_min_dil2", "nl3_min_sigV", "nl3_last_dil2", "nl3_last_sigV",
                                 "nl3_min_nfwcap", "nl3_last_nfwcap", "nl3_min_nfwfree",
                                 "nl3_min_nfwcap_dil2", "nl3_min_S1", "nl3_min_S3", "nl3_last_S2",
                                 "nl3_min_mean3", "nl3_last_mean3"]}
    summ["n_sel"] = len(sel)
    summ["n_no_positive"] = sum(1 for r in rows if r["Npos"] == 0)
    summ["n_cap_binding"] = sum(1 for r in rows if r["cap_binding"])
    summ["n_last_point_discarded"] = sum(1 for r in rows if r["Npos"] and not r["last_is_last"])
    json.dump(summ, open(os.path.join(OUT, "sparc_summary.json"), "w"), indent=1)
    for c, s in summ.items():
        print(c, s)


if __name__ == "__main__":
    main()
