"""Compare the pocket profiles (q2_obs.pkl) with SPARC extents and Mistele+2024 lensing V_c ('All' sample, 4 mass bins)."""
import pickle, numpy as np
from sparc_extent import load
res = pickle.load(open("q2_obs.pkl", "rb"))
Vs = sorted({k[2] for k in res}); facs = sorted({k[0] for k in res}); Ks = sorted({k[1] for k in res}, reverse=True)

# --- SPARC: fraction of galaxies whose last point lies beyond the onset of a >10% (>5%) bump
gal = load(3)
print("SPARC (175 galaxies, Q<=3): fraction with R_last beyond the onset of a V_c excess >10% [>5%] over the law")
print("fac  K/KU   all      V_f<50    50-100    100-200   >=200")
for fac in facs:
    for k in Ks:
        on11 = np.array([res[(fac, k, V)]["on11"] for V in Vs]); on05 = np.array([res[(fac, k, V)]["on05"] for V in Vs])
        f = lambda Vf, on: np.exp(np.interp(np.log(Vf), np.log(Vs), np.log(np.minimum(on, 1e5))))
        hit = np.array([R > f(Vf, on11) for (_, Vf, R, _) in gal]); hit5 = np.array([R > f(Vf, on05) for (_, Vf, R, _) in gal])
        Vf = np.array([g[1] for g in gal])
        s = lambda lo, hi: f"{hit[(Vf>=lo)&(Vf<hi)].mean():4.2f}[{hit5[(Vf>=lo)&(Vf<hi)].mean():4.2f}]"
        print(f"{fac:2d} {k:7.4f}  {hit.mean():4.2f}[{hit5.mean():4.2f}]  {s(0,50)}  {s(50,100)}  {s(100,200)}  {s(200,999)}")

# --- lensing: Mistele+2024 Table 1, 'All'
rows = [l for l in open("/home/claude/depot_gkr/data/web/mistele24_table1_mrt.txt").read().splitlines() if l[:24].strip() == "All"]
def fld(l, a, b):
    s = l[a - 1:b].strip(); return float(s) if s else np.nan
R = np.array([fld(l, 26, 32) for l in rows])
bins = []
for j, (a, b, c, d) in enumerate([(34, 39, 41, 46), (55, 60, 62, 67), (76, 81, 83, 88), (97, 102, 104, 109)]):
    V = np.array([fld(l, a, b) for l in rows]); es = np.array([fld(l, c, d) for l in rows]); sy = np.array([fld(l, d + 2, d + 7) for l in rows])
    bins.append((V, np.sqrt(es**2 + sy**2)))
print("\nLensing (Mistele+2024, All): chi2 over R<=300 kpc (8 pts/bin, 32 total) and R<=1 Mpc; V of each bin fitted to the law (flat, r<=300)")
Vfit = []
for V, e in bins:
    s = (R <= 300) & np.isfinite(V)
    Vfit.append(np.sum(V[s] / e[s]**2) / np.sum(1 / e[s]**2))
print("bin V_flat fitted:", " ".join(f"{v:.0f}" for v in Vfit))
def model(fac, k, V0, which):
    # interpolate the profile ratio in V (log), at radii R
    Vg = np.array(Vs); i = np.clip(np.searchsorted(Vg, V0), 1, len(Vg) - 1)
    out = []
    for VV in (Vg[i - 1], Vg[i]):
        p = res[(fac, k, VV)]
        out.append(np.interp(R, p["rg"], p[which] / VV))
    w = (np.log(V0) - np.log(Vg[i - 1])) / (np.log(Vg[i]) - np.log(Vg[i - 1]))
    return V0 * ((1 - w) * out[0] + w * out[1])
print("fac  K/KU   chi2(<=300): pocket  law-to-r_ex | chi2(<=1Mpc): pocket law | max V_pocket/V_flat in 30-300 kpc per bin")
for fac in facs:
    for k in Ks:
        c3p = c3l = c1p = c1l = 0; mx = []
        for (V, e), V0 in zip(bins, Vfit):
            mp = model(fac, k, V0, "Vc"); ml = model(fac, k, V0, "Vl")
            s3 = (R <= 300) & np.isfinite(V); s1 = (R <= 1000) & np.isfinite(V)
            c3p += np.sum(((V - mp) / e)[s3]**2); c3l += np.sum(((V - ml) / e)[s3]**2)
            c1p += np.sum(((V - mp) / e)[s1]**2); c1l += np.sum(((V - ml) / e)[s1]**2)
            mx.append(np.max(mp[s3]) / V0)
        print(f"{fac:2d} {k:7.4f}   {c3p:8.1f} {c3l:8.1f}   | {c1p:8.1f} {c1l:8.1f} | " + " ".join(f"{m:4.2f}" for m in mx))
