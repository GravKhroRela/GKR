"""Q2: Mistele+2024 'All', 4 bins. chi2 (diag: stat+syst in quadrature; and full covariance as a variant)
of 'law to r_ex then Newtonian with all the domain charge' (ex) vs the law alone (law).
Variants: inventory x1/x2, hot CGM on/off, 0.2 dex halo scatter, 2-halo term."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
R, bins = load_all()
genv = make_genv()
xg, wg = np.polynomial.hermite_e.hermegauss(5); wg = wg / wg.sum()

def V2(k, fac, cgm, scat, model):
    Mb = 10**LMB[k]; fc = FCGM[k] if cgm else 0.0
    M0 = fac * H.M200_of_Mb(Mb)
    if scat == 0:
        return Inv(Mb, fac, fc).V(R, model)**2
    return sum(w * Inv(Mb, fac, fc, M200=M0 * 10**(scat * x)).V(R, model)**2 for x, w in zip(xg, wg))

def stats(cgm, scat, env, fac):
    res = {}
    for model in ("law", "ex"):
        c3 = c1 = cc3 = cc1 = 0.0; num = den = 0.0; pb = []
        for k, (V, es, sy) in enumerate(bins):
            m2 = V2(k, fac, cgm, scat, model)
            if env: m2 = m2 + np.array([genv(r, BIAS[k]) for r in R])
            mod = np.sqrt(m2); ok = np.isfinite(V)
            e = np.sqrt(es**2 + sy**2); d = V - mod
            s3 = ok & (R <= 300); s1 = ok & (R <= 1000); so = ok & (R > 300) & (R <= 1000)
            c3 += np.sum((d / e)[s3]**2); c1 += np.sum((d / e)[s1]**2)
            num += np.sum(d[so] / e[so]**2); den += np.sum(1 / e[so]**2)
            zb = np.sum(d[so] / e[so]**2) / np.sqrt(np.sum(1 / e[so]**2)); pb.append(zb)
            C = cov(R[ok], V[ok], es[ok], sy[ok]); Rk = R[ok]; dk = d[ok]
            for sel, tag in ((Rk <= 300, 3), (Rk <= 1000, 1)):
                Ci = np.linalg.inv(C[np.ix_(sel, sel)]); val = dk[sel] @ Ci @ dk[sel]
                if tag == 3: cc3 += val
                else: cc1 += val
        res[model] = dict(c3=c3, c1=c1, cc3=cc3, cc1=cc1, z=num / np.sqrt(den), zb=pb)
    return res

print("data: 'All', R<=300: 32 points; 300<R<=1000: 16 points. diag = stat (+) syst; cov = ring deprojection covariance (881/882 code) + syst")
print("z = weighted mean deficit (data - model) over 300 < R <= 1000 kpc, in sigma (diag)")
print("CGM scat env fac | model | chi2diag<=300  chi2diag<=1Mpc | chi2cov<=300 chi2cov<=1Mpc | z(300-1000) | z per bin")
for cgm in (0, 1):
    for env in (0, 1):
        for scat in (0.0, 0.2):
            for fac in (1, 2):
                r = stats(cgm, scat, env, fac)
                for m in ("law", "ex"):
                    if m == "law" and fac == 2: continue    # the law alone does not depend on the inventory
                    q = r[m]
                    print(f" {cgm}  {scat:.1f}  {env}   x{fac} | {m:3s} | {q['c3']:7.1f} {q['c1']:7.1f} | {q['cc3']:7.1f} {q['cc1']:7.1f} | {q['z']:+5.2f} | " +
                          " ".join(f"{z:+5.2f}" for z in q['zb']), flush=True)
