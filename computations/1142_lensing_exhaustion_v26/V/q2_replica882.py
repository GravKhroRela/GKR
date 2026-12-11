"""Q2 control: replicate the programme's earlier lensing set-up (882: Kravtsov form applied to M_b directly,
CGM fraction of that M200, 0.2 dex scatter, 2-halo term) with the law and the 'ex' model, to locate the article's numbers."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
def fx(x,al=-1.750,de=4.290,ga=0.595): return -np.log10(10**(al*x)+1)+de*np.log10(1+np.exp(x))**ga/(1+np.exp(10**(-x)))
def Mh882(Mb): return 10**brentq(lambda lm: 11.43-1.663+fx(lm-11.43)-fx(0)-np.log10(Mb),9.5,16.5)
R, bins = load_all(); genv = make_genv()
xg, wg = np.polynomial.hermite_e.hermegauss(5); wg = wg / wg.sum()
class Inv882(Inv):
    pass
def mk(Mb, M200, fc):
    h = Inv(Mb, M200=M200)          # inventory with this M200
    # CGM tied to this M200 (as in 882)
    R200 = h.R200; h.R200g = R200; h.rc = 0.1 * R200
    xx = np.linspace(0, 10, 4001); f = (1 + xx**2)**(-1.5 * BETA) * xx**2
    h._xx = xx; h._cum = np.concatenate([[0], np.cumsum(0.5 * np.diff(xx) * (f[1:] + f[:-1]))])
    h.Mcgm_tot = fc * FB * M200
    h.rex = brentq(lambda r: h.Mlaw(r) - h.Mdom, 0.5, 1e5)
    return h
for scat, env in ((0.2, 1), (0.2, 0), (0.0, 0)):
    out = {}
    for model in ("law", "ex"):
        cd3 = cc3 = cd1 = 0; num = den = 0; rx = []
        for k, (V, es, sy) in enumerate(bins):
            Mb = 10**LMB[k]; M0 = Mh882(Mb)
            m2 = sum(w * mk(Mb, M0 * 10**(scat * x), FCGM[k]).V(R, model)**2 for x, w in zip(xg, wg)) if scat else mk(Mb, M0, FCGM[k]).V(R, model)**2
            rx.append(mk(Mb, M0, FCGM[k]).rex)
            if env: m2 = m2 + np.array([genv(r, BIAS[k]) for r in R])
            d = V - np.sqrt(m2); ok = np.isfinite(V); e = np.sqrt(es**2 + sy**2)
            s3 = ok & (R <= 300); so = ok & (R > 300) & (R <= 1000)
            cd3 += np.sum((d / e)[s3]**2); cd1 += np.sum((d / e)[ok & (R <= 1000)]**2)
            num += np.sum(d[so] / e[so]**2); den += np.sum(1 / e[so]**2)
            C = cov(R[ok], V[ok], es[ok], sy[ok]); sel = R[ok] <= 300
            cc3 += d[ok][sel] @ np.linalg.inv(C[np.ix_(sel, sel)]) @ d[ok][sel]
        print(f"scat={scat} env={env} {model:3s}: chi2diag<=300 {cd3:6.1f}  chi2cov<=300 {cc3:6.1f}  chi2diag<=1Mpc {cd1:6.1f}  z(300-1000) {num/np.sqrt(den):+5.2f}  r_ex(central) " + " ".join(f"{x:.0f}" for x in rx))
