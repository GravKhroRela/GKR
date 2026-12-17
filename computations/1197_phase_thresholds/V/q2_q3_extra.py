"""Extra: transition radius r_x (h=p) vs mass, ellipticals profiles, sigma* sensitivity, h>=1 zones."""
import numpy as np
from scipy.optimize import brentq
from halos import *


def M200_from_M500(M500, charge="inherited"):
    return 10**brentq(lambda l: np.log10(Halo(10**l, charge).M500 / M500), 10, 16)


print("Transition radii where h = p (inherited charge), grid 1e-3 R500 .. 3 R200 (grid end = 3 R200)")
print(f"{'M500':>9} {'M200':>9} {'R500':>6} | h=p radii [R500]            | outer open limit [R500] | max h")
for M500 in [1e12, 2e12, 3e12, 3.1e12, 5e12, 7e12, 1e13, 1.2e13, 1.7e13, 2.5e13, 5e13, 1e14, 5e14, 1e15]:
    M200 = M200_from_M500(M500)
    H = Halo(M200)
    rg = np.logspace(np.log10(1e-3 * H.R500), np.log10(3 * H.R200), 4000)
    b, h, p = H.fields(rg)
    d = np.sign(h - p)
    idx = np.where(d[:-1] != d[1:])[0]
    xs = [rg[i] / H.R500 for i in idx]
    op, Gq, *_ = H.selection(rg)
    eff = op & (h < p)
    lim = rg[np.where(eff)[0][-1]] / H.R500 if eff.any() else np.nan
    print(f"{M500:9.2e} {M200:9.2e} {H.R500:6.0f} | {', '.join(f'{x:.3g}' for x in xs):27s} | {lim:8.3g} | {h.max():.3f}")

print("\nsigma* sensitivity of the effective open region inside R200 (inherited): fraction of grid inside R200 that is open&h<p")
import core
for s in [0.0, 124.0, 248.0, 496.0]:
    core.SIGMA_STAR = s
    import halos
    halos.SIGMA_STAR = s
    fr = []
    for M200 in [1e12, 5e12, 1e13, 3e13, 1e14, 1e15]:
        H = Halo(M200)
        rg = np.logspace(np.log10(1e-3 * H.R500), np.log10(H.R200), 2000)
        op, Gq, b, h, p = H.selection(rg)
        fr.append(f"{np.mean(op & (h < p)) - np.mean(h < p):+.3f}")
    print(f"  sigma*={s:5.0f}: (open&h<p) - (h<p) fractions:", fr)
halos.SIGMA_STAR = core.SIGMA_STAR = 248.0

print("\nEllipticals (benchmark M500 = 2-5e12, law to ~15 R_e): M_pred/M_law profile, inherited charge")
print(f"{'M500':>8} {'gas':>4} {'R_e kpc':>7} | " + " ".join(f"{k:>7}" for k in ["1Re", "3Re", "5Re", "10Re", "15Re", "R500"]))
for M500 in [2e12, 2.5e12, 2.99e12, 3.01e12, 4e12, 5e12]:
    for ch in ["inherited", "full"]:
        H = Halo(M200_from_M500(M500, ch), ch)
        Re = 1.8153 * H.a_h
        rr = np.array([Re, 3 * Re, 5 * Re, 10 * Re, 15 * Re, H.R500])
        rat, *_ = H.ratio_pred_law(rr)
        print(f"{M500:8.2e} {str(H.has_gas):>5} {Re:7.2f} | " + " ".join(f"{x:7.3f}" for x in rat) + f"  [{ch}]")
    # alternative: gas also below 3e12 (variant, not protocol)
print("\nVariant (not protocol): hot gas model applied also below M500 = 3e12 (same f_gas law)")
class HaloG(Halo):
    def __init__(self, M200, charge="inherited"):
        super().__init__(M200, charge, gas=True)
        if not self.has_gas:
            self.has_gas = True
            self.fgas500 = 0.125 * (self.M500 / 1e15)**0.135
            self.rc = 0.1 * self.R500
            self.Kgas = self.fgas500 * self.M500 / (self.R500 - self.rc * np.arctan(self.R500 / self.rc))
for M500 in [5e11, 1e12, 2e12, 3e12, 5e12, 1e13]:
    lo = brentq(lambda l: np.log10(HaloG(10**l).M500 / M500), 10, 16)
    H = HaloG(10**lo)
    b, h, p = H.fields(np.array([0.1 * H.R500, H.R500, H.R200]))
    Re = 1.8153 * H.a_h
    rat, *_ = H.ratio_pred_law(np.array([15 * Re, H.R500]))
    print(f"  M500={M500:.1e}: h/p(0.1R500,R500,R200)= {h[0]/p[0]:.3f} {h[1]/p[1]:.3f} {h[2]/p[2]:.3f}; Mp/Ml(15Re, R500)= {rat[0]:.3f} {rat[1]:.3f}")
