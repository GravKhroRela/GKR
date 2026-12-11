import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from model import *

print("V_inf =", np.sqrt(2 * G * KU / (np.pi * SIG**2)))
g = np.logspace(-6, 6, 25) * A0
e = np.max(np.abs(Vp_inv_fast(g) / Vp_inv(g) - 1))
print("Vp inverse table max rel err:", e)
print("deep limit q/sqrt(a0 g) at g=1e-4 a0:", Vp_inv(1e-4 * A0)[0] / np.sqrt(A0 * 1e-4 * A0))
print("U1(small)/(q^2/2):", U1(1e-4 * A0) / (0.5 * (1e-4 * A0)**2))

# Sersic deprojection: projected half-mass radius
for n in [0.76, 1.0, 1.81]:
    s = Sersic(1e8, 2.0, n)
    Rg = np.linspace(0, 40, 4001)[1:]
    z = np.concatenate([[0], np.logspace(-5, 2.5, 3000)])
    Sig = np.array([2 * np.trapezoid(s.rho(np.sqrt(R**2 + z**2)), z) for R in Rg])
    cumM = np.concatenate([[0], np.cumsum(0.5 * (Sig[1:] * Rg[1:] + Sig[:-1] * Rg[:-1]) * np.diff(Rg))]) * 2 * np.pi
    Rh = np.interp(0.5 * cumM[-1], cumM, Rg)
    # compare shape with Sersic
    S2 = s.Sigma2D(Rg); S2 *= Sig[np.argmin(abs(Rg - 2.0))] / S2[np.argmin(abs(Rg - 2.0))]
    sel = (Rg > 0.1) & (Rg < 8)
    print(f"n={n}: total M={cumM[-1]:.4e} (1e8), R_half,proj={Rh:.4f} (2.0), max |dlog Sigma| 0.05-4Re: {np.max(np.abs(np.log10(Sig[sel]/S2[sel]))):.3f}")

# Jeans virial check and aperture convergence
m = Member(4e8, 3.0, 1.0)
for model in ['pol', 'newt']:
    for beta in [0, 0.5]:
        s, v = sigma_ap(m, model, beta, 3.0, check=True)
        s2 = sigma_ap(m, model, beta, 3.0, N=3000)
        sinf = sigma_ap(m, model, beta, 600.0)
        r = make_grid(3.0, 4000); lnr = np.log(r)
        W = np.trapezoid(4 * np.pi * r**3 * m.s.rho(r) * gfield(m, r, model) * r, lnr) / 3 / m.s.Mb
        print(f"{model} beta={beta}: sigma_ap(Re)={s:.3f} (N=3000: {s2:.3f})  virial ratio={v:.5f}  sigma_ap(inf)={sinf:.3f} vs W/3M={np.sqrt(W):.3f}")
print("deep-MOND estimator (4/81 G M a0)^1/4 =", (4 / 81 * G * 4e8 * A0)**0.25)
