#!/usr/bin/env python3
"""1115 V -- Q3: family of barred discs at fixed geometry (R_d = 3 kpc, R_bar = 4 kpc,
R_CR = 1.2 R_bar initially), disc mass varied so that g(R_CR)/a0 spans 0.4-10.
Law in the algebraic (thin disc, scalar amplification) form, as checked in 1113 (1-3 %):
 midplane g_b(R) of an exponential disc (+ 10 % Hernquist bulge), q = V'^-1(g_b),
 rho_sph(r) = d(q r^2)/dr / (4 pi G r^2), layer Sigma_L = (nu(w)-1) Sigma_b capped at a0/2piG,
 round part = rho_sph - Sigma_L/(2r) (shell average of the layer removed)."""
import pickle, numpy as np
from scipy.special import i0, i1, k0, k1
from lib1115 import G, A0, Vp, Vpp, q_of_gb

RD, RBAR = 3.0, 4.0
r = np.arange(0.25, 30.01, 0.125)

def model(Md, fb=0.1, ab=0.6):
    y = r / (2 * RD)
    S0 = Md / (2 * np.pi * RD ** 2)
    Vd2 = 4 * np.pi * G * S0 * RD * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))
    Mb = fb * Md
    Vb2 = Vd2 + G * Mb * r / (r + ab) ** 2
    gb = Vb2 / r
    q = q_of_gb(gb)
    g = gb + q
    Mph = q * r ** 2 / G
    rho_sph = np.gradient(Mph, r) / (4 * np.pi * r ** 2)
    Sb = S0 * np.exp(-r / RD)
    w = np.hypot(gb, 2 * np.pi * G * Sb)
    qw = q_of_gb(w)
    SL = np.minimum(qw / w * Sb, A0 / (2 * np.pi * G))
    rho_round = np.maximum(rho_sph - SL / (2 * r), 0.2 * rho_sph)
    return dict(r=r, gb=gb, q=q, g=g, Vc=np.sqrt(g * r), Vb=np.sqrt(gb * r),
                rho_sph=rho_sph, rho_round=rho_round, Sigma_layer=SL, Sigma_b=Sb, Md=Md)

if __name__ == "__main__":
    fam = {}
    print(" Md       V(RCR)  g/a0(RCR)  nu    f_ph   rho_sph(RCR)  rho_b,sph-eq   Sigma_L(RCR)")
    for Md in [2e9, 5e9, 1e10, 2e10, 4e10, 7e10, 1.2e11]:
        m = model(Md)
        RCR = 1.2 * RBAR
        k = np.argmin(abs(m["r"] - RCR))
        nu = m["g"][k] / m["gb"][k]
        m["RCR"] = RCR; m["gRCR"] = m["g"][k] / A0; m["fph"] = 1 - 1 / nu
        fam[f"Md={Md:.0e}"] = m
        print(f" {Md:.1e}  {m['Vc'][k]:6.1f}  {m['g'][k]/A0:6.2f}   {nu:5.2f}  {1-1/nu:5.2f}  {m['rho_sph'][k]/1e9:.4f}"
              f"        {m['gb'][k]/(4*np.pi*G*RCR)/1e9:.4f}      {m['Sigma_layer'][k]/1e6:6.1f}")
    pickle.dump(fam, open("family.pkl", "wb"))
