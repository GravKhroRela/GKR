"""P5 - Tully-Fisher normalisation from Lambda.
(1) A_inf = 1/(G a0) with a0 = c H0 sqrt(Omega_L)/sqrt(24) (Planck 2018) and with the adopted a0.
(2) finite-radius factor of the law: point mass, V^4/(G M a0) at r = x r_M (exact law vs 1 + 5/8x).
(3) SPARC: predicted A at fixed slope 4 when V is read, as in the data, on the outer flat part
    (law with a0 = 1.132e-10, Ups_d = 0.5, Ups_b = 0.7, M_HI x 1.33), vs observed Vflat.
"""
import sys, os; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from lib1229 import *

MSUN_SI = 1.98847e30
def A_of(a0_si): return 1.0 / (G_SI * a0_si) * 1e12 / MSUN_SI      # Msun (km/s)^-4
Mpc = 3.0857e22
for H0p, OLp, lab in [(67.36, 0.6847, "Planck18 TT,TE,EE+lowE+lensing"), (67.66, 0.6889, "Planck18 + BAO")]:
    HL = H0p * np.sqrt(OLp)
    a0 = C_SI * HL * 1e3 / Mpc / np.sqrt(24)
    # error: sigma(H0)=0.54, sigma(OL)=0.0073 (treated independent -> upper bound)
    da = a0 * np.sqrt((0.54 / H0p)**2 + (0.5 * 0.0073 / OLp)**2)
    print(f"{lab}: H_L = {HL:.2f} km/s/Mpc, a0 = {a0:.4e} +- {da:.1e} m/s2, A_inf = 1/(G a0) = {A_of(a0):.1f} +- {A_of(a0)*da/a0:.1f} Msun km^-4 s^4")
print(f"adopted a0 = 1.132e-10: A_inf = {A_of(1.132e-10):.1f}")

print("\nFinite radius, point mass (exact law):  x = r/r_M,  V^4/(G M a0)  vs (1+5/8x)^2 and (1+1/2x)^2 [simple MOND]")
for x in [1, 2, 3, 5, 8, 10, 20]:
    gN = A0 / x**2
    g = gN + q_law(gN)
    val = (g / A0)**2 * x**2
    print(f"  x={x:>3}: {val:.4f}   (1+5/8x)^2={(1+5/(8*x))**2:.4f}   (1+1/2x)^2={(1+1/(2*x))**2:.4f}   chi=1/val={1/val:.3f}")

# ---- SPARC ----
SP = "/home/claude/depot_gkr/data/sparc"
tab = {}
for ln in open(os.path.join(SP, "SPARC_Lelli2016c.mrt")).read().splitlines():
    f = ln.split()
    if len(f) < 18: continue
    try:
        int(f[1]); vals = list(map(float, f[2:17])); Q = int(f[17])
    except ValueError: continue
    tab[f[0]] = dict(D=vals[0], Inc=vals[3], L=vals[5], MHI=vals[11], Vf=vals[13], eVf=vals[14], Q=Q)
rows = []
for n, t in tab.items():
    if t["Q"] > 2 or t["Inc"] < 30 or t["Vf"] <= 0: continue
    fn = os.path.join(SP, "rotmod", f"{n}_rotmod.dat")
    if not os.path.exists(fn): continue
    d = np.atleast_2d(np.loadtxt(fn, comments="#"))
    R, Vo, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    Mb = 0.5 * t["L"] * 1e9 + 1.33 * t["MHI"] * 1e9      # Ups_b ignored in Mb (bulge light inside L)
    gb = (Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)) / R
    ok = gb > 0
    Vp = np.full_like(R, np.nan)
    Vp[ok] = np.sqrt((gb[ok] + q_law_v(gb[ok])) * R[ok])
    # flat part: outer points where Vobs within 5% of Vflat (SPARC definition, approximately)
    sel = ok & (np.abs(Vo - t["Vf"]) < 0.05 * t["Vf"]) & (R >= 0.5 * R.max())
    if sel.sum() < 2: continue
    Vpf = np.nanmean(Vp[sel])
    rM = np.sqrt(G * Mb / A0)
    rows.append((Mb, t["Vf"], Vpf, np.mean(R[sel]) / rM))
a = np.array(rows)
Mb, Vf, Vpf, xr = a.T
print(f"\nSPARC galaxies used: {len(a)}")
print(f"  observed  A = median(Mb/Vflat^4) = {np.median(Mb/Vf**4):.1f} ; mean log -> {10**np.mean(np.log10(Mb/Vf**4)):.1f}")
print(f"  law, read like the data on the flat part: A = {np.median(Mb/Vpf**4):.1f} ; mean log -> {10**np.mean(np.log10(Mb/Vpf**4)):.1f}")
print(f"  A_inf = {A_of(1.132e-10):.1f} ; law chi = A_flat/A_inf = {np.median(Mb/Vpf**4)/A_of(1.132e-10):.3f}")
print(f"  radius of the flat-part points in units of r_M: median {np.median(xr):.2f}, 16-84%: {np.percentile(xr,16):.2f}-{np.percentile(xr,84):.2f}")
print(f"  point-mass prediction chi at median x: {1/(1+5/(8*np.median(xr)))**2:.3f}")
# fitted slope / intercept for comparison with Lelli+19 (log Mb = s log V + I)
for lab, VV in [("observed Vflat", Vf), ("law on flat part", Vpf)]:
    s, I = np.polyfit(np.log10(VV), np.log10(Mb), 1)
    print(f"  OLS log Mb vs log V ({lab}): slope {s:.2f}, intercept {I:.2f}")
