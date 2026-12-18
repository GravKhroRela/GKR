"""1219 / V - Q3 controls (b), (d) for the dipole forms, with k fixed by the Milky Way (v2, l = l_K):
   n = 2 (k < 0):  k = -1.5 ... -9.8   (|k| l_K = 540 ... 3400 kpc)
   n = 3/2 (k<0):  k = -0.5 ... -2.9
   n = 1/2 (k>0):  k = +0.006 ... +0.063
Volume form of the term (exact, by parts):  e_d == -lam (1/r^2) d_r(r^2 Ghat)  (+ divergence), so
   - in a uniform-lam region it is a pure divergence: no force, no source (law, criticality untouched);
   - at lam = 0 it enters the stability (birth) operator of u at the same order as the latent heat;
   - on a wall it is the pressure p_d = (2/R)(1-n) Ghat(q_R) (thin wall, charge-free).
(d1) groups and clusters (inherited NFW, Dutton-Maccio 2014 c(M), charge = (1-f_b) NFW):
      local selection Delta_sel = U1(q)/4piG - rho sig*^2 + Pi(1); wall radius without (Delta_sel = 0) and with
      the dipole pressure (Delta_sel = p_d, bulk metastable Delta_sel < q^2/8piG).
(d2) dwarfs: birth (Hardy) threshold of a cored isothermal charge halo, with and without the n=2 term.
(b)  nucleation in a uniform overdensity: surface term per unit volume 3 Ghat/R.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from lib1219 import *

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

EUNIT = A0**2 * ELLK / FOURPIG
FB = 0.157
h = H0 / 100

def Ghat(q, n, k): return k * EUNIT * (q / A0)**n

def nfw(M200):
    c = 10**(0.905 - 0.101 * np.log10(M200 * h / 1e12))
    R200 = (3 * M200 / (4 * np.pi * 200 * RHOCRIT))**(1 / 3)
    rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    rhos = M200 / (4 * np.pi * rs**3 * m(c))
    Menc = lambda r: 4 * np.pi * rhos * rs**3 * m(r / rs)
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs)**2)
    R500 = brentq(lambda r: Menc(r) - 500 * RHOCRIT * 4 / 3 * np.pi * r**3, 1e-3 * R200, R200)
    return c, R200, R500, Menc, rho

P("(d1) groups / clusters.  R_old: outermost Delta_sel<0 ; R_new: outermost wall radius R with Delta_sel(R) + 2 gamma0/R < p_d(R),")
P("     bulk metastable (Delta_sel < q^2/8piG) on all of [0, R]; grid up to 6 R500")
P("     (radii in units of R500; '-' = none).  Pi(1) = Pi0/2 (relaxed clock).")
cases = [("n=2 ", 2.0, [-1.5, -4.2, -9.8]), ("n=3/2", 1.5, [-0.5, -2.9]), ("n=1/2", 0.5, [0.006, 0.063])]
hdr = "   M200       c    R500 | R_old  | " + " | ".join(f"{nm} k={k:+g}" for nm, n, ks in cases for k in ks)
P(hdr)
for M200 in [1e12, 3e12, 5e12, 1.2e13, 2.5e13, 1e14, 1e15]:
    c, R200, R500, Menc, rho = nfw(M200)
    r = np.geomspace(0.01 * R500, 6 * R500, 8000)
    q = G * (1 - FB) * Menc(r) / r**2
    rc = (1 - FB) * rho(r)
    ok = q < A0 * (1 - 1e-9)
    qq = np.where(ok, q, A0 * 0.999)
    D = np.where(ok, U1(qq) / FOURPIG - rc * SIGS**2 + Pi(1.0), np.inf)
    Bq = q**2 / (2 * FOURPIG)
    neg = np.where(D < 0)[0]
    Rold = r[neg[-1]] / R500 if len(neg) else None
    row = f" {M200:8.1e} {c:5.2f} {R500:6.0f} | " + (f"{Rold:5.2f}" if Rold else "  -  ") + "  | "
    cells = []
    for nm, n, ks in cases:
        for k in ks:
            pd = (2 / r) * (1 - n) * Ghat(q, n, k)
            meta = D < Bq                       # bulk lam = 1 at least metastable
            first_bad = np.argmax(~meta) if np.any(~meta) else len(r)
            wallok = (D + 2 * GAM0 / r < pd)    # wall can be held (tension gamma0 included)
            idx = np.where(wallok[:first_bad])[0]
            cells.append(f"{r[idx[-1]]/R500:6.2f}" if len(idx) else "   -  ")
    P(row + " | ".join(f"{x:>{len(nm)+len(f' k={k:+g}')}}" for x, (nm, k) in zip(cells, [(a, kk) for a, n, ks in cases for kk in ks])))
P("   (article v27: polarisable to 1.9 R500 at 5e12, 0.24 R500 at 1.2e13, nowhere above ~2.5e13)")

P("\n(d2) dwarfs: birth threshold V_crit (cored isothermal charge, rho = rho0/(1+(r/rc)^2), u = 0 at R).")
P("     operator  -K_u chi'' + (pi^2/2) W chi,  W = Pi0 - sig*^2 rho + P_q(0) - D_d,  D_d = (1/r^2) d_r(r^2 Ghat)  [n=2: Ghat = k l_K q^2/4piG]")
def mu_min(Vinf, rc, R, k):
    n_ = 3000
    r = np.linspace(R / n_, R * (1 - 1 / n_), n_)
    dr = r[1] - r[0]
    rho0 = Vinf**2 / (FOURPIG * rc**2)
    x = r / rc
    rho = rho0 / (1 + x**2)
    M = 4 * np.pi * rho0 * rc**3 * (x - np.arctan(x))
    q = np.minimum(G * M / r**2, 0.999 * A0)
    Mp = 4 * np.pi * r**2 * rho
    qp = G * Mp / r**2 - 2 * q / r
    Pq0 = (V(q) + q**2) / FOURPIG
    Dd = (k * ELLK / FOURPIG) * (2 * q**2 / r + 2 * q * qp)      # (1/r^2) d_r (r^2 k l q^2/4piG)
    W = PI0 - SIGS**2 * rho + Pq0 - Dd          # u-equation source is -(1/r^2) d_r(r^2 Ghat)
    diag = 2 * KU / dr**2 + (np.pi**2 / 2) * W
    off = -KU / dr**2 * np.ones(n_ - 1)
    return eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))[0][0]
def vcrit(rc, R, k):
    f = lambda V: mu_min(V, rc, R, k)
    try:
        return brentq(f, 2.0, 300.0, xtol=1e-3)
    except ValueError:
        return np.inf if f(300.0) > 0 else np.nan
Vinf_th = np.sqrt(2 * G * KU / (np.pi * SIGS**2))
P(f"     singular isothermal threshold V_inf = sqrt(2 G K_u / pi sig*^2) = {Vinf_th:.2f} km/s")
P("     rc   R  |  V_crit(k=0)  k=-1.5   k=-4.2   k=-9.8  (km/s)")
for rc, R in [(0.1, 30.0), (0.3, 3.0), (0.5, 10.0), (1.0, 10.0), (1.0, 30.0), (2.0, 30.0)]:
    vs = [vcrit(rc, R, k) for k in (0.0, -1.5, -4.2, -9.8)]
    P(f"   {rc:4.1f} {R:4.0f} | " + "   ".join((f"{v:7.2f}" if np.isfinite(v) else "  >300 ") for v in vs))
P("   ('>300': mu_min > 0 up to V = 300 km/s, no birth from lam = 0: the q^2 cost of the core/cusp, (1/r^2)(r^2 |Ghat|)' > 0,")
P("    grows like V^4 while the latent heat grows like V^2)")

P("\n(d2') same, n=1/2 (k=+0.006, +0.063) and n=3/2 (k=-0.5,-2.9): bulk source ratio to latent heat in a singular")
P("      isothermal halo: R_s = -(2-n) k l_K a0 (q/a0)^(n-1) / sig*^2  (negative = extra gain)")
for n, ks in [(0.5, [0.006, 0.063]), (1.5, [-0.5, -2.9]), (2.0, [-1.5, -9.8])]:
    for k in ks:
        vals = [-(2 - n) * k * ELLK * A0 * (qa)**(n - 1) / SIGS**2 for qa in (0.003, 0.01, 0.03)]
        P(f"   n={n} k={k:+g}:  q/a0 = 0.003, 0.01, 0.03  ->  R_s = " + ", ".join(f"{v:+.2f}" for v in vals))

P("\n(b) nucleation in a uniform overdensity delta (charge mean 0.26 rho_crit): surface term per unit volume 3 Ghat(q_R)/R")
rbar = 0.26 * RHOCRIT
for delta in (12.6, 25.1):
    for R in (300.0, 1000.0, 3000.0):
        qR = (4 * np.pi / 3) * G * rbar * delta * R
        s = []
        for n, k in [(2.0, -1.5), (2.0, -9.8), (0.5, 0.006), (0.5, 0.063)]:
            s.append(f"n={n},k={k:+g}: {-3*Ghat(qR, n, k)/R/PI0:+.2e}")
        P(f"   delta={delta:5.1f} R={R:5.0f} kpc  q/a0={qR/A0:.1e} | " + " ; ".join(s) + "  [Pi0; + = cost]")
P("   compare: net selection energy density at birth ~ Pi0 (latent heat 25 rho_bar sig*^2 = %.2f Pi0)" % (25.1 * rbar * SIGS**2 / PI0))

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
