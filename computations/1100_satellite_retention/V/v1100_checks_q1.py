"""Checks of the constitutive functions and Q1 numbers (retention / expulsion)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp
from v1100_core import *

print("a0 = %.1f (km/s)^2/kpc" % A0)
# 1. V' = U1' - p (numerical derivative of the closed form U1)
for x in [0.01, 0.1, 0.3, 0.6, 0.9]:
    p = x * A0; h = 1e-6 * A0
    d = (U1(p + h) - U1(p - h)) / (2 * h)
    print("p/a0=%.2f  U1'-p=%.6e  V'=%.6e" % (x, d - p, Vp(p)))
# 2. law: g = g_b + q with V'(q)=g_b, vs parametric eq:loi (B=6a0)
B = 6 * A0
for y in [0.01, 0.05, 0.2, 1.0]:
    D = y * (np.sqrt(1 + 9 * y * y) - 3 * y)
    gN = 2 * B * (y - D); g = B * (2 * y - D)
    q = Vp_inv(gN)
    print("y=%.2f  g_law(param)=%.6e  g_b+q=%.6e" % (y, g, gN + q))

rows = load()
Mmw = 6e10
print("\n== Q1: host linear response coefficients at d_GC (M_MW=6e10, point mass) ==")
for d in rows:
    gbh = G * Mmw / d['dGC']**2
    ph = Vp_inv(gbh)
    nupar = Vpp(ph); nuperp = Vp(ph) / ph
    gh = gbh + ph
    # Plummer stars at M/L=2
    Ms = 10**d['logMs']; a = d['rh_sph'] / 1e3; r12 = 4 / 3 * a
    gs_max = gplum(a / np.sqrt(2), Ms, a)
    Mw = 3 * d['sig']**2 * r12 / G          # Wolf mass
    # time for host field to separate charge from stars by r_1/2
    tsep = np.sqrt(2 * r12 / (gh - gs_max)) * KMS_KPC_TO_MYR if gh > gs_max else np.inf
    print("%-9s gbh/a0=%.4f ph/a0=%.4f nu_par=%.3f nu_perp=%.3f gh/a0=%.4f "
          "gs_max/gh=%.3f M*/M_W=%.3f  a_cm/gh=M*/M_W=%.3f t_sep=%.0f Myr"
          % (d['nom'], gbh / A0, ph / A0, nupar, nuperp, gh / A0, gs_max / gh, Ms / Mw, Ms / Mw, tsep))

print("\n== Q1: Lagrangian shell model of the inherited charge excess ==")
print("inherited charge: cored isothermal rho0/(1+(r/rc)^2), rc=r12/2, truncated at 10 r12,")
print("normalised so that M_c(<r12)+M*(<r12) = Wolf mass. Host isotropic-averaged support.")


def R_in(ps, ph, n=64):
    """orientation-averaged inward component of V'(|P|)P^ - V'(ph)z^, P = ph z - ps r^"""
    mu, w = np.polynomial.legendre.leggauss(n)
    ps = np.atleast_1d(ps)[:, None]
    P = np.sqrt(ph**2 + ps**2 - 2 * ph * ps * mu)
    P = np.minimum(P, A0 * (1 - 1e-12))
    val = Vp(P) * (ps - ph * mu) / np.maximum(P, 1e-300)
    return 0.5 * (val * w).sum(axis=1)


res_q1 = []
for d in rows:
    gbh = G * Mmw / d['dGC']**2; ph = Vp_inv(gbh)
    Ms = 10**d['logMs']; a = d['rh_sph'] / 1e3; r12 = 4 / 3 * a
    Mw = 3 * d['sig']**2 * r12 / G
    Mc12 = Mw - Mplum(r12, Ms, a)
    rc = r12 / 2; rt = 10 * r12
    Mshape = lambda r: r - rc * np.arctan(r / rc)
    norm = Mc12 / Mshape(r12)
    N = 400
    redges = np.linspace(0, rt, N + 1)
    Medges = norm * Mshape(redges)
    m = np.diff(Medges)
    r0 = 0.5 * (redges[1:] + redges[:-1])
    psmax = (G * norm * Mshape(r0) / r0**2).max()

    def rhs(t, y):
        r = np.abs(y[:N]) + 1e-6; v = y[N:]
        order = np.argsort(r)
        Menc = np.empty(N); Menc[order] = np.cumsum(m[order]) - 0.5 * m[order]
        ps = G * Menc / r**2
        acc = R_in(ps, ph) - gplum(r, Ms, a)   # outward
        return np.concatenate([v, acc])

    T = 2000.0 / KMS_KPC_TO_MYR     # 2 Gyr in kpc/(km/s)
    tt = np.linspace(0, T, 401)
    sol = solve_ivp(rhs, (0, T), np.concatenate([r0, np.zeros(N)]), t_eval=tt, rtol=1e-6, atol=1e-8)
    Min = np.array([m[np.abs(sol.y[:N, i]) < r12].sum() for i in range(len(tt))])
    # equilibrium charge inside r12 (isotropic-averaged local): R_in(p)=gplum  at r12
    p_eq = brentq(lambda p: R_in(p, ph)[0] - gplum(r12, Ms, a), 0, 0.99 * A0)
    Meq = p_eq * r12**2 / G
    target = Meq + 0.5 * (Mc12 - Meq)
    i_half = np.argmax(Min < target) if (Min < target).any() else -1
    t_half = tt[i_half] * KMS_KPC_TO_MYR if i_half >= 0 else np.inf
    rho_c = Mc12 / (4 / 3 * np.pi * r12**3)
    nu_eff = R_in(G * Mc12 / r12**2, ph)[0] / (G * Mc12 / r12**2)
    t_est = 1 / np.sqrt(4 * np.pi * G * rho_c * nu_eff) * KMS_KPC_TO_MYR
    res_q1.append((d['nom'], psmax / A0, Mc12, Meq, t_half, Min.min(), Min[-1], t_est, nu_eff))
    print("%-9s ps_max/a0=%.3f Mc(<r12)=%.2e  M_eq=%.2e (%.0f%%)  t_half=%.0f Myr  "
          "min Mc(<r12)=%.2e  Mc(<r12,2Gyr)=%.2e  t_est=(4piG rho nu)^-1/2=%.0f Myr nu_eff=%.2f"
          % (d['nom'], psmax / A0, Mc12, Meq, 100 * Meq / Mc12, t_half, Min.min(), Min[-1], t_est, nu_eff))

print("\n== m: quantum lengths (m enters nowhere else in the equilibrium) ==")
hbar = 1.0546e-34; eV = 1.602e-19; c = 2.998e8; Gsi = 6.674e-11; Msun = 1.989e30
for mc2 in [2e-20, 4e-3, 1.8]:
    mkg = mc2 * eV / c**2
    lam = hbar / (mkg * 10e3) / (KPC_M)  # reduced de Broglie at 10 km/s, kpc
    rho = 0.1 * Msun / (KPC_M / 1e3)**3   # 0.1 Msun/pc^3
    lJ = (hbar**2 / (Gsi * rho * mkg**2))**0.25 / KPC_M
    print("mc2=%.1e eV  hbar/(m*10km/s)=%.2e kpc  quantum Jeans (0.1 Msun/pc3)=%.2e kpc" % (mc2, lam, lJ))
