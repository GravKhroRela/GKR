"""Dossier 1219 - verifier V. Independent library (does not import lib1216).

Units: kpc, km/s, Msun; energy densities in Msun (km/s)^2 / kpc^3; tensions (energy/area) in Msun (km/s)^2/kpc^2.
Radial energy density (1216), spherical, static:
    e = K_u u'^2/2 + Pi(lam) - lam sig*^2 rho + [lam V(q) - (1-lam)^2 q^2/2 - g_b q]/4piG
Dipole-layer term tested in 1219 (q_hat = -r_hat, the own field of the domain charge points inward):
    e_d = -(1/4piG) Gf(q,lam) q_hat . grad lam = Ghat(q,lam) lam'      with Ghat = Gf/4piG  (a tension)
Cohesion (v26/v27 L2), P_vac = 0 in spherical symmetry (n_vac = 0 and regularity), X = lam P_c:
    e_k = (kappa/2) (lam/4piG) [ ((lam q)')^2 + 2 (lam q)^2 / r^2 ]
All functions are written complex-safe (complex-step derivatives).
"""
import numpy as np

G = 4.30091e-6
FOURPIG = 4 * np.pi * G
KPC = 3.0857e19
A0 = 1.132e-10 * KPC / 1e6                       # (km/s)^2/kpc  ~ 3493
SIGS = 248.0
UNIT_P = 1.98847e30 * 1e6 / KPC**3               # J/m^3 per Msun (km/s)^2/kpc^3
UNIT_K = 1.98847e30 * 1e6 / KPC                  # J/m  per Msun (km/s)^2/kpc
PI0 = 3.45105e-15 / UNIT_P                       # ~5.10e7
KU = 4e29 / UNIT_K
ELLK = np.sqrt(KU / PI0)                         # natural length of the state field (~349 kpc)
GAM0 = np.sqrt(KU * PI0)                         # natural tension of the state field
KAPPA = 0.1                                      # kpc^2
H0 = 67.4
RHOCRIT = 2.775e11 * (H0 / 100)**2 / 1e9         # Msun/kpc^3
C_KMS = 299792.458


def Pi(l):  return PI0 * l / (1 + l)
def dPi(l): return PI0 / (1 + l)**2


def s_of(p): return np.sqrt(1 - p / A0)
def V(p):
    s = s_of(p); return A0**2 * (1 - s)**3 * (5.0 / 3.0 + s)
def dV(p):
    s = s_of(p); return 2 * p * (1 / s - 1)
def U1(p): return 0.5 * p**2 + V(p)


def gb_hern(r, Mb=6e10, a=3.0):
    return G * Mb / (r + a)**2


def q_law(gb):
    """solve V'(q) = gb (vectorised bisection)."""
    gb = np.atleast_1d(np.asarray(gb, float))
    lo, hi = np.zeros_like(gb), A0 * (1 - 1e-15) * np.ones_like(gb)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        big = dV(mid) > gb
        hi, lo = np.where(big, mid, hi), np.where(big, lo, mid)
    return 0.5 * (lo + hi)


REX = 180.0
NMW = REX**2 * q_law(gb_hern(REX))[0] / G      # law charge inside r_ex (inventory of 1216)


def step(r, r0, w):
    """lam = 1 for r<r0, C^2 step u = 1 - s(t), s = t^3(10-15t+6t^2), t=(r-r0)/w. returns lam,u,u',lam_u,lam'."""
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    u = 1 - s
    lam = np.sin(np.pi * u / 2)**2
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    return lam, u, -sp, lamu, -lamu * sp


def lam_of_u(u): return np.sin(np.pi * u / 2)**2
def lamu_of_u(u): return (np.pi / 2) * np.sin(np.pi * u)


# ---------------- energy densities as functions of (r, u, u', M, M') ---------------------------------
def e_base(r, u, up, M, Mp, gb_fun=gb_hern):
    lam = lam_of_u(u)
    q = G * M / r**2
    rho = Mp / (4 * np.pi * r**2)
    return (KU * up**2 / 2 + Pi(lam) - lam * SIGS**2 * rho
            + (lam * V(q) - (1 - lam)**2 * q**2 / 2 - gb_fun(r) * q) / FOURPIG)


def make_e_dip(Ghat):
    """Ghat(q, lam) -> tension; e_d = Ghat * lam'."""
    def e(r, u, up, M, Mp):
        lam = lam_of_u(u)
        q = G * M / r**2
        return Ghat(q, lam) * lamu_of_u(u) * up
    return e


def e_kappa_parts(r, u, up, M, Mp, kappa=KAPPA):
    lam = lam_of_u(u)
    lp = lamu_of_u(u) * up
    q = G * M / r**2
    qp = G * Mp / r**2 - 2 * G * M / r**3
    cross = (kappa / FOURPIG) * lam**2 * lp * q * qp
    quad = (kappa / 2) * (lam / FOURPIG) * lp**2 * q**2
    bulk = (kappa / 2) * (lam**3 / FOURPIG) * (qp**2 + 2 * q**2 / r**2)
    return cross, quad, bulk


def e_kappa(r, u, up, M, Mp, kappa=KAPPA):
    c, qd, b = e_kappa_parts(r, u, up, M, Mp, kappa)
    return c + qd + b


# ---------------- generic radial identity --------------------------------------------------------------
H_CS = 1e-30


def cs(f, args, i):
    """complex-step partial derivative of f wrt argument i."""
    a = [np.asarray(x, complex) for x in args]
    h = H_CS * np.maximum(1.0, np.abs(np.real(a[i])))
    a[i] = a[i] + 1j * h
    return np.imag(f(*a)) / h


def identity_terms(e, r, u, up, M, Mp):
    """pointwise pieces of the general identity:
         htil = e - u' e_u' - M' e_M'
         integrand = (2/r)(u' e_u' + M' e_M') + d_r e|explicit
       For a stationary sphere:  F_gen = htil(a) - htil(b) + int_a^b integrand dr  = 0  (a=0, b=inf)."""
    args = (r, u, up, M, Mp)
    e0 = np.real(e(*[np.asarray(x, complex) for x in args]))
    e_up = cs(e, args, 2)
    e_Mp = cs(e, args, 4)
    e_r = cs(e, args, 0)
    htil = e0 - up * e_up - Mp * e_Mp
    integ = (2 / r) * (up * e_up + Mp * e_Mp) + e_r
    return htil, integ


def residuals(e, r, u, up, M, Mp):
    """E_u = L_u - (L_u')', E_M = L_M - (L_M')' with L = 4 pi r^2 e (numerical r-derivative)."""
    args = (r, u, up, M, Mp)
    L = lambda *a: 4 * np.pi * a[0]**2 * e(*a)
    Lu, Lup = cs(L, args, 1), cs(L, args, 2)
    LM, LMp = cs(L, args, 3), cs(L, args, 4)
    Eu = Lu - np.gradient(Lup, r, edge_order=2)
    EM = LM - np.gradient(LMp, r, edge_order=2)
    return Eu, EM


def trap(y, x):
    return np.trapezoid(y, x) if hasattr(np, "trapezoid") else np.trapz(y, x)
