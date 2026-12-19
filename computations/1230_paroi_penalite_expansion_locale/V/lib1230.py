"""Dossier 1230 - verifier V. Shared helpers (own implementation; constants re-used from lib1229).

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2 / kpc^3. PI0 = (P/2) lam_kh 9 H0^2 / c^2.

Track A: the expansion penalty reads theta_bar (expansion of the charge flow, A1, or of all matter, A2)
instead of the clock curvature K_bar. With the clock no longer coupled to lambda, the penalty is linear:
    Pi_A(lam, r) = lam * PI0 * (theta_bar(r) / 3H)^2 .
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import simpson, solve_ivp
from lib1229 import (G, FOURPIG, KPC_M, MSUN, G_SI, C_SI, UNIT_P, A0, A0_SI, SIGS, C_KMS, ALPHA, LKH, H0, h,
                     OM, OL, FB, H0_SI, H0_KPC, KU, PI0, Ez, Pi0, rhocrit, RHOCRIT0, s_of, V, dV, U1, q_law,
                     NFW, nfw_from_M500, c_DM14, V_inf)

PI0_SI = PI0 * UNIT_P
RHOBAR_C = PI0 / (25.1 * SIGS**2)        # mean charge density implied by the birth threshold (article: 0.262 rho_crit)


def d2V(p):
    s = np.maximum(s_of(p), 1e-300)
    return 1 / s + 1 / s**3 - 2


def Pi_relaxed(l):          # v27: Pi0 lam/(1+lam)
    return PI0 * l / (1 + l)


# ---------------- Milky Way baryons (same model as dossiers 1215-1216) ----------------
class Hernquist:
    def __init__(self, Mb, ab):
        self.Mb, self.ab = Mb, ab
    def gb(self, r):
        return G * self.Mb / (np.asarray(r, float) + self.ab)**2


MW = Hernquist(6e10, 3.0)
REX = 180.0
N_MW = REX**2 * q_law(MW.gb(REX)) / G          # labelled charge = law charge enclosed at r_ex


def bisect(f, lo, hi, n=90):
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        neg = f(mid) < 0
        lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
    return 0.5 * (lo + hi)


def charge_equilibrium(r, lam, lamp, bar=MW):
    """cold labelled charge in exact static equilibrium: lam V'(q) - (1-lam)^2 q = g_b + sig*^2 |lam'|.
    (A1/A2 add no force on a static charge: d(theta^2)/d(flow) = 0 at theta = 0.)"""
    gb = bar.gb(r)
    om2 = (1 - lam)**2
    qmax = A0 * (1 - 1e-13) * np.ones_like(r)
    qlo = bisect(lambda q: lam * d2V(q) - om2, np.zeros_like(r), qmax)
    rhs = gb + SIGS**2 * np.abs(lamp)
    qeq = bisect(lambda q: lam * dV(q) - om2 * q - rhs, qlo, qmax)
    return qeq, r**2 * qeq / G


def step_fields(r, r0, w):
    """lam = 1 for r < r0, C^2 step to 0 over width w: u = 1 - s(t), s = t^3(10 - 15t + 6t^2)"""
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    spp = 60 * t * (1 - t) * (1 - 2 * t) / w**2
    u = 1 - s
    return np.sin(np.pi * u / 2)**2, u, -sp, -spp


def wall_balance(r0, w, piA_of_r, N=N_MW, bar=MW):
    """Generalised stationary-sphere identity with a LINEAR, position-dependent penalty c(r) lam:
         2K_u int u'^2/r + C - J_c + int c(r) |lam'| dr = 0     (must hold for a stationary sphere)
    F_A = int c |lam'| + B + C - J_c is the net inward pressure; also returns the independent check
    int(-lam') J dr where J is the extra local gain that would make lam(r) stationary."""
    rmax = r0 + w + 3000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 60000),
                                  np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    gb = bar.gb(r)
    cA = piA_of_r(r)
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG
    Jc = simpson(rho * (dV(q) - gb), x=r)
    PiA = simpson(cA * np.abs(lamp), x=r)
    F = PiA + B + C - Jc
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(q) + (1 - lam) * q**2) / FOURPIG
    J = np.where(mid, cA - SIGS**2 * rho + Pq - KU * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    FJ = simpson(-lamp * J, x=r)
    return dict(r0=r0, w=w, Rh=r0 + w / 2, rc=r[i_c], PiA=PiA, B=B, C=C, Jc=Jc, F=F, FJ=FJ)


# ---------------- LCDM spherical collapse (shells, before shell crossing) ----------------
def growth_D(a):
    """linear growth factor (normalised D(a) -> a at early times), LCDM"""
    E = lambda x: np.sqrt(OM / x**3 + OL)
    xs = np.linspace(1e-8, a, 20001)
    integ = 1 / (xs * E(xs))**3
    return 2.5 * OM * E(a) * simpson(integ, x=xs)


def shell_today(dL0, ai=1e-3):
    """shell with linear (extrapolated to z=0) mean enclosed overdensity dL0.
    Returns (Delta = mean enclosed density / mean matter density today, v/(H0 r) today).
    Time in 1/H0, lengths in units of the Lagrangian comoving radius R_L (so M = 4pi/3 rho_m0 R_L^3)."""
    di = dL0 * growth_D(ai) / growth_D(1.0)
    ri = ai * (1 + di)**(-1 / 3)
    Hi = np.sqrt(OM / ai**3 + OL)
    vi = Hi * ri * (1 - di / 3)
    GM = 0.5 * OM                         # G M in units H0^2 R_L^3 : (4pi/3) G rho_m0 = OM H0^2 / 2
    def rhs(t, y):
        r, v, a = y
        return [v, -GM / r**2 + OL * r, a * np.sqrt(OM / a**3 + OL)]
    ti = 2 / (3 * np.sqrt(OM)) * ai**1.5
    ev = lambda t, y: y[2] - 1.0
    ev.terminal = True
    col = lambda t, y: y[0] - 1e-4
    col.terminal = True
    sol = solve_ivp(rhs, [ti, 5.0], [ri, vi, ai], events=[ev, col], rtol=1e-10, atol=1e-13, max_step=0.005)
    if sol.t_events[1].size:
        return np.nan, np.nan
    r, v, a = sol.y_events[0][0]
    return 1 / r**3, v / r
