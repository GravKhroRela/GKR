"""Dossier 1237 - verifier V. Helpers (constants re-used from lib1229/1230/1234, dwarf profiles from 1103/V).

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2/kpc^3 ; stiffness K in Msun (km/s)^2/kpc.
New here: the stationary-domain shooting of 1234 (track C) with the stiffness K as a PARAMETER,
and a law test for the Read et al. (2019) dwarfs (lam = 1 law charge from simple baryon models).
"""
import sys
for p in ('/home/claude/gkr/dossier_1234/V', '/home/claude/gkr/dossier_1232/V', '/home/claude/gkr/dossier_1230/V',
          '/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1103/V', '/home/claude/gkr/dossier_1102/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.interpolate import CubicSpline
from lib1229 import (G, FOURPIG, A0, SIGS, PI0, KU, KU_SI, q_law, U1, V, dV, NFW, c_DM14, RHOCRIT0, h)
from lib1230 import Hernquist, MW, REX, N_MW, wall_balance, step_fields, charge_equilibrium, RHOBAR_C
from lib1234 import mw_law_profile, m_of

ELL0 = np.sqrt(KU / PI0)                  # kpc, ~349 at the v27 K_u
K1 = np.pi * SIGS**2 / (2 * G)            # K = K1 Vinf^2  (Hardy threshold of a singular isothermal halo)
RHO_NAIS = PI0 / SIGS**2                  # birth density at zero own field (Msun/kpc^3)


def vinf_of_K(K): return np.sqrt(K / K1)


def ell_of_K(K): return np.sqrt(K / PI0)


# ---------------- track C stationary domains with K as a parameter (copy of lib1234.shoot) ----------------
def shoot_K(mu, K, prof=None, r_start=None, v_lo=-25.0, v_hi=-0.3, rmax=40000.0, nbis=60, nscan=60, max_step=2.0):
    if prof is None:
        rho_f = lambda r: 0.0
        q_f = lambda r: 0.0
        r0 = 1e-3 * ell_of_K(K) if r_start is None else r_start
    else:
        rr, rh, qq = prof['r'], prof['rho'], prof['q']
        rho_f = lambda r: np.interp(r, rr, rh)
        q_f = lambda r: np.interp(r, rr, qq)
        r0 = max(prof['rc'] - 120.0 * np.sqrt(K / KU), 0.4 * prof['rc']) if r_start is None else r_start

    def rhs(r, Y):
        v, vp = Y
        lam = np.cos(np.pi * v / 2)**2
        lu = 0.5 * np.pi * np.sin(np.pi * v)
        return [vp, -2 * vp / r - lu * m_of(lam, rho_f(r), q_f(r), mu) / K]

    def ev_cross(r, Y): return Y[0] - 1.0
    ev_cross.terminal = True; ev_cross.direction = 1
    def ev_back(r, Y): return Y[1]
    ev_back.terminal = True; ev_back.direction = -1
    k2 = (np.pi**2 / 2) * (mu - m_of(1.0, rho_f(r0), q_f(r0))) / K
    k = np.sqrt(max(k2, 1e-12))

    def run(lv):
        v0 = 10.0**lv
        Y0 = [v0, (k**2 * r0 / 3) * v0] if prof is None else [v0, k * v0]
        sol = solve_ivp(rhs, [r0, rmax], Y0, events=[ev_cross, ev_back], rtol=1e-10, atol=1e-300,
                        max_step=max_step)
        if sol.t_events[0].size:
            return +1, sol
        if sol.t_events[1].size:
            return -1, sol
        return 0, sol

    grid = np.linspace(v_lo, v_hi, nscan)
    sg = [run(x)[0] for x in grid]
    idx = [i for i in range(1, len(grid)) if sg[i] == -1 and sg[i - 1] == +1]
    if not idx:
        return dict(ok=False, signs=sg)
    i = idx[0]
    lo, hi = grid[i - 1], grid[i]
    best = None
    for _ in range(nbis):
        mid = 0.5 * (lo + hi)
        s, sol = run(mid)
        if s == +1:
            lo = mid
        elif s == -1:
            hi = mid; best = sol
        else:
            best = sol; break
        if hi - lo < 1e-14:
            break
    if best is None:
        return dict(ok=False)
    r = best.t; u = 1 - best.y[0]
    return dict(ok=True, r=r, u=u, lam=np.sin(np.pi * u / 2)**2, r0=r0)


def domain_terms(sol, K, prof=None):
    """R_h, Q, R_eq, lam(r_c), Laplace term B = 2K int u'^2/r, latent heat on the inner tail."""
    r, u = sol['r'], sol['u']
    i_end = np.argmin(u)
    r, u = r[:i_end + 1], u[:i_end + 1]
    lam = np.sin(np.pi * u / 2)**2
    i = np.argmax(lam < 0.5)
    Rh = r[i]
    Q = 4 * np.pi * (simpson(lam * r**2, x=r) + sol['r0']**3 / 3)
    out = dict(Rh=Rh, Q=Q, Req=(3 * Q / (4 * np.pi))**(1 / 3), lam0=lam[0])
    for lv in (0.9, 0.1):
        out['r%g' % lv] = r[np.argmax(lam < lv)]
    cs = CubicSpline(r, u)
    rf = np.linspace(r[0], r[-1], 200001); uf = cs(rf); upf = cs(rf, 1)
    out['B'] = simpson(2 * K * upf**2 / rf, x=rf)
    lat = 0.0
    if prof is not None:
        rho = np.where(rf < prof['rc'], np.interp(rf, prof['r'], prof['rho']), 0.0)
        lamp = 0.5 * np.pi * np.sin(np.pi * uf) * upf
        lat = SIGS**2 * simpson(rho * lamp, x=rf)
        out['lam_rc'] = np.interp(prof['rc'], r, lam)
    out['lat'] = lat
    return out


# ---------------- simple baryon models for the law test (spherical) ----------------
def plummer_M(r, M, a):
    r = np.asarray(r, float); return M * r**3 / (r**2 + a**2)**1.5


def expsph_M(r, M, hg):
    """spherical exponential density rho ~ exp(-r/hg)"""
    x = np.asarray(r, float) / hg
    return M * (1 - np.exp(-x) * (1 + x + x**2 / 2))


def law_charge(r, Mb_of_r):
    """lam = 1 law charge (cold, exact law): q = q_law(g_b), M_c = r^2 q/G, rho_c = dM_c/dr / 4 pi r^2"""
    gb = G * Mb_of_r(r) / r**2
    q = np.array([q_law(x) for x in gb])
    Mc = r**2 * q / G
    rho = np.gradient(Mc, r, edge_order=2) / (4 * np.pi * r**2)
    return q, Mc, rho
