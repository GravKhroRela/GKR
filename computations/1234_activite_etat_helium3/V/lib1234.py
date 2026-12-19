"""Dossier 1234 - verifier V. Own helpers (constants and Milky-Way law charge re-used from lib1229/lib1230/lib1232).

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2/kpc^3 ; stiffness K in Msun (km/s)^2/kpc.
Dimensionless "wall units": lengths in ell = sqrt(K_u/PI0), energy densities in PI0 (so K_u -> 1).

State-field energy at given (fixed) charge, v27 annex 'Geometrie du champ d'etat' (iii):
    e(lam, r) = Pi0 lam/(1+lam) - sig*^2 rho lam + [lam U1(q) + lam (1-lam) q^2/2] / 4piG
    m(lam, r) = d e / d lam = Pi0/(1+lam)^2 - sig*^2 rho + [V(q) + (1-lam) q^2] / 4piG
Static equation with a uniform multiplier mu (track C: conserved activity):
    K_u (u'' + 2 u'/r) = lam_u(u) [m(lam, r) - mu],   lam_u = (pi/2) sin(pi u)
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1232/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.integrate import solve_ivp, simpson
from lib1230 import (G, FOURPIG, A0, SIGS, C_KMS, PI0, KU, MW, REX, N_MW, V, dV, U1, q_law, KPC_M, MSUN,
                     wall_balance, V_inf, RHOCRIT0, H0_KPC, LKH, UNIT_P)

ELL = np.sqrt(KU / PI0)                 # kpc, ~349
KAPPA = 0.1
EPS_L = (6 * A0)**2 / FOURPIG           # vacuum energy carried by the rotors (v27 identification)
RHOBAR = PI0 / (25.1 * SIGS**2)         # mean charge density implied by the birth threshold


def Pi(l):
    return PI0 * l / (1 + l)


# ---------------- Milky Way law charge at lam = 1 (labelled charge N_MW, cold, exact law) ----------------
def mw_law_profile(N=N_MW, bar=MW, rmax=20000.0, n=40000):
    """lam = 1 law charge: lam V'(q) = g_b -> q = q_law(g_b), M = r^2 q / G, up to M = N (edge r_c);
    beyond r_c: rho = 0, q = G N / r^2."""
    r = np.unique(np.concatenate([np.geomspace(0.05, 5, 600), np.linspace(5, 1500, n), np.geomspace(1500, rmax, 3000)]))
    gb = bar.gb(r)
    q = np.array([q_law(x) for x in gb])
    M = r**2 * q / G
    ic = np.argmax(M >= N)
    rc = r[ic]
    M = np.where(np.arange(len(r)) < ic, M, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2)
    rho[ic:] = 0.0
    return dict(r=r, q=q, rho=rho, M=M, rc=rc)


def m_of(lam, rho, q, mu=0.0):
    """marginal selection cost d e/d lam minus the multiplier mu"""
    return PI0 / (1 + lam)**2 - SIGS**2 * rho + (V(q) + (1 - lam) * q**2) / FOURPIG - mu


def e_of(lam, rho, q):
    return Pi(lam) - SIGS**2 * rho * lam + (lam * U1(q) + lam * (1 - lam) * q**2 / 2) / FOURPIG


# ---------------- planar walls in wall units (K = 1, energies in PI0) ----------------
def planar_tension(W, n=20001):
    """tension of a planar wall between two degenerate minima u=0 and u=1 of W(lam(u)) (W(0)=W(1)=0):
    sigma = int_0^1 sqrt(2 K W) du  (K=1)"""
    u = np.linspace(0, 1, n)
    lam = np.sin(np.pi * u / 2)**2
    return simpson(np.sqrt(np.clip(2 * W(lam), 0, None)), x=u)


# ---------------- spherical stationary domain with multiplier mu (shooting from inside) ----------------
def shoot(mu, prof=None, r_start=None, v_lo=-25.0, v_hi=-0.3, rmax=40000.0, nbis=90, nscan=2):
    """Stationary, monotone domain profile for a given multiplier mu (track C).
    Integrate outward from r_start with v = 1-u = 10**lv on the growing branch, bisect lv:
      - u crosses 0 (overshoot)         -> lv too large
      - u' becomes > 0 (falls back)     -> lv too small
    prof=None : empty space (no charge, no field) ; otherwise the MW law profile (charge region + field).
    Returns dict with r, u arrays of the separatrix-approximating solution, or None if no bracket."""
    if prof is None:
        rho_f = lambda r: 0.0
        q_f = lambda r: 0.0
        r0 = 1e-3 * ELL if r_start is None else r_start
    else:
        rr, rh, qq = prof['r'], prof['rho'], prof['q']
        rho_f = lambda r: np.interp(r, rr, rh)
        q_f = lambda r: np.interp(r, rr, qq)
        r0 = max(prof['rc'] - 120.0, 0.4 * prof['rc']) if r_start is None else r_start

    def rhs(r, Y):
        v, vp = Y                      # v = 1 - u (precision near the active pole)
        lam = np.cos(np.pi * v / 2)**2
        lu = 0.5 * np.pi * np.sin(np.pi * v)
        return [vp, -2 * vp / r - lu * m_of(lam, rho_f(r), q_f(r), mu) / KU]

    def ev_cross(r, Y): return Y[0] - 1.0
    ev_cross.terminal = True; ev_cross.direction = 1
    def ev_back(r, Y): return Y[1]
    ev_back.terminal = True; ev_back.direction = -1

    # local growth rate of v near the pole at r0
    k2 = (np.pi**2 / 2) * (mu - m_of(1.0, rho_f(r0), q_f(r0))) / KU
    k = np.sqrt(max(k2, 1e-12))

    def run(lv):
        v0 = 10.0**lv
        Y0 = [v0, (k**2 * r0 / 3) * v0] if prof is None else [v0, k * v0]   # regular centre / growing branch
        sol = solve_ivp(rhs, [r0, rmax], Y0, events=[ev_cross, ev_back], rtol=1e-10, atol=1e-300,
                        max_step=2.0, dense_output=False)
        if sol.t_events[0].size:
            return +1, sol
        if sol.t_events[1].size:
            return -1, sol
        return 0, sol

    # scan for a 'falls back' start, then bisect toward smaller v0 (later departure) where it overshoots
    grid = np.linspace(v_lo, v_hi, nscan)
    sg = [run(x)[0] for x in grid]
    idx = [i for i in range(1, len(grid)) if sg[i] == -1 and sg[i - 1] == +1]
    if not idx:
        return dict(ok=False, signs=sg)
    i = idx[0]
    lo, hi = grid[i - 1], grid[i]  # lo: overshoot ; hi: falls back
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
        return dict(ok=False, s_lo=s_lo, s_hi=s_hi)
    r = best.t; u = 1 - best.y[0]
    # keep the part before the solution leaves the separatrix (u' small and u small)
    lam = np.sin(np.pi * u / 2)**2
    return dict(ok=True, r=r, u=u, lam=lam, lv=hi, r0=r0)


def domain_stats(sol, prof=None):
    r, lam = sol['r'], sol['lam']
    i = np.argmax(lam < 0.5)
    Rh = r[i]
    # volume of activity (lam integrated), including the pinned interior lam=1 below r0
    Q = 4 * np.pi * (simpson(lam * r**2, x=r) + sol['r0']**3 / 3)
    out = dict(Rh=Rh, Q=Q, Req=(3 * Q / (4 * np.pi))**(1 / 3))
    for lv in (0.9, 0.1, 0.01):
        j = np.argmax(lam < lv); out['r%g' % lv] = r[j]
    if prof is not None:
        out['lam_rc'] = np.interp(prof['rc'], r, lam)
    return out
