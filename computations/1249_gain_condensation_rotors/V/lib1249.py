"""Dossier 1249 - verifier V. Helpers for a volume gain of the active vacuum, -lam * g(q).

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2/kpc^3 ; PI0 = 5.10e7 in these units.
Constants and v27 rotor functions are imported (not copied) from the earlier V libraries (1229/1230/1234/1237).

Energy per unit volume (spherical, static, kappa = 0; 1216 / v27 'Bilan complet'), plus the new gain:
    e = K u'^2/2 + Pi(lam) - lam sig*^2 rho + [lam V(q) - (1-lam)^2 q^2/2 - g_b q]/4piG  - lam g(q)
The gain is equivalent to V -> V_eff = V - 4piG g  (so it also changes the law: V_eff'(q) = g_b at lam = 1).
Charge equilibrium (force per unit mass):  lam V_eff'(q) - (1-lam)^2 q = g_b + sig*^2 |lam'|.
State-field equation:  K (u'' + 2u'/r) = lam_u [Pi'(lam) - sig*^2 rho + (V(q) + (1-lam) q^2)/4piG - g(q)].
"""
import sys
for p in ('/home/claude/gkr/dossier_1237/V', '/home/claude/gkr/dossier_1234/V', '/home/claude/gkr/dossier_1232/V',
          '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1229/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.interpolate import CubicSpline
from lib1229 import (G, FOURPIG, A0, SIGS, PI0, KU, q_law, U1, V, dV, RHOCRIT0, H0_KPC, Pi0, Ez)
from lib1230 import Hernquist, MW, REX, N_MW, step_fields
from lib1237 import ell_of_K, vinf_of_K

E_A0 = A0**2 / FOURPIG                  # a0^2/4piG in Msun (km/s)^2/kpc^3
PI0_A0 = PI0 / E_A0                     # Pi0 in units of a0^2/4piG (~2.26e-4)
RHOBAR = PI0 / (25.1 * SIGS**2)         # mean charge density implied by the birth threshold


def Pi(l):  return PI0 * l / (1 + l)
def dPi(l): return PI0 / (1 + l)**2


# ---------------- gain families g(q) (energy density, >= 0) ----------------
class Gain:
    """g(q) and g'(q). kind:
       'zero'           : g = 0
       'const'  (g0)    : g = g0 (uniform, in PI0)
       'q2'     (gam)   : g = gam q^2/8piG
       'q2sw'   (gam, qs, m): g = gam q^2/8piG / (1 + (q/qs)^m)       (dies in strong field for m > 2)
       'pow'    (c, n, qr): g = c PI0 (q/qr)^n
       'step'   (g0, g1, qc, d): g = PI0 [g0 + (g1-g0) S(ln(q/qc)/d)], S = (1+tanh)/2  (rise around q = qc)
    """
    def __init__(self, kind, **p):
        self.kind, self.p = kind, p

    def __call__(self, q):
        q = np.abs(np.asarray(q, float)); p = self.p; k = self.kind
        if k == 'zero':
            return 0 * q
        if k == 'const':
            return p['g0'] * PI0 + 0 * q
        if k == 'q2':
            return p['gam'] * q**2 / (2 * FOURPIG)
        if k == 'q2sw':
            return p['gam'] * q**2 / (2 * FOURPIG) / (1 + (q / p['qs'])**p['m'])
        if k == 'pow':
            return p['c'] * PI0 * (q / p['qr'])**p['n']
        if k == 'step':
            x = np.log(np.maximum(q, 1e-300) / p['qc']) / p['d']
            return PI0 * (p['g0'] + (p['g1'] - p['g0']) * 0.5 * (1 + np.tanh(x)))
        raise ValueError(k)

    def d(self, q):
        q = np.abs(np.asarray(q, float)); p = self.p; k = self.kind
        if k in ('zero', 'const'):
            return 0 * q
        if k == 'q2':
            return p['gam'] * q / FOURPIG
        if k == 'q2sw':
            qs, m = p['qs'], p['m']; f = 1 / (1 + (q / qs)**m)
            return p['gam'] / (2 * FOURPIG) * (2 * q * f - q**2 * f**2 * m * q**(m - 1) / qs**m)
        if k == 'pow':
            return p['c'] * PI0 * p['n'] * q**(p['n'] - 1) / p['qr']**p['n']
        if k == 'step':
            x = np.log(np.maximum(q, 1e-300) / p['qc']) / p['d']
            return PI0 * (p['g1'] - p['g0']) * 0.5 / np.cosh(x)**2 / (p['d'] * np.maximum(q, 1e-300))
        raise ValueError(k)

    def eps_eff(self, q):
        """effective shift of the critical stiffness seen by a charge at field q: -4piG g'(q)/q"""
        return -FOURPIG * self.d(q) / np.maximum(np.abs(q), 1e-300)


ZERO = Gain('zero')

# ---------------- law with the gain (lam = 1): V'(q) - 4piG g'(q) = g_b ----------------
QGRID = A0 * np.concatenate([np.geomspace(1e-9, 0.5, 2500), 1 - np.geomspace(0.5, 1e-13, 800)[1:]])


def q_law_g(gb, gain=ZERO):
    """largest root of V_eff'(q) = gb on (0, a0) (the stable branch; unique when V_eff' is monotone)."""
    gb = np.atleast_1d(np.asarray(gb, float))
    h = dV(QGRID) - FOURPIG * gain.d(QGRID)                      # V_eff'(q)
    # last grid index where h < gb (h -> +inf at a0), vectorised via a running maximum from the right
    rmax_from_right = np.maximum.accumulate(h[::-1])[::-1]        # max of h over [i, end]
    out = np.empty_like(gb)
    for start in range(0, len(gb), 4000):
        b = gb[start:start + 4000]
        below = h[None, :] < b[:, None]
        j = len(h) - 1 - np.argmax(below[:, ::-1], axis=1)
        j = np.minimum(j, len(h) - 2)
        lo, hi = QGRID[j], QGRID[j + 1]
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            neg = dV(mid) - FOURPIG * gain.d(mid) < b
            lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
        out[start:start + 4000] = 0.5 * (lo + hi)
    return out


def law_profile(N, bar, gain=ZERO, rmax=40000.0, n=30000):
    """lam = 1 law charge with the gain, labelled inventory N fixed: q = q_law_g(g_b), M = r^2 q/G up to M = N
    (edge r_c); beyond r_c: rho = 0, q = G N/r^2."""
    r = np.unique(np.concatenate([np.geomspace(0.05, 5, 500), np.linspace(5, 2000, n), np.geomspace(2000, rmax, 2500)]))
    gb = bar.gb(r)
    q = q_law_g(gb, gain)
    M = r**2 * q / G
    ic = np.argmax(M >= N)
    if M[ic] < N:
        raise RuntimeError('inventory never reached')
    rc = r[ic]
    M = np.where(np.arange(len(r)) < ic, M, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2)
    rho[ic:] = 0.0
    return dict(r=r, q=q, rho=rho, M=M, rc=rc, gb=gb, N=N)


def galaxy(Mb, rex, mw=False):
    """baryons + labelled inventory N (v27 rule: law charge enclosed at r_ex), as in 1240 v1b_family."""
    if mw:
        return MW, N_MW
    a = 1.0 * (Mb / 1e9)**0.4
    bar = Hernquist(Mb, a)
    N = rex**2 * q_law(bar.gb(rex)) / G
    return bar, N


# ---------------- generalised stationary-sphere balance with the gain ----------------
def charge_equilibrium_g(r, lam, lamp, bar, gain):
    gb = bar.gb(r)
    om2 = (1 - lam)**2
    rhs = gb + SIGS**2 * np.abs(lamp)
    # h(q) = lam V_eff'(q) - om2 q on a grid, last crossing below rhs, then bisection
    qg = QGRID[::4]
    Veffp = dV(qg) - FOURPIG * gain.d(qg)
    H = lam[:, None] * Veffp[None, :] - om2[:, None] * qg[None, :]
    below = H < rhs[:, None]
    j = np.where(below.any(1), below.shape[1] - 1 - np.argmax(below[:, ::-1], axis=1), 0)
    j = np.minimum(j, len(qg) - 2)
    lo, hi = qg[j], qg[j + 1]
    f = lambda q: lam * (dV(q) - FOURPIG * gain.d(q)) - om2 * q - rhs
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        neg = f(mid) < 0
        lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
    q = 0.5 * (lo + hi)
    return q, r**2 * q / G


def wall_balance_g(r0, w, N, bar, gain=ZERO, K=KU):
    """Trial family (lam = 1 to r0, C^2 step of width w), charge in exact equilibrium with the gain.
    Returns the balance terms and two independent evaluations of the net inward pressure:
      F  = Pi0/2 - g(0) + B + C_eff - J_eff                 (stationary-sphere identity, extended)
      FJ = int (-lam') J dr,  J = Pi'(lam) - sig^2 rho + Pq - g(q) - K lap(u)/lam_u   (local residual gain)
    and the 'push' of the gain int g(q) |lam'| dr evaluated on the same profile."""
    rmax = r0 + w + 4000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 40000),
                                  np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium_g(r, lam, lamp, bar, gain)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    gb = bar.gb(r)
    Veffp = dV(q) - FOURPIG * gain.d(q)
    B = simpson(2 * K * up**2 / r, x=r)
    tail = (U1(q[-1]) - FOURPIG * (gain(q[-1]) - gain(0.0))) / FOURPIG
    C = simpson((2 * q / r) * ((1 - lam) * Veffp + (1 - lam)**2 * q) / FOURPIG, x=r) + tail
    Jc = simpson(rho * (Veffp - gb), x=r)
    F = PI0 / 2 - float(gain(0.0)) + B + C - Jc
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(q) + (1 - lam) * q**2) / FOURPIG
    J = np.where(mid, dPi(lam) - SIGS**2 * rho + Pq - gain(q) - K * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    FJ = simpson(-lamp * J, x=r)
    push = simpson(gain(q) * np.abs(lamp), x=r)
    wq2 = simpson(q**2 / (2 * FOURPIG) * np.abs(lamp), x=r)        # <q^2/8piG> over the wall
    qh = np.interp(r0 + w / 2, r, q)
    return dict(r0=r0, w=w, Rh=r0 + w / 2, rc=r[i_c], B=B, C=C, Jc=Jc, F=F, FJ=FJ, push=push, wq2=wq2, qh=qh)


# ---------------- stationary domain with the gain: shooting (generalises lib1234/1237 shoot) ----------------
def shoot_g(gain, K, prof, nscan=40, nbis=60, max_step=2.0, rmax=40000.0, v_lo=-25.0, v_hi=-0.3, r_start=None):
    rr, rh, qq = prof['r'], prof['rho'], prof['q']
    rho_f = lambda r: np.interp(r, rr, rh)
    q_f = lambda r: np.interp(r, rr, qq)
    r0 = max(prof['rc'] - 120.0 * np.sqrt(K / KU), 0.4 * prof['rc']) if r_start is None else r_start

    def m_eff(lam, r):
        q = q_f(r)
        return dPi(lam) - SIGS**2 * rho_f(r) + (V(q) + (1 - lam) * q**2) / FOURPIG - gain(q)

    def rhs(r, Y):
        v, vp = Y
        lam = np.cos(np.pi * v / 2)**2
        lu = 0.5 * np.pi * np.sin(np.pi * v)
        return [vp, -2 * vp / r - lu * m_eff(lam, r) / K]

    def ev_cross(r, Y): return Y[0] - 1.0
    ev_cross.terminal = True; ev_cross.direction = 1
    def ev_back(r, Y): return Y[1]
    ev_back.terminal = True; ev_back.direction = -1
    k2 = (np.pi**2 / 2) * (-m_eff(1.0, r0)) / K
    kk = np.sqrt(max(k2, 1e-12))

    def run(lv):
        v0 = 10.0**lv
        sol = solve_ivp(rhs, [r0, rmax], [v0, kk * v0], events=[ev_cross, ev_back], rtol=1e-10, atol=1e-300,
                        max_step=max_step)
        if sol.t_events[0].size: return +1, sol
        if sol.t_events[1].size: return -1, sol
        return 0, sol

    grid = np.linspace(v_lo, v_hi, nscan)
    sg = [run(x)[0] for x in grid]
    # separatrix between 'overshoot' (+1) and 'falls back' (-1), in either order (both occur, see v2 notes)
    idx = [i for i in range(1, len(grid)) if sg[i] * sg[i - 1] == -1]
    if not idx:
        return dict(ok=False, signs=sg)
    i = idx[0]                        # latest departure (smallest v0) that separates the two behaviours
    a, b = grid[i - 1], grid[i]       # sg(a) = sa, sg(b) = -sa
    sa = sg[i - 1]
    best = None
    for _ in range(nbis):
        mid = 0.5 * (a + b)
        s, sol = run(mid)
        if s == 0:
            best = sol; break
        if s == sa: a = mid
        else: b = mid
        if s == -1: best = sol        # keep the side that has not crossed u = 0
        if abs(b - a) < 1e-14: break
    if best is None:
        return dict(ok=False, signs=sg)
    r = best.t; u = 1 - best.y[0]
    return dict(ok=True, r=r, u=u, lam=np.sin(np.pi * u / 2)**2, r0=r0, n_changes=len(idx), order=sa)


def domain_stats_g(sol, K, prof, gain):
    r, u = sol['r'], sol['u']
    i_end = np.argmin(u); r, u = r[:i_end + 1], u[:i_end + 1]
    lam = np.sin(np.pi * u / 2)**2
    out = dict(Rh=r[np.argmax(lam < 0.5)], lam_end=lam[-1], r_end=r[-1])
    for lv in (0.95, 0.9, 0.1):
        out['r%g' % lv] = r[np.argmax(lam < lv)]
    cs = CubicSpline(r, u)
    rf = np.linspace(r[0], r[-1], 100001); uf = cs(rf); upf = cs(rf, 1)
    lf = np.sin(np.pi * uf / 2)**2
    lamp = 0.5 * np.pi * np.sin(np.pi * uf) * upf
    qf = np.interp(rf, prof['r'], prof['q'])
    out['B'] = simpson(2 * K * upf**2 / rf, x=rf)
    out['push'] = simpson(gain(qf) * np.abs(lamp), x=rf)
    out['lam_rc'] = np.interp(prof['rc'], r, lam)
    out['q_h'] = np.interp(out['Rh'], prof['r'], prof['q'])
    out['lam_at'] = lambda d: np.interp(d, r, lam, right=0.0)
    return out
