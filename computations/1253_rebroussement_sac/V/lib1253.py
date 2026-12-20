"""Dossier 1253 - verifier V. Spherical shell model of accretion onto a Milky-Way-like halo, with or without a GKR domain.

Units: kpc, km/s, Msun; time unit TU = kpc/(km/s) = 0.97779 Gyr.
Physics re-used (imported, not copied): constants and rotor law from lib1229 (via lib1230), trial wall profile
lib1230.step_fields (lam = 1 inside r0, C^2 step of width w), accretion history lib1220.Mdot_F10 (Fakhouri+2010).

Shell model (standard secondary infall):
  * each shell of mass coordinate M collapses (first pericentre) when the halo mass M_h(t) reaches M (t_coll(M));
  * before shell crossing it moves as a point-mass shell in LCDM: E = -GM/r - OL H0^2 r^2/2 = const, starting at
    r = 0 at t = 0 (growing mode); r_ta solves 2 t_ta(r_ta) = t_coll(M);
  * it is activated at turnaround (r_ta, v_r = 0) with specific angular momentum j^2 = eps G M r_ta;
  * afterwards: a = -G M(<r)/r^2 + j^2/r^3 + OL H0^2 r  (+ GKR terms), M(<r) from all active shells (sorted).
GKR terms (dust = unlabelled charge, collisionless, unsupported):
  * static labelled charge (law to r_ex = G N / V_f^2, then constant) + Hernquist baryons, both fixed;
  * latent-heat potential -sig*^2 lam(r) felt by the dust only (v27: the latent heat reads all charge);
  * push of the dust on the wall: P = sum_i m_i sig*^2 |lam'(r_i)| / (4 pi r_i^2)  (1217: P_ext = sig*^2 int rho_h|lam'| dr).
"""
import sys
for p in ('/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1229/V', '/home/claude/gkr/dossier_1220/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from lib1229 import G, A0, SIGS, PI0, KU, OM, OL, H0, Ez
from lib1230 import step_fields
from lib1220 import Mdot_F10

TU_GYR = 0.97779
H0K = H0 / 1e3                       # km/s/kpc  (1/TU)
RHO_NAIS = PI0 / SIGS**2


# ---------------- cosmic time -------------------------------------------------------------------
def t_of_a(a):
    """LCDM cosmic time in TU (flat, matter + Lambda)"""
    return 2 / (3 * np.sqrt(OL) * H0K) * np.arcsinh(np.sqrt(OL / OM) * np.asarray(a, float)**1.5)


def a_of_t(t):
    return (np.sinh(1.5 * np.sqrt(OL) * H0K * np.asarray(t, float)) / np.sqrt(OL / OM))**(2 / 3)


T0 = float(t_of_a(1.0))


# ---------------- accretion history (past and extrapolated future) --------------------------------
def build_mah(M0, kind="median", tmax=None, n=4000):
    """M_h(t) from Fakhouri+2010, integrated backward from M(t0) = M0 and forward (z < 0, extrapolated)."""
    tmax = tmax or 3.2 * T0
    def f(t, M):
        z = 1 / a_of_t(t) - 1
        return [Mdot_F10(M[0], z, kind) * TU_GYR]          # Msun / TU
    tb = np.linspace(T0, 0.02 * T0, n)
    sb = solve_ivp(f, [T0, tb[-1]], [M0], t_eval=tb, rtol=1e-9, atol=1.0)
    tf = np.linspace(T0, tmax, n)
    sf = solve_ivp(f, [T0, tmax], [M0], t_eval=tf, rtol=1e-9, atol=1.0)
    t = np.concatenate([sb.t[::-1], sf.t[1:]])
    M = np.concatenate([sb.y[0][::-1], sf.y[0][1:]])
    return t, M


def tcoll_of_M(Mgrid, t_mah, M_mah):
    return np.interp(np.log(Mgrid), np.log(M_mah), t_mah)


# ---------------- point-mass LCDM shell: turnaround from collapse time -------------------------------
_TH = np.linspace(0, np.pi / 2, 4001)
def _I(kappa):
    s2 = np.sin(_TH)**2
    return np.trapezoid(2 * s2 / np.sqrt(1 - kappa * s2 * (1 + s2)), _TH)


def turnaround(M, tcoll):
    """r_ta (kpc), t_ta (TU) for a point-mass shell that collapses (radially) at tcoll in LCDM"""
    def tta(r):
        kappa = OL * H0K**2 * r**3 / (2 * G * M)
        return r**1.5 / np.sqrt(2 * G * M) * _I(kappa)
    rmax = (0.499 * 2 * G * M / (OL * H0K**2))**(1 / 3)
    f = lambda r: 2 * tta(r) - tcoll
    if f(rmax) < 0:
        return np.nan, np.nan
    r = brentq(f, 1e-3, rmax, xtol=1e-8)
    return r, tta(r)


# ---------------- static GKR interior --------------------------------------------------------------
class Interior:
    """labelled charge at the law (M = V_f^2 r / G up to r_ex, then N) + Hernquist baryons; or nothing (CDM)."""
    def __init__(self, N=0.0, Mb=0.0, ab=3.0):
        self.N, self.Mb, self.ab = N, Mb, ab
        self.Vf2 = np.sqrt(G * Mb * A0) if Mb > 0 else 0.0
        self.rex = G * N / self.Vf2 if Mb > 0 else 0.0
    def M(self, r):
        r = np.asarray(r, float)
        out = self.Mb * r**2 / (r + self.ab)**2
        if self.N > 0:
            out = out + self.N * np.minimum(r / self.rex, 1.0)
        return out


# ---------------- the integrator ----------------------------------------------------------------------
def run(M0=1.2e12, kind="median", nsh=2000, eps=0.2, t_start=None, M_start=None, interior=None, wall=None,
        t_end=None, dt=2e-4, Mcore_soft=None, measure_from=None, nsample=400, verbose=False, seed_noise=0.0,
        t_init=None, r_label=0.0, M_hi=None, label_nper=None, eps_spread=None, seed=1):
    """wall = (r0, w) or None.  Shells collapse after t_start (or with M > M_start).
    Mass collapsed before that is either the static GKR interior, or (CDM) a softened core."""
    t_end = t_end or T0
    t_mah, M_mah = build_mah(M0, kind)
    if M_start is None:
        M_start = float(np.interp(t_start, t_mah, M_mah))
    # shells: those with turnaround before t_end
    # shells uniform in collapse time (resolves the recent accretion that makes the splashback)
    tc_lo = float(np.interp(np.log(M_start), np.log(M_mah), t_mah))
    tc_edges = np.linspace(tc_lo, 2.05 * t_end, nsh + 1)
    edges = np.interp(tc_edges, t_mah, M_mah)
    Mc = np.sqrt(edges[1:] * edges[:-1])
    m = np.diff(edges)
    tc = tcoll_of_M(Mc, t_mah, M_mah)
    rta = np.empty(nsh); tta = np.empty(nsh)
    for i in range(nsh):
        rta[i], tta[i] = turnaround(Mc[i], tc[i])
    ok = np.isfinite(rta) & (tta < t_end)
    Mc, m, tc, rta, tta = Mc[ok], m[ok], tc[ok], rta[ok], tta[ok]
    nsh = len(m)
    if eps_spread is not None:                       # per-shell eps uniform in [lo, hi] (deterministic)
        rng = np.random.default_rng(seed)
        eps = rng.uniform(eps_spread[0], eps_spread[1], nsh)
    j2 = eps * G * Mc * rta
    # optional start of the dust at t_init from the exact point-mass LCDM trajectory (valid before shell crossing):
    # shells already inside r_label at t_init are removed (they take the label: rule 1) and their mass returned
    r_init = v_init = None; M_labelled_extra = 0.0
    if t_init is not None:
        r_init = np.empty(nsh); v_init = np.empty(nsh)
        for i in range(nsh):
            f = lambda tt, y, M=Mc[i], jj=j2[i]: [y[1], -G * M / y[0]**2 + jj / y[0]**3 + OL * H0K**2 * y[0]]
            if abs(t_init - tta[i]) < 1e-9:
                r_init[i], v_init[i] = rta[i], 0.0; continue
            sol = solve_ivp(f, [tta[i], t_init], [rta[i], 0.0], rtol=1e-8, atol=1e-6,
                            events=lambda tt, y: y[0] - 1.0)
            r_init[i], v_init[i] = sol.y[0][-1], sol.y[1][-1]
            if sol.t_events[0].size:                     # already collapsed before t_init
                r_init[i] = 0.0
        if r_label == 'wall' and wall is not None:
            rw0, ww0 = (wall(t_init) if callable(wall) else wall)
            r_label_v = rw0 + ww0
        else:
            r_label_v = float(r_label)
        keep = r_init > r_label_v
        M_labelled_extra = m[~keep].sum()
        Mc, m, tc, rta, tta, j2, r_init, v_init = (x[keep] for x in (Mc, m, tc, rta, tta, j2, r_init, v_init))
        nsh = len(m)
        if interior is not None and M_labelled_extra > 0:
            interior = Interior(N=interior.N + M_labelled_extra, Mb=interior.Mb, ab=interior.ab)
    if interior is None:
        # CDM: mass collapsed before M_start = softened isothermal core of radius 0.3 r_ta(M_start)
        r_ta0, _ = turnaround(M_start, float(np.interp(M_start, M_mah, t_mah)))
        rc = 0.3 * r_ta0
        Mstat = lambda r: M_start * np.minimum(np.asarray(r) / rc, 1.0)
    else:
        Mstat = lambda rr: interior.M(rr)
    dust = interior is not None and wall is not None
    if wall is not None:
        # wall = (r0, w) fixed, or a function t -> (r0, w) (e.g. self-similar with R200m(t))
        wall_at = wall if callable(wall) else (lambda tt, _w=wall: _w)
        state = {}
        def set_wall(tt):
            state['r0'], state['w'] = wall_at(tt)
        def lam(r):
            l, _, _, _ = step_fields(np.asarray(r, float), state['r0'], state['w']); return l
        def lamp(r):
            _, u, up, _ = step_fields(np.asarray(r, float), state['r0'], state['w'])
            return (np.pi / 2) * np.sin(np.pi * u) * up
    # state
    r = rta.copy(); v = np.zeros(nsh)
    active = np.zeros(nsh, bool)
    t = min(tta.min(), t_start if t_start is not None else tta.min())
    if t_init is not None:
        r, v = r_init.copy(), v_init.copy()
        active = np.ones(nsh, bool)
        tta = np.full(nsh, -1.0)                         # all active from t_init
        t = t_init
    nper = np.zeros(nsh, int); rapo1 = np.full(nsh, np.nan); tapo1 = np.full(nsh, np.nan)
    vprev = np.zeros(nsh)
    measure_from = measure_from if measure_from is not None else t_end - 1.0 / TU_GYR
    samp_t = np.linspace(measure_from, t_end, nsample)
    isamp = 0
    rbins = np.geomspace(1, 3000, 301)
    acc = dict(P=[], Ptr=[], Pcr=[], Pfirst=[], t=[], Mtrap=[], Mdust_in=[], prof=np.zeros(len(rbins)), rhoprof=np.zeros(len(rbins) - 1),
               Mdust_prof=np.zeros(len(rbins)))
    def accel(r, act):
        idx = np.argsort(r)
        rs = r[idx]
        mm = np.where(act[idx], m[idx], 0.0)
        Menc_sorted = np.cumsum(mm) - 0.5 * mm
        Menc = np.empty_like(r); Menc[idx] = Menc_sorted
        rr = np.maximum(r, 0.5)
        a = -G * (Menc + Mstat(rr)) / rr**2 + j2 / rr**3 + OL * H0K**2 * rr
        if wall is not None:
            a = a + SIGS**2 * lamp(rr)           # lam' < 0 : inward force on dust
        return a, Menc
    nsteps = int(np.ceil((t_end - t) / dt))
    if wall is not None: set_wall(t)
    a_now, _ = accel(r, active)
    for k in range(nsteps):
        # activate shells reaching turnaround
        newly = (~active) & (tta <= t)
        if newly.any() and t_init is None:
            active |= newly
            r[newly] = rta[newly]; v[newly] = 0.0
            a_now, _ = accel(r, active)
        v_half = v + 0.5 * dt * a_now * active
        r = np.where(active, np.abs(r + dt * v_half), r)
        if wall is not None: set_wall(t + dt)
        a_now, Menc = accel(r, active)
        v = np.where(active, v_half + 0.5 * dt * a_now, 0.0)
        t += dt
        # pericentre / apocentre detection
        peri = active & (vprev < 0) & (v >= 0)
        apo = active & (vprev > 0) & (v <= 0)
        nper[peri] += 1
        if label_nper is not None and interior is not None:
            lab = active & (nper >= label_nper)
            if lab.any():                                  # rule 3'': labelled after its n-th pericentre
                interior = Interior(N=interior.N + m[lab].sum(), Mb=interior.Mb, ab=interior.ab)
                active[lab] = False; m[lab] = 0.0
        first_apo = apo & (nper == 1) & np.isnan(rapo1)
        rapo1[first_apo] = r[first_apo]; tapo1[first_apo] = t
        vprev = v.copy()
        if isamp < nsample and t >= samp_t[isamp]:
            isamp += 1
            Mtot_enc = Menc + Mstat(np.maximum(r, 0.5))
            acc['t'].append(t)
            late = t >= t_end - 1.0 / TU_GYR
            if late:
                acc['nlate'] = acc.get('nlate', 0) + 1
                h, _ = np.histogram(r[active], bins=rbins, weights=m[active])
                acc['rhoprof'] += h
            if wall is not None:
                # potential at the shells (gravitational, incl. outer shells), sorted
                idx = np.argsort(r)
                rs = r[idx]; ms = np.where(active[idx], m[idx], 0)
                Menc_s = np.cumsum(ms) - 0.5 * ms
                outer = np.cumsum((ms / np.maximum(rs, 0.5))[::-1])[::-1] - 0.5 * ms / np.maximum(rs, 0.5)
                Phi_s = -G * (Menc_s / np.maximum(rs, 0.5) + outer)
                # static part
                rg = np.geomspace(0.5, 3e4, 4000)
                Ms = Mstat(rg)
                Phi_stat_g = -np.concatenate([np.cumsum((G * Ms[::-1] / rg[::-1]**2)[:-1] * -np.diff(rg[::-1]))[::-1], [0]]) \
                             - G * Ms[-1] / rg[-1]
                Phi_s = Phi_s + np.interp(rs, rg, Phi_stat_g) - 0.5 * OL * H0K**2 * rs**2
                Phi = np.empty_like(r); Phi[idx] = Phi_s
                r0, w = state['r0'], state['w']; r_out = r0 + w
                Phi_out = np.interp(r_out, rs, Phi_s) if r_out < rs.max() else Phi_s[-1]
                E = 0.5 * v**2 + 0.5 * j2 / np.maximum(r, 0.5)**2 + Phi - SIGS**2 * lam(r)
                trapped = active & (E < Phi_out + 0.5 * j2 / r_out**2)
                Phi_r0 = np.interp(r0, rs, Phi_s)
                reach = trapped & (E >= Phi_r0 - SIGS**2 + 0.5 * j2 / r0**2)
                acc.setdefault('Mreach', []).append(m[reach].sum())
                acc.setdefault('Nlab', []).append(interior.N if interior is not None else 0.0)
                push = np.where(active, m * SIGS**2 * np.abs(lamp(r)) / (4 * np.pi * np.maximum(r, 0.5)**2), 0.0)
                acc['P'].append(push.sum()); acc['Ptr'].append(push[trapped].sum()); acc['Pcr'].append(push[~trapped].sum())
                acc['Pfirst'].append(push[(nper == 0) & (v < 0)].sum())     # first inward crossing only (rule 3')
                acc['Mtrap'].append(m[trapped].sum())
                acc['Mdust_in'].append(m[active & (r < r_out)].sum())
            if late:
                hm, _ = np.histogram(r[active], bins=np.concatenate([[0], rbins]), weights=m[active])
                acc['Mdust_prof'] += np.cumsum(hm)
        if verbose and k % 20000 == 0:
            print(f"  step {k}/{nsteps} t={t*TU_GYR:.2f} Gyr active={active.sum()}", flush=True)
    ns = max(acc.get('nlate', 0), 1)
    out = dict(rbins=rbins, Mdust_prof=acc['Mdust_prof'] / ns, rhoprof=acc['rhoprof'] / ns, m=m, Mc=Mc, tc=tc,
               rta=rta, tta=tta, rapo1=rapo1, tapo1=tapo1, nper=nper, t_end=t_end, Mstat=Mstat,
               M_start=M_start, t_mah=t_mah, M_mah=M_mah, r=r, v=v, active=active, interior=interior,
               M_labelled_extra=M_labelled_extra, j2=j2)
    if wall is not None:
        for kk in ['P', 'Ptr', 'Pcr', 'Pfirst', 'Mtrap', 'Mdust_in', 'Mreach', 'Nlab']:
            out[kk] = np.array(acc[kk])
        out['ts'] = np.array(acc['t'])
        out['wall_end'] = (state['r0'], state['w'])
    return out


def rsp_estimates(out, window_gyr=2.0):
    """splashback estimates: mean / median / 75th pct of first apocentres reached in the last window."""
    sel = np.isfinite(out['rapo1']) & (out['tapo1'] > out['t_end'] - window_gyr / TU_GYR)
    if sel.sum() < 3:
        return np.nan, np.nan, np.nan, 0
    ra, w = out['rapo1'][sel], out['m'][sel]
    o = np.argsort(ra); cw = np.cumsum(w[o]) / w.sum()
    return np.average(ra, weights=w), ra[o][np.searchsorted(cw, 0.5)], ra[o][np.searchsorted(cw, 0.75)], sel.sum()


def steepest_slope(out):
    rb = out['rbins']
    shell_vol = 4 * np.pi / 3 * (rb[1:]**3 - rb[:-1]**3)
    rho = out['rhoprof'] / shell_vol
    rc = np.sqrt(rb[1:] * rb[:-1])
    lr = np.log(rc); lrho = np.log(np.maximum(rho, 1e-30))
    # smooth slope over ~0.1 dex
    k = 5
    sl = (lrho[2 * k:] - lrho[:-2 * k]) / (lr[2 * k:] - lr[:-2 * k])
    rr = rc[k:-k]
    good = (rr > 50) & (rr < 2000) & np.isfinite(sl)
    i = np.argmin(np.where(good, sl, np.inf))
    return rr[i], sl[i], rc, rho


# ---------------- splashback calibration helpers (same formulas as v1_splashback_values.py) -----------------
def rsp_over_r200m(Gam, z=0.0):
    """More, Diemer & Kravtsov 2015, eq. 5"""
    Om = OM * (1 + z)**3 / Ez(z)**2
    return 0.54 * (1 + 0.53 * Om) * (1 + 1.36 * np.exp(-Gam / 3.04))


def m200m_from_m200c(M200c, z=0.0):
    from lib1220 import NFW, RHOCRIT0 as RC0
    hh = NFW(M200c, z)
    rhom = OM * (1 + z)**3 * RC0
    f = lambda R: hh.M(R) - 4 * np.pi / 3 * 200 * rhom * R**3
    R = brentq(f, 0.5 * hh.R200, 5 * hh.R200)
    return hh.M(R), R, hh.R200, hh.c


def gamma_F10(M0, z=0.0, kind="median"):
    from lib1220 import H0_GYR
    a = 1 / (1 + z); z1 = 1.5 / a - 1
    f = lambda zz, M: [-Mdot_F10(M[0], zz, kind) / ((1 + zz) * Ez(zz) * H0_GYR)]
    sol = solve_ivp(f, [z, z1], [M0], rtol=1e-9)
    return np.log(M0 / sol.y[0][-1]) / np.log(1.5)
