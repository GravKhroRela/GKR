"""Dossier 1251 - verifier V. A soft (gamma < 1) equation of state for the charge, added to the v27 static sphere.

Physics imported (not copied) from earlier V libraries: lib1229 (constants, rotor potential V, U1, law),
lib1230 (MW baryons, trial wall family), lib1249 (Pi, dPi, galaxy(), law_profile), lib1237 (ell_of_K).
Units: kpc, km/s, Msun ; energy densities / pressures in Msun (km/s)^2 / kpc^3 (PI0 = 5.10e7 in these units).

Energy per unit volume (spherical, static, kappa = 0; v27 'Bilan complet') plus an internal energy e(rho) of the charge:
    e = K u'^2/2 + Pi(lam) - lam sig*^2 rho + e(rho) + [lam V(q) - (1-lam)^2 q^2/2 - g_b q]/4piG ,  q = G M(<r)/r^2
The state-field equation is unchanged (e(rho) does not depend on lam : universal EOS of the condensate).
Charge equilibrium (gradient of the chemical potential, force per unit mass), with enthalpy H = h(rho) = e'(rho):
    dH/dr = lam V'(q) - (1-lam)^2 q - g_b - sig*^2 |lam'|        (P'/rho = dH/dr)
Wall force (local, independent of any identity):  FJ = int (-lam') J dr ,
    J = Pi'(lam) - sig*^2 rho + [V(q) + (1-lam) q^2]/4piG - K lap(u)/lam_u   (> 0 : net inward pressure)

EOS family (barotropic, universal): sound speed  c_s^2 = s0^2 (rho/rho0)^(gamma-1), rho0 = PI0/sig*^2 (birth density).
    gamma = 0 : logotrope P = A ln(rho/rho_*), A = s0^2 rho0 ; gamma = -1 : Chaplygin P = -A/rho ; gamma = 1 : isothermal.
"""
import sys
for p in ('/home/claude/gkr/dossier_1249/V', '/home/claude/gkr/dossier_1237/V', '/home/claude/gkr/dossier_1234/V',
          '/home/claude/gkr/dossier_1232/V', '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1229/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.integrate import solve_ivp, simpson
from lib1229 import (G, FOURPIG, A0, A0_SI, SIGS, PI0, KU, q_law, U1, V, dV, Ez, Pi0, KPC_M, MSUN, UNIT_P, RHOCRIT0,
                     H0_KPC, C_KMS)
from lib1230 import Hernquist, MW, REX, N_MW, step_fields
from lib1237 import ell_of_K
from lib1249 import galaxy, law_profile, dPi, Pi

RHO0 = PI0 / SIGS**2                     # birth density (Msun/kpc^3), = 6.6 rho_crit
RHOBAR = PI0 / (25.1 * SIGS**2)          # mean cosmic charge density implied by the birth threshold (0.262 rho_crit)
E_A0 = A0**2 / FOURPIG


class EOS:
    """c_s^2 = s0^2 (rho/rho0)^(gamma-1).  h(rho) = int c_s^2 drho/rho, P(rho) = int c_s^2 drho (constants dropped)."""
    def __init__(self, gamma, s0, rho0=RHO0):
        self.g, self.s0, self.r0 = gamma, s0, rho0
        self.n = 1.0 - gamma
    def cs2(self, rho):
        return self.s0**2 * (np.asarray(rho, float) / self.r0)**(self.g - 1)
    def h(self, rho):
        x = np.asarray(rho, float) / self.r0
        if abs(self.g - 1) < 1e-12:
            return self.s0**2 * np.log(x)
        return self.s0**2 * x**(self.g - 1) / (self.g - 1)
    def rho_of_h(self, H):
        H = np.asarray(H, float)
        if abs(self.g - 1) < 1e-12:
            return self.r0 * np.exp(H / self.s0**2)
        y = H * (self.g - 1) / self.s0**2          # = x^(g-1) > 0 for valid H
        return self.r0 * np.where(y > 0, np.abs(y), np.nan)**(1.0 / (self.g - 1))
    def P(self, rho):
        x = np.asarray(rho, float) / self.r0
        if abs(self.g) < 1e-12:
            return self.s0**2 * self.r0 * np.log(x)
        return self.s0**2 * self.r0 * x**self.g / self.g
    def label(self):
        return 'gamma=%+.2f s0=%.0f km/s' % (self.g, self.s0)


def lam_profile(r, r0, w):
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    return lam, u, up, upp, lamu, lamu * up


def law_cold(r, bar):
    """cold v27 law at lam = 1: M_law(r), rho_law(r)"""
    gb = bar.gb(r)
    q = np.array([q_law(x) for x in np.atleast_1d(gb)])
    M = r**2 * q / G
    return M, q


def ell_growth(r, bar, eos):
    """growth length of a perturbation of the hydrostatic law region: ell^2 = c_s^2/(4piG rho V''(q))"""
    from lib1230 import d2V
    M, q = law_cold(r, bar)
    rho = np.gradient(M, r) / (4 * np.pi * r**2)
    return np.sqrt(eos.cs2(rho) / (FOURPIG * rho * d2V(q))), rho, q


def choose_rs(bar, eos, r_ref, target=22.0, rmin=2.0, dr=0.25):
    """start radius in the law region such that int_{rs}^{r_ref} dr/ell_g ~ target (exponential sensitivity bound),
    and ell_g(rs) >= 2 dr (RK4 stability)"""
    r = np.linspace(rmin, r_ref, 4000)
    ell, rho, q = ell_growth(r, bar, eos)
    inv = 1 / np.maximum(ell, 1e-30)
    cum = np.cumsum(inv[::-1] * (r[1] - r[0]))[::-1]          # int_r^{r_ref}
    ok = (cum < target) & (ell > 2.5 * dr)
    i = np.argmax(ok) if ok.any() else len(r) - 1
    return max(r[i], rmin)


class Integrator:
    """vectorised fixed-step RK4 for (M, H) through the trial wall; many starting values at once."""
    def __init__(self, bar, eos, r0, w, rs, r_end, dr=0.25):
        self.bar, self.eos = bar, eos
        n = max(int(np.ceil((r_end - rs) / dr)), 2)
        self.r = rs + dr * np.arange(n + 1); self.dr = (r_end - rs) / n; self.r = rs + self.dr * np.arange(n + 1)
        rh = np.concatenate([self.r, self.r[:-1] + self.dr / 2]); rh.sort()
        self.rr = rh
        lam, u, up, upp, lamu, lamp = lam_profile(rh, r0, w)
        self.lam, self.alamp, self.gb = lam, np.abs(lamp), bar.gb(rh)

    def f(self, k, M, H, alive):
        r = self.rr[k]; lam = self.lam[k]
        q = G * M / r**2
        bad = (q >= A0 * (1 - 1e-12)) | ((H >= 0) if self.eos.g < 1 else False)
        Hs = np.where(bad, -1.0, H) if self.eos.g < 1 else H
        rho = self.eos.rho_of_h(Hs)
        qq = np.minimum(q, A0 * (1 - 1e-12))
        dH = lam * dV(qq) - (1 - lam)**2 * qq - self.gb[k] - SIGS**2 * self.alamp[k]
        return np.where(alive, 4 * np.pi * r**2 * rho, 0.0), np.where(alive, dH, 0.0), bad

    def run(self, M0, H0, store=False, i_stop=None):
        M = np.array(M0, float) * np.ones_like(np.atleast_1d(H0), dtype=float); H = np.array(H0, float).copy()
        alive = np.ones_like(H, bool); over = np.zeros_like(H, bool); thin = np.zeros_like(H, bool)
        n = len(self.r) - 1 if i_stop is None else i_stop
        dr = self.dr
        if store:
            Ms = [M.copy()]; Hs = [H.copy()]
        for i in range(n):
            k0, k1, k2 = 2 * i, 2 * i + 1, 2 * i + 2
            a1, b1, x1 = self.f(k0, M, H, alive)
            a2, b2, x2 = self.f(k1, M + dr / 2 * a1, H + dr / 2 * b1, alive)
            a3, b3, x3 = self.f(k1, M + dr / 2 * a2, H + dr / 2 * b2, alive)
            a4, b4, x4 = self.f(k2, M + dr * a3, H + dr * b3, alive)
            M = M + dr / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            H = H + dr / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            nb = alive & (x1 | x2 | x3 | x4 | (G * M / self.r[i + 1]**2 >= A0 * (1 - 1e-12)) |
                          ((H >= 0) if self.eos.g < 1 else False))
            over |= nb; alive &= ~nb
            rho = self.eos.rho_of_h(np.where(H < 0, H, -1.0) if self.eos.g < 1 else H)
            nt = alive & (rho < 1e-10 * RHO0)
            thin |= nt; alive &= ~nt
            if store:
                Ms.append(M.copy()); Hs.append(H.copy())
            if not alive.any():
                break
        out = dict(M=M, H=H, over=over, thin=thin, alive=alive, i_end=i + 1)
        if store:
            out['Ms'] = np.array(Ms); out['Hs'] = np.array(Hs)
        return out


def solve_charge(bar, eos, r0, w, N, rs=None, r_ref=None, dr=0.25, nbatch=11, nvec=41, r_far=1500.0):
    """Find the starting density at rs (on the cold law) such that the charge enclosed at R_h = r0 + w/2 equals N.
    Returns the profile through the wall and out to R_h + w + r_far, or None."""
    Rh = r0 + w / 2
    if r_ref is None:
        r_ref = min(Rh, 2.5 * REX)
    if rs is None:
        rs = choose_rs(bar, eos, r_ref, dr=dr)
    rs = min(rs, 0.8 * r0) if r0 > 5 else rs
    rr = np.array([rs * 0.999, rs, rs * 1.001])
    Mm, _ = law_cold(rr, bar)
    Ms = float(Mm[1]); rho_s = (Mm[2] - Mm[0]) / (rr[2] - rr[0]) / (4 * np.pi * rs**2)
    itg = Integrator(bar, eos, r0, w, rs, Rh + w / 2 + r_far, dr=dr)
    ih = int(np.searchsorted(itg.r, Rh))

    def score(dls):
        res = itg.run(Ms, eos.h(rho_s * np.exp(dls)), i_stop=ih)
        sc = np.where(res['over'], 1, np.sign(res['M'] - N))
        return sc
    lo, hi = -4.0, 4.0
    for b in range(nbatch):
        grid = np.linspace(lo, hi, nvec)
        sc = score(grid)
        idx = np.where((sc[:-1] < 0) & (sc[1:] > 0))[0]
        if idx.size == 0:
            if b == 0:
                return dict(ok=False, sc=sc, rs=rs)
            break
        i = idx[-1]
        lo, hi = grid[i], grid[i + 1]
    dl = lo
    res = itg.run(Ms, np.array([eos.h(rho_s * np.exp(dl))]), store=True)
    nmax = res['Ms'].shape[0]
    r = itg.r[:nmax]; M = res['Ms'][:, 0]; H = res['Hs'][:, 0]
    return dict(ok=True, r=r, M=M, H=H, rs=rs, dl=dl, Ms=Ms, over=bool(res['over'][0]), thin=bool(res['thin'][0]))


def wall_force(bar, eos, r0, w, N, K, res=None, **kw):
    """FJ (net inward pressure, PI0 units) on the trial wall with the hydrostatic charge (N inside R_h)."""
    if res is None:
        res = solve_charge(bar, eos, r0, w, N, **kw)
    if res is None or not res['ok']:
        return None
    r_in = np.geomspace(0.05, res['rs'], 400)[:-1]
    Mc_in, _ = law_cold(r_in, bar)
    r = np.concatenate([r_in, res['r']]); M = np.concatenate([Mc_in, res['M']])
    H = res['H']
    rho_out = eos.rho_of_h(np.where(H < 0, H, -1e-300) if eos.g < 1 else H)
    rho_in = np.gradient(Mc_in, r_in) / (4 * np.pi * r_in**2)
    rho = np.concatenate([rho_in, rho_out])
    o = np.argsort(r); r, M, rho = r[o], M[o], rho[o]
    r, iu = np.unique(r, return_index=True); M, rho = M[iu], rho[iu]
    lam, u, up, upp, lamu, lamp = lam_profile(r, r0, w)
    q = G * M / r**2
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(np.minimum(q, A0)) + (1 - lam) * q**2) / FOURPIG
    J = np.where(mid, dPi(lam) - SIGS**2 * rho + Pq - K * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    FJ = simpson(-lamp * J, x=r)
    fL = simpson(-lamp * np.where(mid, SIGS**2 * rho, 0), x=r)        # latent push of the charge in the wall
    fP = simpson(-lamp * np.where(mid, dPi(lam), 0), x=r)
    fQ = simpson(-lamp * np.where(mid, Pq, 0), x=r)
    fK = FJ - fP - fQ + fL
    Rh = r0 + w / 2
    Mb = bar.Mb * r**2 / (r + bar.ab)**2
    Vc = np.sqrt(G * (M + Mb) / r)
    # law reference with unlimited charge (for V/V_law) and the cold-inventory law
    Ml, _ = law_cold(r, bar)
    Vl = np.sqrt(G * (Ml + Mb) / r)
    qh = np.interp(Rh, r, q)
    rho_coex = (PI0 / 2 + U1(qh) / FOURPIG) / SIGS**2
    # radius where the charge falls 10 % below the unlimited law
    dev = M / Ml
    ilaw = np.argmax((dev < 0.9) & (r > 5))
    MRh = np.interp(Rh, r, M)
    return dict(resolved=abs(MRh / N - 1) < 2e-3, r0=r0, w=w, Rh=Rh, FJ=FJ / PI0, fL=fL / PI0, fP=fP / PI0, fQ=fQ / PI0, fK=fK / PI0,
                rho_in=np.interp(r0, r, rho) / RHO0, rho_h=np.interp(Rh, r, rho) / RHO0,
                rho_out=np.interp(r0 + w, r, rho) / RHO0, rho_coex=rho_coex / RHO0,
                r_law=r[ilaw], M_Rh=np.interp(Rh, r, M), r=r, M=M, rho=rho, q=q, Vc=Vc, Vl=Vl, lam=lam, res=res,
                Ninside_env=np.interp(Rh, r, M) - np.interp(min(r[ilaw], Rh), r, M))


def tau_eff(r, bar, eos):
    """fraction of the field carried by pressure on the (cold) law profile: |P'|/(rho g), g = g_b + q"""
    M, q = law_cold(r, bar)
    rho = np.gradient(M, r) / (4 * np.pi * r**2)
    dlnrho = np.gradient(np.log(rho), r)
    return eos.cs2(rho) * np.abs(dlnrho) / (bar.gb(r) + q), rho


def solve_charge_c(bar, eos, r0, w, N, dl_tol=0.01, rs_min=4.0, shrink=0.8, r_far=1500.0, tolN=2e-3, maxit=30):
    """Physical version of solve_charge: the start density at rs may differ from the cold law by at most dl_tol
    (enthalpy continuous with the law region inside rs; only the growing mode is seeded), AND the inventory inside R_h
    must be reached (|M(R_h)/N - 1| < tolN).  rs is moved inward (x 0.8) when an earlier departure from the law is
    needed (dl < -dl_tol or flood) and outward (/ 0.85) when a later one is needed (dl > dl_tol, or the bracket
    collapses on a numerical discontinuity with M(R_h) < N: the departure lies beyond the reach of double precision).
    status: 'ok' ; 'law<rs_min' (the law region would have to end inside rs_min: flooded domain) ; 'compressed' ;
    'noconv'."""
    Rh = r0 + w / 2
    rs = min(choose_rs(bar, eos, min(Rh, 2.5 * REX)), 0.8 * r0)
    tries = []; best = None
    for it in range(maxit):
        ell, _, _ = ell_growth(np.array([rs * 0.99, rs, rs * 1.01]), bar, eos)
        dr = float(min(0.25, max(ell[1] / 3.0, 0.02)))
        res = solve_charge(bar, eos, r0, w, N, rs=rs, dr=dr, r_far=r_far)
        if not res['ok']:
            sc = res['sc']
            tag = 'flood' if np.all(sc > 0) else ('empty' if np.all(sc < 0) else 'nobr')
            tries.append((rs, tag))
            if tag == 'flood':
                if rs * shrink < rs_min: return dict(ok=False, status='law<rs_min', tries=tries, rs=rs)
                rs *= shrink; continue
            if tag == 'empty':
                if rs / 0.85 > 0.95 * r0: return dict(ok=False, status='compressed', tries=tries, rs=rs)
                rs /= 0.85; continue
            return dict(ok=False, status='nobr', tries=tries, rs=rs)
        MR = float(np.interp(Rh, res['r'], res['M']))
        tries.append((rs, res['dl'], MR / N))
        if abs(res['dl']) <= dl_tol and abs(MR / N - 1) < tolN:
            res['status'] = 'ok'; res['tries'] = tries; res['MRh_N'] = MR / N
            return res
        if res['dl'] < -dl_tol:
            if rs * shrink < rs_min: return dict(ok=False, status='law<rs_min', tries=tries, rs=rs)
            rs *= shrink
        elif res['dl'] > dl_tol or MR < N:
            if rs / 0.85 > 0.95 * r0: return dict(ok=False, status='compressed', tries=tries, rs=rs)
            rs /= 0.85
        else:
            return dict(ok=False, status='noconv', tries=tries, rs=rs)
    return dict(ok=False, status='noconv', tries=tries, rs=rs)
