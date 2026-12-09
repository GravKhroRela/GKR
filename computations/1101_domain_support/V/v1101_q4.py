"""Q4: satellites with per-domain support. Isolated law dispersions, stripping radius with per-domain binding,
ram-pressure drag on the opaque charge core."""
import sys; sys.path.insert(0, '.')
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from v1101_core import *

import csv
rows = [r for r in csv.reader(l for l in open('/home/claude/depot_gkr/data/astro/dsph_847.csv') if not l.startswith('#'))]
hdr, rows = rows[0], rows[1:]
D = [dict(zip(hdr, r)) for r in rows]
MB_MW = 6e10
rgrid = np.logspace(-1, 3, 3000)

# ---- host: per-domain law around point baryons ----
gbh = G * MB_MW / rgrid**2
ph = Vp_inv(gbh); gh = gbh + ph
Mch = rgrid**2 * ph / G
rhoh = np.gradient(Mch, rgrid) / (4 * np.pi * rgrid**2)
Phi = np.concatenate([[0], np.cumsum(0.5 * (gh[1:] + gh[:-1]) * np.diff(rgrid))])
def rho_host(r): return np.interp(r, rgrid, rhoh)
def Phi_h(r): return np.interp(r, rgrid, Phi)
def g_h(r): return np.interp(r, rgrid, gh)
print(f'host law: V_c(50 kpc)={np.sqrt(g_h(50)*50):.0f} km/s, rho_h(50)={rho_host(50):.2e} Msun/kpc3 = {rho_host(50)/RHO_CBAR:.0f} rhobar_c, rho_h(100)={rho_host(100)/RHO_CBAR:.0f} rhobar_c')

def sat_profile(Mstar, a):
    r = np.logspace(-3.5, 1.5, 4000)
    gb, p, Mc, rho = law_profile(r, lambda x: plummer_M(x, Mstar, a))
    return r, gb, p, Mc, rho

def strip_radius(r, gb, Mc, rho, Mstar, a, Pram, mode):
    """mode 'dust': alpha rho G M_tot/r ; 'pd_force': alpha rho r max_{r'>r}[g_b(r') - V'(G Mc(<r)/r'^2)] ;
    'pd_energy': rho * int_r^inf [g_b - V'(...)] dr'"""
    alpha = 2.0
    res = np.zeros_like(r)
    for i, ri in enumerate(r):
        if mode == 'dust':
            res[i] = alpha * rho[i] * G * (Mc[i] + plummer_M(ri, Mstar, a)) / ri
        else:
            rr = ri * np.logspace(0, 3, 400)
            f = G * plummer_M(rr, Mstar, a) / rr**2 - Vp(np.minimum(G * Mc[i] / rr**2, 0.999 * A0))
            if mode == 'pd_force':
                res[i] = alpha * rho[i] * ri * max(f.max(), 0)
            else:
                res[i] = rho[i] * max(np.trapezoid(f, rr), 0)
    # outermost radius where restoring exceeds ram pressure (restoring decreases outward)
    ok = np.where(res >= Pram)[0]
    return r[ok.max()] if len(ok) else 0.0

def orbit_quantities(rp, ra):
    # planar orbit in host law potential
    E_L = lambda: None
    # V at peri from energy and angular momentum conservation
    Vp2 = 2 * (Phi_h(ra) - Phi_h(rp)) / (1 - (rp / ra)**2)
    Lz = rp * np.sqrt(Vp2); E = 0.5 * Vp2 + Phi_h(rp)
    # time average over radial period of rho_h V (for momentum) and rho_h V^3 (energy)
    def vr(r): return np.sqrt(max(2 * (E - Phi_h(r)) - Lz**2 / r**2, 1e-12))
    # substitution r = rp + (ra-rp)(1-cos t)/2 to avoid endpoint singularities
    th = np.linspace(0, np.pi, 4001)[1:-1]
    r = rp + (ra - rp) * (1 - np.cos(th)) / 2
    dr = (ra - rp) * np.sin(th) / 2
    v = np.array([vr(x) for x in r]); V = np.sqrt(2 * (E - Phi_h(r)))
    dt = dr / v
    T = np.trapezoid(dt, th)
    avg = lambda q: np.trapezoid(q * dt, th) / T
    return np.sqrt(Vp2), 2 * T, avg(rho_host(r) * V), avg(rho_host(r) * V**3), avg(V**2)

for Ups in [2.0, 2.5]:
    print(f'\n=== Upsilon_V = {Ups} ===')
    print(f"{'name':9s} {'sig_obs':>7s} {'sig_iso':>7s} {'dlog':>6s} ok | {'Vp':>4s} {'rhoh_p':>7s} | r_d/r12: dust  pdF   pdE | sig(r_d pdF) | f_bar(<r12) | t_drag(r12) Gyr, dE/E per orbit (r12; r_d dust)")
    npass = 0; npass_s = 0
    for d in D:
        Ms = 10**float(d['logMs']) * Ups / 2; a = float(d['rh_sph']) / 1e3; r12 = 4 * a / 3
        r, gb, p, Mc, rho = sat_profile(Ms, a)
        Mc12 = np.interp(r12, r, Mc); Mb12 = plummer_M(r12, Ms, a)
        sig = np.sqrt(G * (Mb12 + Mc12) / (3 * r12))
        so = float(d['sig']); err = max(float(d['sig_em']), float(d['sig_ep']))
        dl = np.log10(sig / so); tol = max(0.1, 2 * err / so / np.log(10)); ok = abs(dl) <= tol; npass += ok
        rp, ra = float(d['rperi']), float(d['rapo'])
        Vp_, Trad, rV, rV3, V2 = orbit_quantities(rp, ra)
        P = rho_host(rp) * Vp_**2
        rd = {m: strip_radius(r, gb, Mc, rho, Ms, a, P, m) for m in ('dust', 'pd_force', 'pd_energy')}
        rdp = min(rd['pd_force'], r12)
        sig_s = np.sqrt(G * (Mb12 + np.interp(rdp, r, Mc)) / (3 * r12)) if rdp > 0 else np.sqrt(G * Mb12 / (3 * r12))
        dls = np.log10(sig_s / so); npass_s += abs(dls) <= tol
        # drag: cross-section pi r^2 with r = r12 (core retained) ; satellite mass M(<r12)*2 (~ total bound)
        Msat = 2 * (Mb12 + Mc12)
        tdrag = Msat / (rV * np.pi * r12**2) * KPC_KMS_GYR
        dE = rV3 * np.pi * r12**2 * Trad / (0.5 * Msat * V2)
        Mdust = np.interp(rd['dust'], r, Mc) + plummer_M(rd['dust'], Ms, a)
        dE2 = rV3 * np.pi * rd['dust']**2 * Trad / (0.5 * Mdust * V2) if rd['dust'] > 0 else np.nan
        print(f"{d['nom']:9s} {so:7.2f} {sig:7.2f} {dl:+6.2f} {'Y' if ok else 'n'}  | {Vp_:4.0f} {rho_host(rp)/RHO_CBAR:7.0f} | "
              f"{rd['dust']/r12:5.2f} {rd['pd_force']/r12:5.2f} {rd['pd_energy']/r12:5.2f} | {sig_s:5.2f} ({dls:+.2f}) | {Mb12/(Mb12+Mc12):.2f} | {tdrag:5.2f}, {dE:.2f}; {dE2:.2f}  (T_rad={Trad*KPC_KMS_GYR:.2f})")
    print(f'isolated law (no EFE), core intact: {npass}/8 ; with per-domain stripping (force criterion): {npass_s}/8')

print('\nDrag with observed (Wolf) masses: M_sat = 2 * 3 sig_obs^2 r12/G, cross-section pi r12^2 (core retained):')
for d in D:
    a = float(d['rh_sph']) / 1e3; r12 = 4 * a / 3; so = float(d['sig'])
    Mw = 3 * so**2 * r12 / G; Msat = 2 * Mw
    rp, ra = float(d['rperi']), float(d['rapo'])
    Vp_, Trad, rV, rV3, V2 = orbit_quantities(rp, ra)
    dE = rV3 * np.pi * r12**2 * Trad / (0.5 * Msat * V2)
    L = Msat / (rho_host(rp) * np.pi * r12**2)
    # dust-like stripping with observed isothermal charge (1099 picture) vs per-domain (baryons only) with same charge
    rho12 = 3 * so**2 / (4 * np.pi * G * r12**2) * 0.5   # rho ~ V_s^2/(4 pi G r^2), V_s^2 = 3 sig^2 /2? keep order of magnitude
    print(f"  {d['nom']:9s} M_wolf={Mw:.2e}  path to sweep own mass at peri = {L:6.0f} kpc ; dE/E per orbit = {dE:.2f} ; T_rad={Trad*KPC_KMS_GYR:.2f} Gyr")
