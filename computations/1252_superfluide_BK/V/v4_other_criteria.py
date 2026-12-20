"""1252 / V - Q2 (coordinator's check): do the usual loss-of-coherence criteria ever act in the GKR?

(1) occupation number n lambda_dB^3, lambda_dB = h/(m v): background (rhobar = 0.26 rho_crit, v = 200 km/s as E) and halo.
(2) lambda-independent pair scattering bounded by Ly-alpha: a_pp < 1e-25 m (quoted by E from 1241, not re-derived here)
    and kappa_eq <= 2e-9 kpc^2 (v27): sigma/m vs the BK thermalisation requirement (BK 2015 eq.14:
    sigma/m >= 52 (1+z)^{-7/2} (m/eV)^4 (M/1e12)^{2/3} cm^2/g) ; thermal edge radius Gamma t_dyn = 1 (Bose-enhanced).
(3) Landau critical velocity of the v27 charge, omega^2 = omega0^2 + c_s^2 k^2 + (hbar k^2/2m)^2:
    v_L = min omega/k = sqrt(c_s^2 + hbar omega0/m), c_s^2 = 4 pi G kappa rho ; vs halo / infall speeds.
(4) gravitational condensation time (Levkov, Panin & Tkachev 2018, eq.4, hbar = c = 1):
    tau_gr = b sqrt2/(12 pi^3) m v^6/(G^2 n^2 Lambda) -> SI: b sqrt2/(12 pi^3) m^3 v^6/(G^2 rho^2 hbar^3 Lambda).
(5) multi-stream coherence: coherence length lambda_dB vs scale; which medium is single-stream.
Run: python3 -I -B v4_other_criteria.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1252/V')
import numpy as np
from scipy.optimize import brentq
from lib1252 import (Galaxy, Halo, rate, cross_section_contact, m_kg, HPL, HBAR, G_SI, RHO_SI, KPC_M, GYR_S, T_AGE,
                     RHOCRIT0, RHOBAR_C, G, FOURPIG, A0, EV, C_SI)

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

law = Galaxy(6e10, 3.0, 180.0); MW = Halo(1.2e12, 6e10, 3.0)
MS = (6e-3, 1.2e-2)

P('=== (1) occupation number n lambda_dB^3, lambda_dB = h/(m v) ===')
def occ(rho, v, m): return (rho * RHO_SI / m_kg(m)) * (HPL / (m_kg(m) * v * 1e3))**3
for m in MS:
    P('  m = %.0e eV: background 0.26 rho_crit, v = 200: %.1e ; v = 1 km/s: %.1e ; MW law charge at 8 kpc (v=200): %.1e ;'
      ' at 435 kpc (v=173): %.1e' % (m, occ(0.26 * RHOCRIT0, 200, m), occ(0.26 * RHOCRIT0, 1, m), occ(law.rho_law(8.0), 200, m),
                                      occ(law.rho_law(435.0), 173, m)))
P('  -> degenerate everywhere (also hot): the T < T_c criterion never acts for 6-12 meV [cf. v2_criteria (A)]')

P('\n=== (2) lambda-independent pair scattering (acts at lambda = 0 too) ===')
for m in MS:
    mk = m_kg(m)
    s_apP = 8 * np.pi * (1e-25)**2 / mk * 10          # cm^2/g  (m^2/kg -> cm^2/g : x10)
    s_kap = cross_section_contact(m, kappa_kpc2=2e-9)[0] / mk * 10
    need = 52 * (1 + 2)**-3.5 * m**4 * 1.2**(2 / 3)
    need1 = 52 * m**4 * 1.2**(2 / 3)
    P('  m = %.0e eV: sigma/m = %.1e (a_pp = 1e-25 m) ; %.1e (kappa_eq = 2e-9 kpc^2) cm^2/g ; BK eq.14 needs >= %.1e (z=2) / %.1e (z=0)'
      ' -> ratio available/needed = %.1e' % (m, s_apP, s_kap, need, need1, s_apP / need))
    P('                 vs BK fiducial 0.1-1 cm^2/g (m ~ eV): ratio %.0e-%.0e' % (s_apP / 1.0, s_apP / 0.1))
    # thermal edge, Bose-enhanced, a = 1e-25 m : Gamma t_dyn = 1 on the MW law tail
    def f(r, a=1e-25):
        rho = law.rho_law(r) * RHO_SI; v = law.Vf * 1e3
        nocc = (rho / mk) * (HPL / (mk * v))**3
        G_ = nocc * v * rho * 8 * np.pi * a**2 / mk
        return np.log(G_ * r * KPC_M / v)
    for a in (1e-25, 1.4e-26):
        try:
            Re = brentq(lambda r: f(r, a), 1.0, 5000.0)
        except ValueError:
            Re = float('nan')
        P('    a = %.1e m: Bose-enhanced thermal edge (Gamma r/V = 1) on the MW law tail: R_T = %.0f kpc' % (a, Re))
    # same for a dwarf and LMC-like
    for nm, Mb, ab in (('Mb=3e9 (LMC-like)', 3.2e9, 1.0), ('Mb=1e8 dwarf', 1e8, 0.4)):
        g = Galaxy(Mb, ab, 100.0)
        def fg(r, a=1e-25):
            rho = g.rho_law(r) * RHO_SI; v = g.Vf * 1e3
            nocc = (rho / mk) * (HPL / (mk * v))**3
            return np.log(nocc * v * rho * 8 * np.pi * a**2 / mk * r * KPC_M / v)
        try:
            Re = brentq(fg, 0.05, 5000.0)
        except ValueError:
            Re = float('nan')
        P('    %s (V_f = %.0f): R_T = %.1f kpc' % (nm, g.Vf, Re))

P('\n=== (3) Landau critical velocity of the v27 charge (kappa = 0.1 kpc^2) ===')
for r in (1.0, 8.0, 50.0, 180.0, 435.0):
    rho = law.rho_law(r)
    cs = np.sqrt(FOURPIG * 0.1 * rho)                  # km/s
    om0 = np.sqrt(2 * G * law.Mbar(r) / r**3) / 3.086e16  # ~ omega_par, 1/s
    for m in MS:
        corr = HBAR * om0 / m_kg(m) / 1e6               # (km/s)^2
    P('  r = %5.0f kpc: rho = %.2e Msun/kpc^3, c_s = %.3f km/s, hbar omega0/m = %.1e (km/s)^2 -> v_L = %.3f km/s ; V_c = %.0f km/s'
      % (r, rho, cs, corr, np.sqrt(cs**2 + corr), np.sqrt(G * (law.Mbar(r) + law.Mlaw(r)) / r)))
rho_need = 100.0**2 / (FOURPIG * 0.1)
P('  c_s = 100 km/s needs rho = %.1e Msun/kpc^3 (the law reaches this only at r = %.2f kpc)'
  % (rho_need, brentq(lambda r: law.rho_law(r) - rho_need, 1e-3, 100.0)))

P('\n=== (4) gravitational condensation time (Levkov+2018), b = 0.7 ===')
def tau_gr(rho, v, m, L_kpc):
    mk = m_kg(m); rr = rho * RHO_SI; vv = v * 1e3
    Lam = np.log(mk * vv * L_kpc * KPC_M / HBAR)
    return 0.7 * np.sqrt(2) / (12 * np.pi**3) * mk**3 * vv**6 / (G_SI**2 * rr**2 * HBAR**3 * Lam)
for m in MS:
    for r in (8.0, 435.0):
        P('  m = %.0e eV, r = %.0f kpc (law charge, v = V_f): tau_gr = %.1e s = %.1e t_age' % (m, r, tau_gr(law.rho_law(r), law.Vf, m, r),
                                                                                      tau_gr(law.rho_law(r), law.Vf, m, r) / T_AGE))
    P('  m = %.0e eV, background rhobar, v = 1 km/s, L = 1 Mpc: tau_gr = %.1e t_age' % (m, tau_gr(RHOBAR_C, 1.0, m, 1000.0) / T_AGE))
P('  self-interaction condensation ~ 1/Gamma(Bose): v27 contact at lambda = 1 -> Gamma t_dyn ~ 1e12 (v2_criteria B); 0 at lambda = 0')

P('\n=== (5) coherence length vs streams ===')
for m in MS:
    P('  m = %.0e eV: lambda_dB = h/(m v) = %.2f m (v = 200 km/s) ; %.0f m (v = 1 km/s)' % (m, HPL / (m_kg(m) * 2e5), HPL / (m_kg(m) * 1e3)))
P('  a virialised (multi-stream) region has phase coherence only over ~lambda_dB (granules) until collisions condense it;'
  ' the cold infall/background is single-stream: by phase coherence the BACKGROUND is the coherent medium.')
open('/home/claude/gkr/dossier_1252/V/v4_other_criteria_out.txt', 'w').write('\n'.join(out) + '\n')
