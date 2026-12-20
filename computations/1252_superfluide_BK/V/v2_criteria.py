"""1252 / V - Q2/Q3: coherence criteria of the charge written in v27 variables.

(A) degeneracy (BK: T < T_c): D = n lambda_T^3/zeta(3/2), kT = m sigma^2.
    charge profiles: (i) inherited halo (1-fb) NFW with isotropic Jeans sigma (potential NFW + Hernquist baryons);
                     (ii) law charge rho_law(r) extended beyond r_ex, sigma = V/sqrt2.
    -> edge radius for the v27 mass window (6-12 meV), and the m needed for an edge at 410-460 kpc (MW);
       then edges of the other objects, groups/clusters, background, at that m.
(B) thermalisation with the v27 contact (a = G kappa lam^3 m^3/hbar^2, sigma = 8 pi a^2), with/without Bose factor;
    Gamma t_dyn and Gamma t_age at 410-460 kpc; lambda-independent quartic bounded by Ly-alpha (kappa_eq <= 2e-9 kpc^2).
(C) virialised-region edge (splashback, More, Diemer & Kravtsov 2015: R_sp = 0.8-1.5 R200m) and its mean enclosed
    density in units of rho_nais = Pi0/sig*^2.
Run: python3 -I -B v2_criteria.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1252/V')
import numpy as np
from scipy.optimize import brentq
from lib1252 import (Halo, Galaxy, OBJECTS, GROUPS, degeneracy, sigma_crit, cross_section_contact, rate,
                     RHO_NAIS, RHOBAR_C, RHOCRIT0, G, FOURPIG, GYR_S, T_AGE, KPC_M, PI0, SIGS)

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

MW = Halo(1.2e12, 6e10, 3.0, 'MW')
MWlaw = Galaxy(6e10, 3.0, 180.0, 'MW')
P('MW: inherited halo M200 = 1.2e12, c = %.2f, R200c = %.0f kpc, R200m = %.0f kpc ; law V_f = %.1f km/s'
  % (MW.n.c, MW.n.R200, MW.R200m(), MWlaw.Vf))
P('rho_crit = %.1f Msun/kpc^3 ; rho_nais = Pi0/sig*^2 = %.0f (= %.2f rho_crit) ; mean charge rhobar = %.1f'
  % (RHOCRIT0, RHO_NAIS, RHO_NAIS / RHOCRIT0, RHOBAR_C))

# ---------------- (A) degeneracy -----------------------------------------------------------------
P('\n=== (A) degeneracy D = n lambda_T^3 / zeta(3/2) ===')
P('  MW profiles at r = 100/200/300/410/460/600/1000 kpc:')
rr = np.array([100, 200, 300, 410, 460, 600, 1000.0])
rho_i = MW.rho_c(rr); sig_i = np.array([MW.sigma(r) for r in rr])
rho_l = MWlaw.rho_law(rr); sig_l = np.array([MWlaw.Vf / np.sqrt(2)] * len(rr))
P('   inherited: rho = %s Msun/kpc^3 ; sigma = %s km/s' % (np.array2string(rho_i, precision=0), np.array2string(sig_i, precision=0)))
P('   law      : rho = %s ; sigma = V_f/sqrt2 = %.0f' % (np.array2string(rho_l, precision=0), sig_l[0]))
for m in (6e-3, 1.2e-2):
    P('   m = %.0e eV: D(inherited) = %s ; D(law) = %s' % (m, np.array2string(degeneracy(rho_i, sig_i, m), precision=1),
                                                       np.array2string(degeneracy(rho_l, sig_l, m), precision=1)))
# edge radius for v27 window: D(r) = 1 on the extrapolated r^-3 (NFW) or r^-2 (law) tails
for m in (6e-3, 1.2e-2):
    # NFW tail rho ~ r^-3, sigma roughly constant-> D ~ r^-3 ; law rho ~ r^-2 : D ~ r^-2
    D460i = degeneracy(MW.rho_c(460.0), MW.sigma(460.0), m)
    D460l = degeneracy(MWlaw.rho_law(460.0), MWlaw.Vf / np.sqrt(2), m)
    P('   m = %.0e eV: edge on extrapolated tails ~ %.1e kpc (inherited, r^-3) / %.1e kpc (law, r^-2)'
      % (m, 460 * D460i**(1 / 3), 460 * D460l**0.5))

def edge(profile, m, rlo=20.0, rhi=5000.0):
    f = lambda r: np.log(degeneracy(*profile(r), m))
    if f(rlo) < 0: return rlo
    if f(rhi) > 0: return np.inf
    return brentq(f, rlo, rhi, xtol=1e-3)
prof_i = lambda r: (MW.rho_c(r), MW.sigma(r))
prof_l = lambda r: (MWlaw.rho_law(r), MWlaw.Vf / np.sqrt(2))
P('\n  m needed for an MW degeneracy edge at 410 / 460 kpc:')
mneed = {}
for lab, prof in (('inherited', prof_i), ('law', prof_l)):
    res = []
    for Rt in (410.0, 460.0):
        mm = brentq(lambda lm: np.log(degeneracy(*prof(Rt), 10**lm)), -3, 2)
        res.append(10**mm)
    mneed[lab] = res
    P('   %-9s: mc^2 = %.2f eV (410) ; %.2f eV (460)' % (lab, res[0], res[1]))
P('  (v27: degeneracy at 300 kpc needs mc^2 <= 3.4-4.5 eV ; convergence window 6e-3 - 1.2e-2 eV)')

m_star = np.sqrt(mneed['inherited'][0] * mneed['inherited'][1])
P('\n  At m* = %.2f eV (inherited, MW edge ~435 kpc): edge of each object (inherited halo, Jeans sigma):' % m_star)
P('   %-22s %9s %7s %7s %9s %9s' % ('objet', 'M200', 'R200c', 'R200m', 'R_deg', 'R_deg/R200m'))
for nm, M200, Mb, ab in OBJECTS:
    H = Halo(M200, Mb, ab, nm)
    Re = edge(lambda r: (H.rho_c(r), H.sigma(r)), m_star, rlo=1.0, rhi=50 * H.n.R200)
    P('   %-22s %9.2e %7.0f %7.0f %9.0f %9.2f' % (nm, M200, H.n.R200, H.R200m(), Re, Re / H.R200m()))
P('  groups and clusters (M200; inherited NFW): D at r = 0.1, 0.5, 1 R200c (D > 1 coherent)')
for nm, M200, Mb, ab in GROUPS:
    H = Halo(M200, Mb, ab, nm)
    Ds = [degeneracy(H.rho_c(x * H.n.R200), H.sigma(x * H.n.R200), m_star) for x in (0.1, 0.5, 1.0)]
    Re = edge(lambda r: (H.rho_c(r), H.sigma(r)), m_star, rlo=1.0, rhi=50 * H.n.R200)
    P('   %-14s R200c=%5.0f kpc : D = %s ; edge = %.0f kpc = %.2f R200c' % (nm, H.n.R200, ' / '.join('%.2f' % d for d in Ds), Re, Re / H.n.R200))

P('\n  Background (mean charge rhobar = %.1f Msun/kpc^3): D for sigma_bg = 0.1 / 1 / 10 / 30 km/s' % RHOBAR_C)
for m in (6e-3, 1.2e-2, m_star):
    P('   m = %.3g eV: D = %s ; T = T_c at sigma = %.2f km/s' % (m, ' / '.join('%.2e' % degeneracy(RHOBAR_C, s, m) for s in (0.1, 1, 10, 30)), sigma_crit(RHOBAR_C, m)))

# ---------------- (B) thermalisation --------------------------------------------------------------
P('\n=== (B) thermalisation with the v27 contact (lambda = 1, kappa = 0.1 kpc^2) ===')
for m in (1.0, 6e-3, 1.2e-2):
    s, a = cross_section_contact(m)
    P('   m = %.3g eV: a = %.2e m, sigma/m = %.2e cm^2/g (v27: 1.5e15 (mc2/eV)^5 = %.2e)' % (m, a, s / (m * 1.602e-19 / 2.998e8**2) * 10, 1.5e15 * m**5))
for R in (410.0, 460.0):
    rho = MWlaw.rho_law(R); v = MWlaw.Vf; tdyn = R * KPC_M / (v * 1e3)
    for m in (6e-3, 1.2e-2, m_star):
        Gb, nocc = rate(rho, v, m, bose=True)
        Gn, _ = rate(rho, v, m, bose=False)
        P('   R = %.0f kpc (law charge %.0f Msun/kpc^3, v = %.0f): m = %.3g eV: N_occ = %.1e ; Gamma t_dyn = %.1e (Bose) / %.1e (no Bose) ; Gamma t_age = %.1e / %.1e'
          % (R, rho, v, m, nocc, Gb * tdyn, Gn * tdyn, Gb * T_AGE, Gn * T_AGE))
# thermal edge with the law charge, no Bose, Gamma t_dyn = 1 : rho sigma/m v r/v = 1 -> R = (sigma/m) V^2/(4 pi G) (rho_law ~ V^2/4piGr^2)
P('  no-Bose thermal edge R_T = (sigma/m) V_f^2/(4 pi G) on the law tail:')
for m in (3e-3, 4e-3, 6e-3, 1.2e-2):
    s, _ = cross_section_contact(m)
    sm = s / (m * 1.602e-19 / 2.998e8**2)   # m^2/kg
    Vf = MWlaw.Vf * 1e3
    RT = sm * Vf**2 / (4 * np.pi * 6.674e-11) / KPC_M
    P('   m = %.0e eV: R_T(MW) = %.2e kpc ; scaling R_T ~ V_f^2 ~ M_b^{1/2}' % (m, RT))
# Gamma with Bose factor is independent of m^-? check scaling
P('  Bose-enhanced rate scales as m^1 (N_occ ~ m^-4, sigma/m ~ m^5): Gamma(1.2e-2)/Gamma(6e-3) = %.2f'
  % (rate(1e3, 100, 1.2e-2)[0] / rate(1e3, 100, 6e-3)[0]))
# lambda-independent quartic, Ly-alpha bound kappa_eq <= 2e-9 kpc^2
P('  lambda-independent quartic (kappa_eq <= 2e-9 kpc^2, Ly-alpha bound quoted by v27):')
for m in (6e-3, 1.2e-2, m_star):
    for R in (20.0, 100.0, 435.0):
        rho = MWlaw.rho_law(R); v = MWlaw.Vf; tdyn = R * KPC_M / (v * 1e3)
        Gb, _ = rate(rho, v, m, kappa_kpc2=2e-9, bose=True); Gn, _ = rate(rho, v, m, kappa_kpc2=2e-9, bose=False)
        P('   m = %.3g eV, r = %.0f kpc: Gamma t_dyn = %.1e (Bose) / %.1e (no Bose)' % (m, R, Gb * tdyn, Gn * tdyn))
P('  background (lambda = 0): contact g_c ~ lambda^3 = 0 -> Gamma = 0 exactly ; at lambda = 1 with sigma_bg = 1 km/s, rhobar:')
for m in (6e-3, 1.2e-2):
    Gb, nocc = rate(RHOBAR_C, 1.0, m)
    P('   m = %.0e eV: N_occ = %.1e, Gamma/H0 = %.1e' % (m, nocc, Gb * 977.8 / 67.4 * GYR_S))

# ---------------- (C) splashback / virialised edge --------------------------------------------------
P('\n=== (C) edge of the virialised (multi-stream) region: R_sp = 0.8-1.5 R200m (More, Diemer & Kravtsov 2015) ===')
P('   %-22s %7s %10s %10s %14s %16s' % ('objet', 'R200m', 'R_sp lo', 'R_sp hi', 'r_ex (v27)', 'mean dens/rho_nais'))
rex = {'Voie lactee': 180, 'Grand Nuage (isole)': 107, 'M33 (halo 2.5e11)': 121, 'M33 (halo 4.3e11)': 121,
       'naine 1e10 (halo)': 40, 'WLM': 40, 'Aquarius': 15}
for nm, M200, Mb, ab in OBJECTS:
    H = Halo(M200, Mb, ab, nm); Rm = H.R200m()
    dens = [H.Mtot(f * Rm) / (4 * np.pi / 3 * (f * Rm)**3) / RHO_NAIS for f in (0.8, 1.5)]
    P('   %-22s %7.0f %10.0f %10.0f %14s %8.2f-%.2f' % (nm, Rm, 0.8 * Rm, 1.5 * Rm, rex.get(nm, '-'), dens[1], dens[0]))
P('   MW: Leo I 254-262, Leo II 233, Phoenix 409+-23, Leo T 409 kpc')
open('/home/claude/gkr/dossier_1252/V/v2_criteria_out.txt', 'w').write('\n'.join(out) + '\n')
