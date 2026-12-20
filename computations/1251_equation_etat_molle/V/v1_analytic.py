"""1251 / V - analytic results and order-of-magnitude numbers (Q1, Q2, Q3, Q4).

A. Wall condition with any barotropic charge (thin wall): <sigma*^2 rho>_lam = sigma*^2 rho_coex(q_b) + B
   (equivalently P_in - P_out = sigma*^2 rho_coex(q_b) + B); numbers rho_coex(q_b) for the MW at 410 / 460 kpc.
B. Weightless domain: inside a domain the charge feels only g_b - V'(q) <= g_b : enthalpy drop <= G M_b / r.
C. Mass budget: law to r1, wall at R  =>  N >= M_law(r1) + (4pi/3)(R^3 - r1^3) rho_coex(q_b) ; largest r1.
D. Power-law EOS needed to hold an envelope at rho_coex (window sigma*^2 vs transition G M_b/r1): minimal n = 1 - gamma.
E. Objects: law density at r_ex vs rho_coex(q(r_ex)) (can a wall sit at the charge edge?), G M_b/r_ex.
F. SPARC: pressure share tau_eff = c_s^2 |dln rho/dr| / g on the law, deep-MOND formula for the logotrope.
G. Cosmology: c_s at the mean charge density, Jeans length (z = 0, 1, 3), c_s > c in voids, Ferreira-Avelino criterion.
H. Chavanis logotrope in v27 units: A_Ch / PI0, Sigma_0, the a0/2piG coincidence ; Bialynicki-Birula log term.
Run: python3 -I -B v1_analytic.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
from scipy.optimize import brentq

OUT = '/home/claude/gkr/dossier_1251/V/v1_analytic_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

S2 = SIGS**2
PC2 = 1e6                                   # pc^2 per kpc^2
P('constants: PI0 = %.4g Msun(km/s)^2/kpc^3 = %.3e J/m^3 ; rho0 = rho_birth = %.1f Msun/kpc^3 = %.2f rho_crit ; rhobar = %.2f'
  % (PI0, PI0 * UNIT_P, RHO0, RHO0 / RHOCRIT0, RHOBAR))
P('          a0^2/4piG = %.4g ; PI0/(a0^2/4piG) = %.3e ; a0/2piG = %.1f Msun/pc^2' % (E_A0, PI0 / E_A0, A0 / (2 * np.pi * G) / PC2))


def law_M(r, bar):
    M, q = law_cold(np.atleast_1d(np.asarray(r, float)), bar); return M


def rho_law(r, bar):
    r = float(r); rr = np.array([r * 0.999, r * 1.001]); M = law_M(rr, bar)
    return (M[1] - M[0]) / (rr[1] - rr[0]) / (4 * np.pi * r**2)


def rho_coex_q(q):
    return (PI0 / 2 + U1(q) / FOURPIG) / S2


# ---------------- A ----------------
P('\n## A. Wall condition: rho_coex(q_b) = (PI0/2 + U1(q_b)/4piG)/sigma*^2, q_b = G N/R^2 (charge inside R), planar wall (B = 0)')
for name, N in (('MW Kravtsov N', N_MW), ('MW double N', law_M(360.0, MW)[0])):
    for R in (180., 300., 410., 460., 600.):
        qb = G * N / R**2
        rc = rho_coex_q(qb)
        P('  %-14s R = %4.0f : q_b/a0 = %.4f ; q_b^2/8piG = %.2f PI0 ; sigma*^2 rho_coex = %.2f PI0 ; rho_coex = %.2f rho0 = %.1f rho_crit ; rho_law(R) = %.2f rho0'
          % (name, R, qb / A0, qb**2 / (2 * FOURPIG) / PI0, S2 * rc / PI0, rc / RHO0, rc / RHOCRIT0, rho_law(R, MW) / RHO0))

# ---------------- B ----------------
P('\n## B. Weightless domain: max enthalpy drop G M_b / r inside a domain (units sigma*^2)')
OBJ = (('MW', 6e10, 180.0, True), ('1e11', 1e11, 254.0, False), ('3e10', 3e10, 137.0, False),
       ('M33-like', 8.6e9, 121.0, False), ('LMC-like', 3.2e9, 107.0, False), ('dwarf 1e9', 1e9, 80.0, False),
       ('dwarf 1e8', 1e8, 40.0, False))
for name, Mb, rex, mw in OBJ:
    bar, N = galaxy(Mb, rex, mw)
    P('  %-9s r_ex = %4.0f : G M_b/r_ex = %8.1f (km/s)^2 = %.2e sigma*^2 ; at 2 r_ex %.2e' % (name, rex, G * Mb / rex, G * Mb / rex / S2, G * Mb / (2 * rex) / S2))

# ---------------- C ----------------
P('\n## C. Mass budget (any EOS): law kept to r1, wall at R => M_law(r1) + (4pi/3)(R^3 - r1^3) rho_coex(q_b) <= N')
def r1_max(N, R, bar, Bfac=0.0):
    qb = G * N / R**2
    rc = rho_coex_q(qb) + Bfac * PI0 / S2
    f = lambda r1: law_M(r1, bar)[0] + 4 * np.pi / 3 * (R**3 - r1**3) * rc - N
    if f(1.0) > 0:
        return np.nan, rc
    return brentq(f, 1.0, R * 0.999), rc
for name, N, rex in (('MW Kravtsov', N_MW, 180.0), ('MW double', law_M(360.0, MW)[0], 360.0)):
    for R in (410., 460.):
        for Bf in (0.0, 0.3):
            r1, rc = r1_max(N, R, MW, Bf)
            Menv = N - (law_M(r1, MW)[0] if np.isfinite(r1) else 0)
            P('  %-12s R = %3.0f, Laplace B = %.1f PI0 : law at most to r1 = %5.1f kpc (r_ex = %.0f) ; envelope >= %.2e Msun = %.0f %% of N'
              % (name, R, Bf, r1, rex, Menv, 100 * Menv / N))

# ---------------- D ----------------
P('\n## D. Power-law EOS c_s^2 = s0^2 (rho/rho0)^(-n): envelope at rho_in held by the window sigma*^2, reached from the law')
P('   density rho_e = rho_law(r1) with an enthalpy drop <= eps sigma*^2 (eps = G M_b/(r1 sigma*^2)). We take the largest s0')
P('   allowed by the transition and ask whether P_in - P_out >= sigma*^2 rho_coex (B = 0, optimistic).')
def window_ok(n, rho_in, rho_e, eps, rc):
    # transition: s0^2 rho0^n (rho_in^-n - rho_e^-n)/n = eps S2 (n > 0) ; n = 0 isothermal handled separately
    if n == 0:
        s2 = eps * S2 / np.log(rho_e / rho_in)
        rho_out = rho_in * np.exp(-S2 / s2)
        return s2 * (rho_in - rho_out) / (S2 * rc)
    C = eps * S2 * n / (rho_in**-n - rho_e**-n)                # = s0^2 rho0^n
    # window: C (rho_out^-n - rho_in^-n)/n = S2  ->  rho_out
    rho_out = (rho_in**-n + n * S2 / C)**(-1 / n)
    if abs(n - 1) < 1e-9:
        dP = C * np.log(rho_in / rho_out)
    else:
        dP = C * (rho_in**(1 - n) - rho_out**(1 - n)) / (1 - n)
    return dP / (S2 * rc)
for name, N, R, r1 in (('MW Kravtsov, R 410, r1 120', N_MW, 410., 120.), ('MW double, R 410, r1 330', law_M(360.0, MW)[0], 410., 330.),
                       ('MW double, R 460, r1 330', law_M(360.0, MW)[0], 460., 330.)):
    qb = G * N / R**2; rc = rho_coex_q(qb); rho_e = rho_law(r1, MW); eps = G * MW.Mb / (r1 * S2)
    rmax_ = (N - law_M(r1, MW)[0]) / (4 * np.pi / 3 * (R**3 - r1**3))
    row = []
    for n in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
        best = max(window_ok(n, ri, rho_e, eps, rc) for ri in np.linspace(rc, max(rmax_, rc * 1.0001), 30))
        row.append('n=%g:%.2f' % (n, best))
    P('  %-28s rho_e = %.1f rho0, rho_max = %.2f rho0, rho_coex = %.2f rho0, eps = %.3f | (P_in-P_out)/(sig^2 rho_coex) max: %s'
      % (name, rho_e / RHO0, rmax_ / RHO0, rc / RHO0, eps, ' '.join(row)))
P('   (n = 1 - gamma ; a value >= 1 means the envelope + wall is possible for that n with the best s0)')

# ---------------- E ----------------
P('\n## E. Objects: can a wall sit at the edge of the law charge (R ~ r_ex)? need rho_law(r_ex) >= rho_coex(q(r_ex))')
for name, Mb, rex, mw in OBJ:
    bar, N = galaxy(Mb, rex, mw)
    q = G * N / rex**2
    Vf = (G * Mb * A0)**0.25
    P('  %-9s V_f = %5.1f : rho_law(r_ex) = %6.2f rho0 ; rho_coex(q) = %5.2f rho0 (q/a0 = %.4f) ; ratio %.1f ; R_coex of an unlimited law = %.0f kpc'
      % (name, Vf, rho_law(rex, bar) / RHO0, rho_coex_q(q) / RHO0, q / A0, rho_law(rex, bar) / rho_coex_q(q),
         np.sqrt(Vf**2 * (2 * S2 - Vf**2) / (FOURPIG * PI0))))

# ---------------- F ----------------
P('\n## F. SPARC: pressure share of the field on the law, tau_eff = c_s^2 |dln rho/dr| / g (SPARC: tau < 0.03)')
P('   deep-MOND logotrope (c_s^2 = A/rho): tau_eff = 2 (A / (a0^2/4piG)) (r/r_M)^2 ; A = a PI0 -> tau_eff = %.2e a (r/r_M)^2' % (2 * PI0 / E_A0))
for g, s0 in ((0.0, 30.), (0.0, 60.), (0.0, 120.), (0.0, 250.), (-1.0, 120.), (-1.0, 250.), (-3.0, 250.), (0.5, 60.)):
    eos = EOS(g, s0)
    row = []
    for name, Mb, rex, mw in OBJ:
        bar, N = galaxy(Mb, rex, mw)
        rM = np.sqrt(G * Mb / A0)
        r = np.linspace(2 * rM, 10 * rM, 400)
        te, rho = tau_eff(r, bar, eos)
        row.append('%s %.2g/%.2g' % (name.split()[0] if name != 'dwarf 1e9' and name != 'dwarf 1e8' else name.replace('dwarf ', 'd'), te[np.argmin(abs(r - 4 * rM))], te.max()))
    P('  gamma %+.1f s0 %3.0f (A = %.3f PI0 if log): tau at 4 r_M / max(2-10 r_M): %s' % (g, s0, s0**2 * RHO0 / PI0, ' ; '.join(row)))

# ---------------- G ----------------
P('\n## G. Cosmology: the same EOS on the cosmic charge (rho = rhobar (1+z)^3, rhobar = %.1f Msun/kpc^3)' % RHOBAR)
Gm = lambda z: G * RHOCRIT0 * 0.315 * (1 + z)**3            # G rho_m (km/s/kpc)^2
for g, s0 in ((0.0, 30.), (0.0, 60.), (0.0, 120.), (0.0, 250.), (-1.0, 120.), (-1.0, 250.), (-3.0, 250.), (0.5, 60.), (0.5, 250.)):
    eos = EOS(g, s0)
    row = []
    for z in (0.0, 1.0, 3.0):
        cs = np.sqrt(eos.cs2(RHOBAR * (1 + z)**3))
        lamJ = cs * np.sqrt(np.pi / Gm(z)) / 1e3 * (1 + z)          # comoving Mpc
        row.append('z=%g: c_s=%.3g km/s, lam_J=%.3g cMpc' % (z, cs, lamJ))
    cvoid = np.sqrt(eos.cs2(0.1 * RHOBAR))
    P('  gamma %+.1f s0 %3.0f : %s ; void (0.1 rhobar, z=0) c_s/c = %.2g' % (g, s0, ' | '.join(row), cvoid / C_KMS))
P('   Ferreira & Avelino criterion: growth unaffected on comoving scales > 8 h^-1 Mpc = %.1f Mpc at z = 1 ; Lyman-alpha: ~0.1 Mpc (de memoire)' % (8 / 0.674))

# ---------------- H ----------------
P('\n## H. Chavanis logotrope in v27 units')
C_SI = 2.99792458e8
rhoL_c2 = 5.5e-10                          # J/m^3 (epsilon_Lambda, CONTEXTE)
B_ch = 3.53e-3
A_ch = B_ch * rhoL_c2                      # J/m^3
A_ch_u = A_ch / UNIT_P
xi_h = 5.8458
Sig0 = xi_h * np.sqrt(A_ch_u / FOURPIG)    # Msun/kpc^2
P('  A_Ch = B eps_Lambda = %.3e J/m^3 = %.0f PI0 ; Sigma_0 = xi_h (A/4piG)^1/2 = %.0f Msun/pc^2 (Chavanis: 133 ; Donato et al.: 140 +80/-30)'
  % (A_ch, A_ch_u / PI0, Sig0 / PC2))
epsL_v27 = 36 * E_A0                        # v27: eps_Lambda = B^2/4piG, B = 6 a0
P('  v27: eps_Lambda = 36 a0^2/4piG = %.3e J/m^3 ; with A = B eps_Lambda(v27): Sigma_0 = 3 xi_h sqrt(B) a0/2piG = %.3f a0/2piG = %.0f Msun/pc^2'
  % (epsL_v27 * UNIT_P, 3 * xi_h * np.sqrt(B_ch), 3 * xi_h * np.sqrt(B_ch) * A0 / (2 * np.pi * G) / PC2))
P('  same logotrope inside a v27 galaxy: tau_eff = 2 (A/(a0^2/4piG)) (r/r_M)^2 = %.3f (r/r_M)^2 -> tau = 0.03 at r = %.2f r_M'
  % (2 * A_ch_u / E_A0, np.sqrt(0.03 / (2 * A_ch_u / E_A0))))
P('  Ferreira & Avelino bound B < 6e-7 -> A < %.2f PI0 (if the logotrope is the cosmic fluid)' % (6e-7 * rhoL_c2 / UNIT_P / PI0))
P('  Bialynicki-Birula/Mycielski term -b ln(|psi|^2 a^3) |psi|^2 per particle -> P = -+ (b/m) rho : isothermal (gamma = 1), not gamma < 1')
open(OUT, 'w').write('\n'.join(out) + '\n')
