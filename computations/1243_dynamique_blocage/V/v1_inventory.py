"""Q1 + Q3 (exact part): the selection-sector constants of the v27, their z-dependence,
and the exact identities behind ell = sqrt(K_u/Pi0) and ell*H/sigma_*."""
import numpy as np
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1243/V")
from lib1243 import *

out = []
p = out.append

p("== Q1: constants (z = 0, H0 = 67.4 km/s/Mpc, alpha = 3e-6) ==")
p(f"P = c^4/8piG = {P_PL:.4g} N ; lambda_kh = {LKH:.6g}")
p(f"Pi0 = (P/2) lkh 9H0^2/c^2 = {Pi0():.4g} J/m^3   (v27: 3.45e-15)")
p(f"Pi0 = (3/2) lkh c^2 rho_crit check: {1.5*LKH*C**2*rho_crit():.4g}")
p(f"rho_birth/rho_crit = 3 lkh c^2/(2 sigma*^2) = {f_birth():.3f}   (v27: ~6.6)")
for K in (KU, KU_165):
    p(f"K_u = {K:.3g} J/m : V_inf = {V_inf(K)/KMS:.2f} km/s ; ell = {ell_wall(K)/KPC:.1f} kpc ; "
      f"N = sigma*^4/(4piG K_u) = {N_sort(K):.2f}")

p("\n== Q3: ell*H0/sigma_* (exact) ==")
for K in (KU, KU_165):
    ell = ell_wall(K)
    r = ell * H0 / SIGS
    p(f"K_u = {K:.3g}: ell*H0 = {ell*H0/KMS:.2f} km/s ; ell*H0/sigma* = {r:.4f} ; sigma*/(ell*H0) = {1/r:.2f}")
    # identities
    fn = f_birth()
    id1 = 2 * np.pi * V_inf(K) / np.sqrt(3 * fn)
    id2 = np.sqrt(1.5 * fn) * np.sqrt(N_sort(K))
    p(f"   identity ell*H = 2 pi V_inf / sqrt(3 f_birth) = {id1/KMS:.2f} km/s ; "
      f"sigma*/(ell H) = sqrt(3 f_birth/2) * sqrt(N) = {np.sqrt(1.5*fn):.3f} x {np.sqrt(N_sort(K)):.3f} = {id2:.2f}")
    p(f"   ell/(V_inf/H0) = {ell*H0/V_inf(K):.3f} (= 2 pi/sqrt(3 f_birth))")
p(f"sigma*/(10 H0) = {SIGS/(10*H0)/KPC:.0f} kpc")
p(f"Jeans rate at the birth density: omega_J = sqrt(4 pi G rho_birth) = sqrt(3 f_birth/2) H = {np.sqrt(1.5*f_birth()):.3f} H")
p(f"Jeans length of a sigma*-fluid at rho_birth: sigma*/omega_J = {SIGS/(np.sqrt(1.5*f_birth())*H0)/KPC:.0f} kpc"
  f" = sqrt(N) ell = {np.sqrt(N_sort())*ell_wall()/KPC:.0f} kpc")

p("\n== z-dependence (v27: Pi0 ~ H^2, K_u const, so ell ~ 1/H, V_inf const) ==")
p(" z     H/H0    Pi0 (J/m^3)   ell (kpc)   ell*H (km/s)   sigma*/(ell H)  rho_birth/rho_crit")
for z in (0, 0.5, 1, 2, 5, 10):
    H = Hz(z)
    ell = ell_wall(KU, H)
    p(f"{z:4.1f}  {H/H0:6.3f}  {Pi0(H):.3e}   {ell/KPC:8.1f}   {ell*H/KMS:8.2f}      {SIGS/(ell*H):6.2f}        {f_birth():.3f}")

p("\n== K_u is only bounded (dossier 1240): k = K_u/K_u,v27 ==")
p(" k      V_inf(km/s)  ell(kpc)  N=sig^4/4piGK  sigma*/(ell H0)")
for k in (0.07, 0.12, 0.20, 0.42, 1.0):
    K = k * KU
    p(f"{k:5.2f}   {V_inf(K)/KMS:7.2f}    {ell_wall(K)/KPC:7.1f}   {N_sort(K):8.1f}       {SIGS/(ell_wall(K)*H0):6.1f}")

p("\n== Natural stiffness scales of each sector, against K_u ==")
p(f"clock: P*lambda_kh = {P_PL*LKH:.3g} N = {P_PL*LKH/KU:.3g} K_u ; ell_clock = sqrt(P lkh/Pi0) = {np.sqrt(P_PL*LKH/Pi0())/MPC:.0f} Mpc"
  f" = (sqrt2/3) c/H0 = {np.sqrt(2)/3*C/H0/MPC:.0f} Mpc")
p(f"rotors: kappa*eps_L = {KAPPA*EPS_L:.3g} N = {KAPPA*EPS_L/KU:.3f} K_u ; (3 pi^2/4) kappa eps_L = {0.75*np.pi**2*KAPPA*EPS_L/KU:.3f} K_u")
p(f"charge latent heat: sigma*^4/(4 pi G) = {SIGS**4/(4*np.pi*G):.3g} N = {N_sort():.2f} K_u")
p(f"sqrt(K_u/eps_L) = {np.sqrt(KU/EPS_L)/KPC:.3f} kpc ; sqrt(kappa) = {np.sqrt(KAPPA)/KPC:.3f} kpc ; Pi0/eps_L = {Pi0()/EPS_L:.3g}")

p("\n== sigma_* against c sqrt(alpha) (look-elsewhere check) ==")
p(f"c sqrt(lambda_kh) = {C*np.sqrt(LKH)/KMS:.1f} km/s ; /sigma* = {C*np.sqrt(LKH)/SIGS:.3f} ; c sqrt(alpha)/2 = {C*np.sqrt(ALPHA)/2/KMS:.1f} km/s")
for a in (3e-6, 4e-6, 5e-6):
    p(f"   alpha = {a:.0e}: c sqrt(alpha)/2 = {C*np.sqrt(a)/2/KMS:.0f} km/s ; rho_birth/rho_crit = {f_birth(lkh=a/(1-2*a)):.2f}")
p("   (the lower end of the alpha window is computed from sigma_* (non-percolation: Pi0/(sigma*^2 rho) >= const),")
p("    so c sqrt(alpha_min) / sigma_* is fixed by construction: not a derivation of sigma_*)")

p("\n== BCS bookkeeping: K = N(0) hbar^2 v^2 / 2, Pi0 = N(0) Delta^2 / 2, ell = hbar v / Delta ==")
EVJ = 1.602176634e-19
for vname, v in (("sigma*", SIGS), ("c", C)):
    N0 = 2 * KU / (HBAR * v)**2
    D = HBAR * v / ell_wall()
    p(f"   v = {vname}: Delta = hbar v/ell = {D/EVJ:.3g} eV = hbar x {D/HBAR/H0:.4g} H0 ; N(0) = 2K_u/(hbar v)^2 = {N0:.3g} J^-1 m^-3 ;"
      f" states within the gap N(0) Delta = {N0*D:.3g} m^-3")
m_kg = 1e-2 * EVJ / C**2
for rho in (0.262 * rho_crit(), 1e-22):
    p(f"   compare: charge quanta of 10 meV at rho = {rho:.2g} kg/m^3: n = {rho/m_kg:.3g} m^-3")
p("   (two unknowns N(0), v for one ratio: the BCS reading does not fix K_u without the band of the carriers)")

open("/home/claude/gkr/dossier_1243/V/v1_inventory_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
