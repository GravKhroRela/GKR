"""Q3/Q4/Q5: scales. What (t/J_c, J_c, a) must be to give K_u, sigma_*, Pi0 and G; the pure numbers."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
from lib1244 import *

out = []; p = out.append
meV = 1e-3 * EV
Pi = Pi0(); ELL = ell()
p(f"Pi0 = {Pi:.4g} J/m^3 ; ell = {ELL/KPC:.1f} kpc ; eps_Lambda = {EPS_L:.3g} J/m^3 ; K_u = {KU:.3g} J/m ; V_inf = {V_inf()/KMS:.2f} km/s")

p("\n== (1) the pure number K_u G/c^4 ==")
x1 = KU * G / C**4
x2 = 9 / (16 * np.pi) * LKH * (ELL * H0 / C)**2
p(f"K_u G/c^4 = {x1:.4g} ; identity (9/16pi) lambda_kh (ell H0/c)^2 = {x2:.4g} ; ell H0 = {ELL*H0/KMS:.3f} km/s")
p(f"   = alpha-type factor {9/(16*np.pi)*LKH:.3g} x (ell H/c)^2 = {(ELL*H0/C)**2:.3g}")
for k in (1.0, 0.2, 0.12):
    p(f"   with K_u = {k} K_u,v27 : {k*x1:.3g}")

p("\n== (2) kinetic stiffness K_u = (pi^2/2) n t_cm a^2, n = 1/a^3, t_cm = t/2, v = c (2 t a/hbar = c) ==")
p("   => K_u = (pi^2/4) t/a = (pi^2/8) hbar c/a^2")
a_req = np.sqrt(np.pi**2 / 8 * HBARC / KU)
t_req = HBARC / (2 * a_req)
p(f"(b) vacuum lattice that gives K_u: a = {a_req:.3g} m ; t = {t_req/EV:.3g} eV = {t_req/EV/1e9:.3g} GeV ; "
  f"exchange density n t = {t_req/a_req**3:.3g} J/m^3 = {t_req/a_req**3/EPS_L:.3g} eps_L")
p(f"    volume tuning: bulk difference of the two phases must be <= Pi0, i.e. a fraction Pi0 a^3/t = {Pi*a_req**3/t_req:.3g} of the cell energy")
p(f"    (= (pi^2/4)(a/ell)^2 = {(np.pi**2/4)*(a_req/ELL)**2:.3g})")
a_min = np.sqrt(2 * KU / (np.pi**2 * EPS_L))
p(f"    if the exchange energy density n t is not to exceed eps_L: a >= sqrt(2K_u/(pi^2 eps_L)) = {a_min:.3g} m = {a_min/PC:.3f} pc")
p("(a) the charge as the lattice (one A per cell, A carries a mass m): a = (m/rho)^(1/3)")
for mc2 in (6.0, 12.0):
    m = mc2 * meV / C**2
    for rho, lab in ((1e-21, 'galaxy 1e-21'), (1e-23, 'outskirts 1e-23'), (0.26 * rho_crit(), 'background 0.26 rho_crit')):
        a = (m / rho)**(1 / 3)
        t = HBARC / (2 * a)
        K = np.pi**2 / 4 * t / a
        pauli = (t / a**3) / (rho * (100e3)**2)
        p(f"    m c^2 = {mc2:4.1f} meV, rho = {lab:24s}: a = {a*1e6:8.1f} um, t = {t/meV:7.3f} meV, K = {K:.2e} J/m = {K/KU:.1e} K_u ; "
          f"n t / (rho (100 km/s)^2) = {pauli:.1e}")
p(f"    hbar/(m c) for 6-12 meV: {HBARC/(6*meV)*1e6:.1f} - {HBARC/(12*meV)*1e6:.1f} um")
p("    single species: l_loc = sqrt(K/(rho sigma*^2)) = pi hbar/(2 M sigma*) independent of rho:")
for mc2 in (6.0, 12.0):
    M = mc2 * meV / C**2
    p(f"      M c^2 = {mc2} meV: l_loc = {np.pi*HBAR/(2*M*SIGS)*100:.2f} cm  (v27: l_loc = pi sqrt2 (V_inf/V) r, kpc scale, ~ rho^-1/2)")

p("\n== (3) sigma_*^2 as a binding energy per unit mass: b J_c = m sigma_*^2 ==")
for mc2 in (6.0, 12.0):
    p(f"   m c^2 = {mc2} meV: b J_c = {mc2*1e-3*(SIGS/C)**2*1e9:.2f} neV  (sigma*^2/c^2 = {(SIGS/C)**2:.3e})")
p("   with J_c ~ E0 = 0.556 meV this is b ~ 1e-5: a pair at (1 - t/t_c) ~ 1e-3 of the binding threshold (see (4)).")

p("\n== (4) ell as the pair size: x/b = (ell/a)^2 ==")
CQ = (U_MIX - 4 * TC_MIX / W_WATSON) / TC_MIX**2
U = lambda t: U_MIX - CQ * t**2
for d in (1e-2, 3e-3, 1e-3):
    t = TC_MIX * (1 - d); b, s, ps = pair_size_psep(t, U(t))
    p(f"   surrogate: 1 - t/t_c = {d:.0e}: b = {b:.3e}, b/(1-t/t_c)^2 = {b/d**2:.3f}, size/sqrt(x/b) = {s/np.sqrt(t/b):.3f}")
Cb = pair_size_psep(TC_MIX * (1 - 1e-3), U(TC_MIX * (1 - 1e-3)))[0] / 1e-6
for a, lab in ((a_req, 'vacuum lattice (2b)'), (HBARC / (0.556 * meV), 'hbar c/E0 = 0.35 mm'), (25e-6, 'charge lattice 25 um'), (PC, '1 pc')):
    b = TC_MIX * (a / ELL)**2
    p(f"   a = {lab:22s}: b = x (a/ell)^2 = {b:.2e} ; 1 - t/t_c ~ sqrt(b/{Cb:.2f}) = {np.sqrt(b/Cb):.1e}")

p("\n== (5) the exchange in a potential (note p.8) and G ==")
p(f"   x = DeltaPhi/2c^2 ~ V^2/(2c^2) ~ {0.5*(2e5/C)**2:.1e} in a galaxy: relative correction {EX2/EX0:.3f} x^2 = {EX2/EX0*(0.5*(2e5/C)**2)**2:.1e}")
p("   gradient energy of the background: -GRAD tau |DPhi|^2/(4 a c^4); Newton: field term +|DPhi|^2/(8 pi G) in the energy functional.")
p("   => same sign as a vacuum polarisation (G_eff > G), opposite to a Sakharov-type positive 1/G.")
p(f"   relative size: delta eps_G = 8 pi G * GRAD tau/(4 a c^4) = {2*np.pi*GRAD:.3f} G tau/(a c^4)")
for tau_a, lab in ((KU, 'tau/a = K_u'), (KU / (np.pi**2 / 4), 'tau/a = 4K_u/pi^2')):
    p(f"     {lab:20s}: delta eps_G = {2*np.pi*GRAD*G*tau_a/C**4:.2e}  (law tolerates ~1.3e-4)")
p(f"   if the same tau/a made 1/(8 pi G) (sign reversed): K_u G/c^4 = (pi/(4*{GRAD})) t_cm/tau = {np.pi/(4*GRAD):.4f} t_cm/tau")
for x in (0.05, 0.1, 0.25):
    p(f"     loose pair t_cm = t/2, tau = t^2/J_c: t_cm/tau = 1/(2x) = {1/(2*x):.1f} -> K_u G/c^4 = {np.pi/(4*GRAD)/(2*x):.2f} (observed {x1:.2e})")
p(f"   needed t_cm/tau = {x1/(np.pi/(4*GRAD)):.2e}")

p("\n== (6) occupation energies as part of Pi0: z-dependence ==")
for z in (0, 1, 2, 5):
    Hz = H0 * np.sqrt(0.315 * (1 + z)**3 + 0.685)
    p(f"   z = {z}: Pi0(z)/Pi0(0) = {Pi0(Hz)/Pi:.2f}  (a z-independent occupation term Pi_occ would weigh Pi_occ/Pi0(z))")
E0 = 0.556 * meV
p(f"   scale J_c/a^3 with J_c = E0, a = hbar c/E0: {E0**4/HBARC**3:.3g} J/m^3 = {E0**4/HBARC**3/Pi:.0f} Pi0 (= a0^2/(96 G) = {A0**2/(96*G):.3g})")
open("v3_scales_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
