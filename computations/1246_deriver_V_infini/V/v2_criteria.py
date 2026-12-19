"""Q2 - Candidate stability criteria for a nascent polarised domain, written WITHOUT K_u.
For each: the threshold velocity it gives in terms of (G, a0, H, sigma*, lambda_kh, c, kappa), its value, its z-scaling.
(a) Jeans of the charge at rho_birth ; (b) deep-law radius against birth radius ; (c) time (penalty ~ H^2(z)) ;
(d) other criteria suggested by the structure (no clumping under walls, cohesion core, uniform-bubble nucleation,
    field-cost (bascule), ratio V_inf/sigma*)."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1246/V")
from lib1246 import *

out = []
p = out.append
wJ = omega_J()
rb = rho_birth()
p("== constants (z = 0) ==")
p(f"rho_birth = Pi0/sigma*^2 = {rb:.3e} kg/m^3 = {rb/(MSUN/KPC**3):.0f} Msun/kpc^3 = {f_birth():.3f} rho_crit")
p(f"omega_J = sqrt(4 pi G rho_birth) = {wJ:.4e} s^-1 = {wJ/H0:.4f} H0 ; 1/omega_J = {1/wJ/GYR:.2f} Gyr")

rows = []
def row(tag, formula, v, zscal, note):
    rows.append((tag, formula, v, zscal, note))

# ---------------------------------------------------------------- (a) Jeans at rho_birth
p("\n== (a) Jeans of the charge at the birth density ==")
p("A Jeans criterion compares a speed with omega_J x length. Without K_u the action offers these speeds/lengths:")
cs_coh = np.sqrt(4 * np.pi * G * KAPPA * rb)       # cohesion sound speed c_s^2 = 4 pi G kappa rho
p(f"  cohesion sound speed at rho_birth: c_s = sqrt(4 pi G kappa rho_birth) = sqrt(kappa) omega_J = {kms(cs_coh):.4f} km/s")
lamJ_coh = cs_coh * np.sqrt(np.pi / (G * rb))
p(f"  Jeans length of the cohesion: c_s sqrt(pi/G rho) = 2 pi sqrt(kappa) = {lamJ_coh/KPC:.3f} kpc (independent of rho: c_s^2 ~ rho)")
for mev in [6e-3, 1.2e-2]:
    m = mev * EV / C**2
    kq = (16 * np.pi * G * rb * m**2 / HBAR**2)**0.25
    vq = HBAR * kq / m
    p(f"  quantum Jeans scale for mc^2 = {mev:.1e} eV: 2pi/k_J = {2*np.pi/kq/1.496e11:.2f} AU ; speed hbar k_J/m = {vq:.2e} m/s")
lamJ_sig = SIGS * np.sqrt(np.pi / (G * rb))
p(f"  Jeans length of a sigma*-fluid at rho_birth: 2 pi sigma*/omega_J = {lamJ_sig/KPC:.0f} kpc (no speed comes out: sigma* goes in)")
p(f"  a0/omega_J = {kms(A0/wJ):.1f} km/s  (acceleration / rate)")
p("  omega_J x c/H0 exceeds c: not a physical speed, excluded")
row("a1", "sqrt(kappa) omega_J (son de cohesion a rho_nais)", cs_coh, "H(z)", "c_s de la charge")
row("a2", "a0/omega_J", A0 / wJ, "1/H(z)", "")
row("a3", "sigma* (Jeans d'un fluide a sigma*)", SIGS, "const", "entre en donnee")
row("a4", "hbar k_J/m (Jeans quantique, m = 1e-2 eV)", HBAR * (16*np.pi*G*rb*(1e-2*EV/C**2)**2/HBAR**2)**0.25/(1e-2*EV/C**2), "H(z)^1/2", "")
row("a5", "omega_J ell_Psi", wJ * ELL_PSI, "H(z)", "regulateur")

# ---------------------------------------------------------------- (b) deep-law radius vs birth radius
p("\n== (b) deep-law radius r_M = sqrt(G M_b/a0) = V^2/a0 against the birth radius r_birth = V/omega_J ==")
p("isothermal law halo: rho(r) = V^2/(4 pi G r^2)  =>  rho(r_M) = a0^2/(4 pi G V^2) ;  rho(r_M) > rho_birth  <=>  V < a0/omega_J")
p(f"  r_birth/r_M = a0/(omega_J V) ; = 1 at V = a0/omega_J = {kms(A0/wJ):.0f} km/s (z = 0)")
for z in [0, 1, 3, 10]:
    p(f"  z = {z:2d}: a0/omega_J(z) = {kms(A0/omega_J(Hz(z))):8.0f} km/s")
p("  -> an UPPER bound, satisfied by every galaxy: all domains reach the deep-law radius at birth. No lower threshold [D].")
p(f"  (the charge field at r_M is q = V^2/r_M = a0: inside r_M the halo is in strong field, area law; still no V scale)")
row("b1", "a0/omega_J (borne SUPERIEURE)", A0 / wJ, "1/H(z)", "toujours satisfaite")

# ---------------------------------------------------------------- (c) time
p("\n== (c) time: formation before the penalty ~ H^2(z) closes ==")
p(f"  birth density = {f_birth():.2f} rho_crit(z) at every z (autosimilar) ; mean density inside R200 = 200 rho_crit(z_f)")
p(f"  ratio 200/f_n = {200/f_birth():.1f} at any formation redshift: every collapsed halo exceeds the birth density when it forms")
p(f"  r_birth = (2 sigma*/(3 sqrt(lkh) c)) V/H = V/omega_J ; V200 = 10 H R200, so r_birth/R200 = 10/sqrt(3 f_n/2) = {10/(wJ/H0):.2f} (V = V200)")
p(f"  EdS turnaround density = (3 pi/4)^2 rho_m = {(3*np.pi/4)**2:.2f} rho_m ; rho_birth/rho_turnaround (high z, rho_m ~ rho_crit) = {f_birth()/(3*np.pi/4)**2:.2f}")
p("  -> domains are born around turnaround, whatever V; the penalty never 'closes' on a bound object (it decreases with H).")
p("     No velocity threshold comes from time [D]; the coincidence f_n ~ turnaround is [I].")

# ---------------------------------------------------------------- (d) other criteria
p("\n== (d1) no clumping under walls (phonon of the charge, v27 'Un seul nombre pour deux phenomenes') ==")
p("v27: clumps form when lambda(1-lambda) sigma*^2/(2 V_inf^2 V'') > 1. Demanding NO clumping at lambda = 1/2:")
p("     V_inf >= sigma*/sqrt(8 V'')   (a genuine stability criterion of the action, with its coefficient)")
for qa in [0.01, 0.046, 0.13, 0.3, 0.6]:
    vpp = Vpp(qa)
    p(f"  q = {qa:5.3f} a0 : V'' = {vpp:.4f} -> V_inf >= {kms(SIGS/np.sqrt(8*vpp)):8.1f} km/s")
p("  V'' -> 0 as q -> 0 (V = O(q^3) at criticality): no finite K_u removes clumping in weak field.")
p("  At the MW wall (q = 0.046 a0) it asks V_inf >~ 280 km/s: every galaxy would be non-polarisable. Excluded by the law itself [D, N].")
row("d1", "sigma*/sqrt(8 V''), V'' a la paroi VL", SIGS / np.sqrt(8 * Vpp(0.046)), "const", "exclu (aucune galaxie polarisee)")

p("\n== (d2) cohesion core: deep-law radius inside one cohesion length ==")
vk = (A0**2 * KAPPA)**0.25
p(f"  r_M = V^2/a0 < sqrt(kappa)  <=>  V < (a0^2 kappa)^(1/4) = {kms(vk):.2f} km/s ; half of it: {kms(vk/2):.2f} km/s")
p("  dimensional, not a term of the action with a coefficient; and the cohesion term is ~ lambda^3 at the pole (1233):")
p("  it adds nothing to the Hardy barrier. Status [I]; with kappa in 0.05-0.3 kpc^2 the speed spans a factor 1.6.")
for kk in [0.05, 0.1, 0.3]:
    p(f"    kappa = {kk} kpc^2 : (a0^2 kappa)^1/4 = {kms((A0**2*kk*KPC**2)**0.25):.1f} km/s")
row("d2", "(a0^2 kappa)^(1/4) [dimensionnel]", vk, "const", "kappa [A]")

p("\n== (d3) uniform bubble (no halo profile): smallest unstable region ==")
p("  in a uniform medium at rho > rho_birth the pole is unstable for k^2 < (pi^2/2)(sigma*^2 rho - Pi0)/K_u ;")
p("  a halo whose birth region r_birth = V/omega_J exceeds ~ ell polarises: V > ell omega_J = sigma*/sqrt(N) = pi sqrt2 V_inf")
p(f"  = {kms(np.pi*np.sqrt(2)*V_inf(KU_V27)):.1f} km/s : contains K_u (rewriting), and the isothermal Hardy bound is sharper [D].")

p("\n== (d4) field cost of the charge: R = cost/gain ~ V^2/sigma*^2 (pole) ==")
p("  gain sigma*^2 rho against cost q^2/4piG = rho V^2 in an isothermal halo: the pole stays unstable for V < sigma*")
p("  -> gives an UPPER threshold ~ sigma* (the galaxies/groups bascule), no lower one [D].")

p("\n== (d5) autosimilarity ==")
p("  Every speed built with omega_J(z), H(z) scales as H(z)^n; the v27 V_inf is z-independent (K_u, sigma* const).")
p("  A z-independent V_inf without K_u must be built from (G, a0, sigma*, c, lambda_kh, kappa) only.")
p(f"  c sqrt(lambda_kh) = {kms(C*np.sqrt(LKH)):.1f} km/s ; /(10 pi) = {kms(C*np.sqrt(LKH)/(10*np.pi)):.2f} km/s  (factor 10 pi: no origin, [I])")
p(f"  sqrt(27 kappa/2) a0/sigma* (1233) = {kms(np.sqrt(13.5*KAPPA)*A0/SIGS):.2f} km/s  ([I], 1233)")
p(f"  (a0/omega_J)/1000 = {kms(A0/wJ)/1000:.3f} km/s : decimal accident (1000 is not a number of the theory), and z-dependent")
row("d5a", "c sqrt(lambda_kh)/(10 pi)", C * np.sqrt(LKH) / (10 * np.pi), "const", "facteur 10 pi pose")
row("d5b", "sqrt(27 kappa/2) a0/sigma* (1233)", np.sqrt(13.5 * KAPPA) * A0 / SIGS, "const", "coincidence 1233")

p("\n== (d6) ratio V_inf/sigma* = 1/(pi sqrt(2N)) ==")
p("  N = sigma*^4/(4 pi G K_u) IS K_u in units of sigma*^4/G. No term of the action fixes N; the only places it")
p("  appears (dwarf sorting, phonon coupling) both contain K_u. Choosing N is choosing K_u [D].")

p("\n== (e) baryonic thresholds (outside the action, for the record) ==")
mp, kB = 1.67262192e-27, 1.380649e-23
for mu in [0.59, 1.22]:
    v = np.sqrt(2 * kB * 1e4 / (mu * mp))
    p(f"  atomic-cooling threshold T_vir = mu m_p V_c^2/(2 k_B) = 1e4 K, mu = {mu}: V_c = {kms(v):.0f} km/s (rounded)")
    row(f"e{mu}", f"refroidissement atomique T_vir = 1e4 K, mu = {mu}", v, "const", "hors action (baryons)")

p("\n== summary table (speed, ratio to 16.5 km/s and to the LMC floor 5.76 km/s) ==")
p(f"{'tag':6s} {'speed (km/s)':>14s} {'/16.5':>9s} {'/5.76':>9s}  z-scaling  formula ; note")
for tag, f, v, zs, note in rows:
    vs = f"{kms(v):14.2g}" if tag.startswith("e") else f"{kms(v):14.4g}"   # baryonic rows rounded on purpose
    p(f"{tag:6s} {vs} {v/V_TARGET:9.2g} {v/V_LMC_MIN:9.3g}  {zs:9s}  {f} ; {note}")

open("/home/claude/gkr/dossier_1246/V/v2_criteria_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
