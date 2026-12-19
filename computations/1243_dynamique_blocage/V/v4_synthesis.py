"""Q4 - can one mechanism give sigma_*, Pi0 and K_u together?  Numbers for the synthesis table.
For each mechanism: penalty-like energy it produces (vs Pi0), stiffness at the wall and at the pole (vs K_u),
z-scaling, Hardy threshold V_inf, Large-Cloud bound (K at the pole >= 0.12 K_u,v27, dossier 1240)."""
import numpy as np
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1243/V")
from lib1243 import *

out = []
p = out.append
q_wall = 0.046 * A0          # charge field at the MW wall region (180 kpc, v27)
q_dw = 0.13 * A0             # typical dwarf (0.10-0.16 a0, dossier 1233)

p("== stiffness of each mechanism, K_eff in the v27 normalisation (K/2)(grad u)^2 ==")
# (a) clock smoothing (v2): K_lambda = 0.92 Pi0 ell_Psi^2 ; K_eff = 2 pi^2 lam(1-lam) K_lambda
Ka = lambda lam: 2 * np.pi**2 * lam * (1 - lam) * 0.92 * Pi0() * ELL_PSI**2
# (b) cohesion on X = lambda P_c : K_eff = pi kappa lam^2 (1-lam) q^2 / (4 G)
Kb = lambda lam, q: np.pi * KAPPA * lam**2 * (1 - lam) * q**2 / (4 * G)
# (d2) phonon: K_eff = - pi lam(1-lam) sigma*^4 / (4 G V'')
Kd = lambda lam, q: -np.pi * lam * (1 - lam) * SIGS**4 / (4 * G * Vpp_reduced(q / A0))
for name, f in [("(a) clock (smoothing ell_Psi)", lambda lam: Ka(lam)),
                ("(b) cohesion, MW wall q=0.046 a0", lambda lam: Kb(lam, q_wall)),
                ("(b) cohesion, dwarf q=0.13 a0", lambda lam: Kb(lam, q_dw)),
                ("(d2) phonon, MW wall", lambda lam: Kd(lam, q_wall)),
                ("(d2) phonon, dwarf", lambda lam: Kd(lam, q_dw))]:
    vals = [f(l) / KU for l in (1e-3, 0.5, 1 - 1e-3)]
    p(f"   {name:36s} K/K_u at lambda = 1e-3, 1/2, 1-1e-3 : {vals[0]:+.2e}  {vals[1]:+.2e}  {vals[2]:+.2e}")

p("\n== the BCS template K = E_cond xi^2, xi = v/Delta, applied to each sector ==")
rows = []
# clock
Ec, v, D = Pi0(), C, H0 * 3 / np.sqrt(2)   # P lkh = Pi0 (c/H)^2 * 2/9 ; xi = c/(3H/sqrt2)
rows.append(("clock: E=Pi0, v=c, Delta=(3/sqrt2)H", Ec, v, D))
# phonon at the birth density, V''=1
rhob = f_birth() * rho_crit()
rows.append(("charge: E=sigma*^2 rho_b, v=sigma*, Delta=omega_J(rho_b)", SIGS**2 * rhob, SIGS, np.sqrt(4 * np.pi * G * rhob)))
# rotors (1173 reading): E = (3 pi^2/4) eps_L, v = c, Delta = c/sqrt(kappa)
rows.append(("rotors: E=(3pi^2/4)eps_L, v=c, Delta=c/sqrt(kappa)", 0.75 * np.pi**2 * EPS_L, C, C / np.sqrt(KAPPA)))
for name, Ec, v, D in rows:
    xi = v / D
    K = Ec * xi**2
    p(f"   {name:58s} xi = {xi/KPC:10.3g} kpc ; K = {K/KU:9.3g} K_u ; E/Pi0 = {Ec/Pi0():9.3g} ; xi*H0/sigma* = {xi*H0/SIGS:.3g}")
p("   v27 target: K = K_u, E = Pi0, xi = ell = 349 kpc, ell*H0/sigma* = 0.0948")

p("\n== Hardy threshold and Large-Cloud bound with the stiffness at the pole ==")
for name, K0 in [("v27 (posited K_u)", KU), ("(a) clock", Ka(1e-6)), ("(b) cohesion", Kb(1e-6, q_dw)),
                 ("(d2) phonon", Kd(1e-6, q_dw))]:
    k = K0 / KU
    tag = "16.6 km/s" if name.startswith("v27") else "-> 0 (K vanishes like lambda ~ u^2 at the pole: no barrier)"
    p(f"   {name:20s}: K(lambda=1e-6)/K_u = {k:+.2e} ; V_inf {tag} ; Large-Cloud bound k >= 0.12: {'OK' if k >= 0.12 else 'FAILS'}")

p("\n== exchange of an activity qubit (posited, 1233-1235): J/d = 4 K_u/pi^2 ==")
Jd = 4 * KU / np.pi**2
for dname, d in [("sqrt(kappa)", np.sqrt(KAPPA)), ("1 pc", PC), ("Planck sqrt(pi) l_P", np.sqrt(np.pi) * 1.616e-35)]:
    p(f"   pitch {dname:20s}: J/d^3 = {Jd/d**2:.3g} J/m^3 = {Jd/d**2/EPS_L:.3g} eps_L = {Jd/d**2/Pi0():.3g} Pi0 ; "
      f"bias per site Pi0 d^3 / J = {Pi0()*d**2/Jd:.2e} ; (ell/d)^2 = {(ell_wall()/d)**2:.2e}")
p("   -> a wall of width ell needs an exchange (ell/d)^2 larger than the on-site bias, and an exactly isotropic one")

p("\n== z-scaling of each candidate stiffness (Pi0 ~ H^2 in the v27) ==")
p("   clock P lkh: const ; cohesion kappa q^2: const at fixed q ; phonon sigma*^4/(G V''): const ; kappa eps_L: const")
p("   -> every z-independent microscopic stiffness gives ell ~ 1/H: the z-law of the v27 does not single out a mechanism")

open("/home/claude/gkr/dossier_1243/V/v4_synthesis_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
