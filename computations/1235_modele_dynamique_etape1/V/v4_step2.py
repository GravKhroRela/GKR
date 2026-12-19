"""Q4/Q5 - checks for the recommended step-2 form.
(i) characteristic speeds of the coupled (u, X) system at a wall: inertia on P alone (J_b |dP/dt|^2) versus
    the covariant cohesion -(kappa/2) 4 pi G lambda g^{mu nu} dX.dX with X = P + lambda(u) P_c ;
(ii) the covariant cohesion couples the rotors to the charge current (dP_c/dt = j_L): extra charge inertia c_s^2/c^2."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1235/V")
import numpy as np
from lib1235 import *

out = []
p = out.append

p("== (i) principal symbol, 1D, fields (u, P), background P_c, a = lambda'(u) P_c ==")
p("spatial matrix  M_x = [[K_u + k lam a^2, k lam a], [k lam a, k lam]]   (k = 4 pi G kappa)")
p("non-covariant inertia M_t = diag(K_u, k lam J_b/kappa)/c^2 ; covariant M_t = M_x/c^2")
rng = np.random.default_rng(7)
for eps in [1.44e-6, 1e-4, 1e-2, 0.3]:
    Ku, klam = 1.0, 1.0
    a = np.sqrt(eps * Ku / klam)
    Mx = np.array([[Ku + klam * a**2, klam * a], [klam * a, klam]])
    for Jb in [1.0, 2.0, 100.0]:
        Mt = np.diag([Ku, klam * Jb])
        s2 = np.linalg.eigvals(np.linalg.solve(Mt, Mx)).real.max()
        p(f"eps = k lam a^2/K_u = {eps:8.2g}, J_b = {Jb:g} kappa : v_max/c = {np.sqrt(s2):.7f}"
          f"   (analytic J_b=kappa: {np.sqrt(1+eps/2+np.sqrt(eps+eps**2/4)):.7f})")
    s2c = np.linalg.eigvals(np.linalg.solve(Mx, Mx)).real.max()
    p(f"                covariant cohesion: v_max/c = {np.sqrt(s2c):.7f}")
p("-> v27 1.0006 corresponds to eps ~ 1.4e-6 (v-1 ~ sqrt(eps)/2) ; for any J_b the max speed exceeds c (-> c sqrt(1+eps) as J_b grows) unless the inertia is carried by dX/dt itself ; the covariant form gives c exactly [D, N]")

p("\n== (ii) covariant cohesion and the charge current ==")
p("Gauss: div P_c = -(rho - rho_bar) and continuity => dP_c/dt = j_L (longitudinal momentum density)")
p("temporal part (4piG kappa lam/2c^2)|dP_v/dt + lam j_L + P_c lam' du/dt|^2 -> charge inertia rho(1 + 4 pi G kappa lam^3 rho / c^2)")
for name, r in [("MW r_ex", RHO_REX_MW), ("1e-22", 1e-22), ("dwarf centre", 1e8 * MSUN_KPC3)]:
    cs2 = 4 * np.pi * G * KAPPA * r
    p(f"rho = {r:.3g} ({name}): c_s = {np.sqrt(cs2):.3g} m/s ; extra inertia c_s^2/c^2 = {cs2/C**2:.3g}")
p("-> the coupling to the charge current (requirement (c) of v27) appears by itself, with weight c_s^2/c^2 ~ 1e-12..1e-8 [D form, Ca numbers]")

open('v4_step2_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
