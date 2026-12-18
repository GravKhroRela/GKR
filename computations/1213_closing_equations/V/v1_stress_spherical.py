"""V-1213 / Q3: Stage-II stress of the supported charge in spherical symmetry (numerical check).

Units: 4 pi G = 1, a0 = 1.  Static, lambda = 1, P_vac = 0, kappa = 0, n_vac = 0.
Charge polarisation P_c = -grad(phi_c), Lap phi_c = rho - rhobar  =>  |P_c| = p = q (charge's own field).
Stage-II energy density U(p) = calU1(p);  support per unit mass f_s = grad(Lambda_rhobar), Lambda' = U'(p).

Claims checked (radial component of the divergence, (div T)_r = T_rr' + 2 (T_rr - T_thth)/r):
 (A) tau_ij = U' P_i P_j/|P| - delta_ij (p U' - U)  satisfies  div tau = (rho - rhobar) grad Lambda.
 (B) The tensor written in the article (polarisation part only, multiplier/metric term omitted),
     A_ij = U' X_i X_j/|X| - delta_ij U, does NOT satisfy div A = -(rho - rhobar) grad Lambda.
 (C) Full metric variation (incl. Lambda_rhobar [rho - rhobar - Lap_h phi_c] whose Lap_h depends on h_ij):
     T^II_ij = -tau_ij + delta_ij Lambda (rho - rhobar); adding the on-shell condensate part -Lambda rho delta_ij
     gives div(T^II + T^Psi_static) = -rho grad Lambda = -rho f_s    (Newton's third law for the support).
 (D) Equilibrium: f_s = Lambda' equals the total field g = g_b + q (charge at rest).
 (E) Normal stress at the wall: tau_rr = calU1(q); after removing the Newtonian part (cancelled by the charge's
     own gravitational stress), tau^V_rr = calV(q)  (same quantity as the article's 'soutien au plus V(q_b)/4piG').
"""
import numpy as np
from scipy.optimize import brentq

def U1(p):           # calU1 closed form, a0 = 1
    s = np.sqrt(1.0 - p)
    return p**2 * (4*(2+s)/(3*(1+s)**2) - 0.5)

def dU1(p):          # calU1' = p + calV'(p), calV'(p) = 2p(1/s - 1)
    s = np.sqrt(1.0 - p)
    return p + 2*p*(1/s - 1)

def calV(p):
    return U1(p) - p**2/2

# check dU1 against finite difference
pp = np.linspace(0.05, 0.9, 7)
h = 1e-6
fd = (U1(pp+h) - U1(pp-h))/(2*h)
print("max |dU1 - FD| =", np.max(np.abs(fd - dU1(pp))))

# baryons: Hernquist, G = 1/(4 pi), M = 30, a = 1  (gives q from ~0.6 a0 at centre-ish to deep MOND outside)
G = 1/(4*np.pi); M = 30.0; a = 1.0
def gb(r): return G*M/(r+a)**2
def q_of_gb(g):      # solve calV'(q) = g_b  via q = t(2-t), g_b = 2 t^2 (2-t)/(1-t)
    f = lambda t: 2*t**2*(2-t)/(1-t) - g
    t = brentq(f, 0.0, 1-1e-15)
    return t*(2-t)

r = np.linspace(0.2, 40, 40001)
q = np.array([q_of_gb(g) for g in gb(r)])
p = q                                   # 4 pi G = 1
dr = r[1]-r[0]
grad = lambda f: np.gradient(f, dr, edge_order=2)

rho_minus = grad(r**2*p)/r**2           # rho - rhobar = (1/r^2)(r^2 p)'
Lp = dU1(p)                             # Lambda'
sl = slice(50, -50)

# (D)
print("(D) max |Lambda' - (g_b+q)| / g =", np.max(np.abs(Lp - (gb(r)+q))/(gb(r)+q)))

# (A)
trr = U1(p); tth = -(p*dU1(p) - U1(p))
divt = grad(trr) + 2*(trr - tth)/r
target = rho_minus*Lp
print("(A) max rel |div tau - (rho-rhobar) Lambda'| =", np.max(np.abs(divt-target)[sl])/np.max(np.abs(target)))

# (B) article's written tensor (no multiplier/metric term)
Arr = dU1(p)*p - U1(p); Ath = -U1(p)
divA = grad(Arr) + 2*(Arr - Ath)/r
print("(B) article tensor: max rel |div A + (rho-rhobar) Lambda'| =",
      np.max(np.abs(divA + target)[sl])/np.max(np.abs(target)),
      " ; ratio div A / [(rho-rhobar) Lambda'] at r = 1, 5, 20:",
      [float(np.interp(x, r, divA/target)) for x in (1, 5, 20)])

# (C) full tensor
Lam = -np.cumsum(Lp[::-1])[::-1]*dr     # Lambda with Lambda(r_max) ~ 0 (constant irrelevant)
rho_bar = 1e-4                          # any constant
rho = rho_minus + rho_bar
Trr = -trr + Lam*rho_minus; Tth = -tth + Lam*rho_minus
Trr_tot = Trr - Lam*rho; Tth_tot = Tth - Lam*rho     # + on-shell condensate part  -Lambda rho delta_ij
divT = grad(Trr_tot) + 2*(Trr_tot - Tth_tot)/r
print("(C) max rel |div(T^II+T^Psi) + rho Lambda'| =",
      np.max(np.abs(divT + rho*Lp)[sl])/np.max(np.abs(rho*Lp)))
# missing piece in the article = T_full^II - A  (anisotropic part)
miss_aniso = (Trr - Tth) - (Arr - Ath)
print("    anisotropic part: full T^II (rr-thth) / article A (rr-thth) at r = 1,5,20:",
      [float(np.interp(x, r, (Trr-Tth)/(Arr-Ath))) for x in (1, 5, 20)], " (= -1 : sign flipped)")

# (E) normal stress
print("(E) tau_rr - calU1(q) max:", np.max(np.abs(trr - U1(q))),
      " ; calV(1) =", calV(1-1e-14), "(5/3) ; calU1(1) =", U1(1-1e-14), "(13/6)")
# transverse stress at equilibrium: p U' - U finite because q calV'(q) = q g_b
print("    max transverse stress |tau_thth| =", np.max(np.abs(tth)),
      " ; check q*calV'(q) = q*g_b :", np.max(np.abs(q*2*q*(1/np.sqrt(1-q)-1) - q*gb(r))))

# net support force on the whole charge in spherical symmetry: zero by symmetry; radial 'pressure' at radius R
for R in (5, 20, 40-1e-9):
    i = np.searchsorted(r, R)-1
    print(f"    normal Stage-II stress through sphere r={r[i]:.1f}: tau^V_rr = calV(q) = {calV(q[i]):.3e}"
          f"  (vs q^2/2 = {q[i]**2/2:.3e})")
