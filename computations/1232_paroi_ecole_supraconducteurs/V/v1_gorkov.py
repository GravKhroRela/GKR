"""1232 Q1 - Gor'kov programme for K_u: stiffness of the state field induced by rotor cohesion.

Checks:
 A. the 1173 relation kappa = (2/27) sig*^2 V_inf^2 / a0^2 and its equivalent forms
 B. K_eff = pi^2 kappa lam^2(1-lam) q^2/4piG : conversion (grad lam)^2 <-> (grad u)^2, maximum, ratio to K_u
 C. q in dwarf spheroids (isothermal / cored representative halos) and at the Milky-Way wall (1216/1230 family)
 D. generalised wall identity for a stiffness K(r,u): 2 int K u'^2/r + int d_rK u'^2/2 = -phi(lam_c,0) - int d_r phi
    (ODE check), and the consequence for K ~ q^2 beyond r_ex (Laplace term vanishes)
 E. Hardy threshold with a field-dependent stiffness K = K_u (q/q_d)^2 in an isothermal halo (eigenvalue check)
 F. cross term of the cohesion at the wall (lam^2 lam' P P') as an effective selection term
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1232/V')
import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.linalg import eigh
from lib1232 import (G, FOURPIG, A0, SIGS, PI0, KU, MW, REX, N_MW, V_inf, KAPPA, KAPPA_1173, B_ROT, EPS_L,
                     K_coh, wall_profile, KPC_M, MSUN)

print("=== A. the 1173 relation ===")
Vinf = V_inf()
print(f"V_inf = (2 G K_u / pi sig*^2)^1/2 = {Vinf:.3f} km/s  (K_u = {KU:.4e} Msun (km/s)^2/kpc = 4e29 J/m)")
print(f"kappa_1173 = (2/27) sig*^2 V_inf^2 / a0^2 = {KAPPA_1173:.4f} kpc^2   (article kappa = 0.1 kpc^2)")
Ku_from_kappa = 27 * np.pi * KAPPA * A0**2 / (4 * G)
print(f"equivalent: K_u = 27 pi kappa a0^2/(4G) -> with kappa = 0.1: {Ku_from_kappa:.4e}  ratio to K_u {Ku_from_kappa/KU:.4f}")
print(f"equivalent: K_u = (3 pi^2/4) kappa eps_L, eps_L = B^2/4piG, B = 6 a0: {(3*np.pi**2/4)*KAPPA_1173*EPS_L:.4e} (with kappa_1173) vs K_u {KU:.4e}")
# 2/27 = 2 <Delta^2> for uniform Delta in [0,1/3]
D = np.linspace(0, 1 / 3, 200001)
print(f"2<Delta^2> (uniform on [0,1/3]) = {2*simpson(D**2, x=D)*3:.6f}   2/27 = {2/27:.6f} ;  <Delta>^2/<Delta^2> = {(simpson(D,x=D)*3)**2/(simpson(D**2,x=D)*3):.4f}")
# microscopic contrast of an active rotor vs a blocked one, |S_a - S_b|^2 = 2 Delta^2 (1 - Delta/E), averaged
for y in [0.0, 0.01, 0.1, 1.0, 10.0]:
    E = np.sqrt(D**2 + y**2)
    c = np.where(E > 0, 2 * D**2 * (1 - np.divide(D, E, out=np.ones_like(D), where=E > 0)), 0.0)
    print(f"   y = {y:6.2f}: <|S_a-S_b|^2> = {3*simpson(c, x=D):.5f}  (-> 2/27 = {2/27:.5f} in strong field, 0 at y = 0)")

print("\n=== B. cohesion-induced stiffness ===")
u = np.linspace(1e-4, 1 - 1e-4, 9)
lam = np.sin(np.pi * u / 2)**2
dl_du = np.pi / 2 * np.sin(np.pi * u)
print("check (dlam/du)^2 = pi^2 lam(1-lam):", np.max(np.abs(dl_du**2 - np.pi**2 * lam * (1 - lam))))
lg = np.linspace(0, 1, 100001)
print(f"max lam^2(1-lam) = {np.max(lg**2*(1-lg)):.6f} at lam = {lg[np.argmax(lg**2*(1-lg))]:.4f} (4/27 = {4/27:.6f})")
print(f"K_eff,max / K_u = (4/729) (kappa/kappa_1173) (q/a0)^2 ; prefactor (4/729)(0.1/kappa_1173) = {4/729*KAPPA/KAPPA_1173:.3e}")
for qa in [1.0, 0.3, 0.1, 0.05, 0.03, 0.016]:
    print(f"   q = {qa:5.3f} a0 : K_eff,max/K_u = {K_coh(2/3, qa*A0)/KU:.3e}")
print("GL form: in psi = sqrt(lam), K_u (du)^2 -> (4K_u/pi^2)(dpsi)^2 near lam=0 (constant GL coefficient);")
print("         cohesion -> kappa q^2 lam (dlam)^2/8piG = kappa q^2 psi^4 (dpsi)^2/2piG : a psi^4|grad psi|^2 term, not GL.")
kappa_need = lambda qa: 27 * G * KU / (np.pi * (qa * A0)**2)
for qa in [0.3, 0.15, 0.1]:
    print(f"   kappa needed for K_eff,max = K_u at q = {qa} a0 : {kappa_need(qa):.0f} kpc^2")

print("\n=== C. field q where K_u is calibrated (dwarfs) and at the Milky-Way wall ===")
for V, r in [(10, 0.3), (15, 0.5), (20, 1.0), (25, 1.5), (16.5, 0.5), (16.5, 2.0)]:
    q = V**2 / r
    print(f"   isothermal V = {V:5.1f} km/s, r = {r:4.1f} kpc: q = V^2/r = {q/A0:.3f} a0 ; K_eff,max/K_u = {K_coh(2/3,q)/KU:.2e}")
print("   (q = V^2/r is the charge field of an isothermal charge halo; cored halos: same order at r ~ r_core)")
for r0, w in [(180, 25), (180, 100), (250, 100), (180, 600), (250, 600)]:
    P = wall_profile(r0, w, npts=30000)
    r, lam, up, q, rho = P['r'], P['lam'], P['up'], P['q'], P['rho']
    m = (lam > 1e-6) & (lam < 1 - 1e-6)
    Keff = K_coh(lam, q)
    Eu = simpson(KU * up**2 / 2 * r**2, x=r)
    Ek = simpson(Keff * up**2 / 2 * r**2, x=r)
    Bk = simpson(2 * KU * up**2 / r, x=r)
    print(f"   MW wall r0={r0}, w={w}: q/a0 in wall {q[m].min()/A0:.4f}-{q[m].max()/A0:.4f};"
          f" max K_eff/K_u = {np.max(Keff[m])/KU:.2e}; energy ratio = {Ek/Eu:.2e}; B(K_u) = {Bk/PI0:.2f} PI0;"
          f" charge edge r_c = {P['rc']:.0f} kpc")

print("\n=== D. generalised wall identity for K(r,u) (ODE check) ===")
# energy  K(r,u) u'^2/2 + phi(u,r), spherical measure r^2. EL: (r^2 K u')' = r^2 (dK/du u'^2/2 + dphi/du)
def K_of(r, u): return (1.0 + 0.3 * np.sin(u)) * 50.0 / (1 + (r / 30)**2)
def dK_du(r, u): return 0.3 * np.cos(u) * 50.0 / (1 + (r / 30)**2)
def dK_dr(r, u): return (1.0 + 0.3 * np.sin(u)) * 50.0 * (-2 * r / 900) / (1 + (r / 30)**2)**2
def phi(u, r): return 0.02 * np.sin(np.pi * u / 2)**2 * (1 - 0.5 * np.exp(-r / 40))
def dphi_du(u, r): return 0.02 * (np.pi / 2) * np.sin(np.pi * u) * (1 - 0.5 * np.exp(-r / 40))
def dphi_dr(u, r): return 0.02 * np.sin(np.pi * u / 2)**2 * 0.5 * np.exp(-r / 40) / 40
def rhs(r, y):
    u, w = y               # w = r^2 K u'
    K = K_of(r, u); up = w / (r**2 * K)
    return [up, r**2 * (dK_du(r, u) * up**2 / 2 + dphi_du(u, r))]
r1, r2 = 1.0, 60.0
sol = solve_ivp(rhs, [r1, r2], [0.9, 0.0], rtol=1e-11, atol=1e-13, dense_output=True)
rr = np.linspace(r1, r2, 200001)
uu, ww = sol.sol(rr)
upp = ww / (rr**2 * K_of(rr, uu))
lhs = (K_of(r2, uu[-1]) * upp[-1]**2 / 2 - phi(uu[-1], r2)) - (K_of(r1, uu[0]) * upp[0]**2 / 2 - phi(uu[0], r1))
rhs_int = -simpson(dK_dr(rr, uu) * upp**2 / 2 + dphi_dr(uu, rr) + 2 * K_of(rr, uu) * upp**2 / rr, x=rr)
print(f"   [K u'^2/2 - phi] = {lhs:.10e} ; -int(d_rK u'^2/2 + d_r phi + 2K u'^2/r) = {rhs_int:.10e}")
print("   => stiffness term in the balance: 2 int K u'^2/r + int (d_rK|_u) u'^2/2.")
print("   For K = K0 (q/q_d)^2 with q = GN/r^2 (no charge in the wall): d_rK = -4K/r  -> term = 0 exactly.")
print("   With charge: d_rK = 2K q'/q = 2K(-2/r + 4piG rho/q) -> term = int K u'^2 (4piG rho/q) dr >= 0.")

print("\n=== E. Hardy threshold with K = K_u (q/q_d)^2 in an isothermal halo ===")
# energy per (4pi): int [K u'^2/2 - (pi^2/4) sig*^2 rho u^2] r^2 dr ; rho = V^2/(4piG r^2), q = V^2/r
#  -> int [K_u V^4/(2 q_d^2) u'^2 - pi^2 sig*^2 V^2 u^2/(16 pi G)] dr  (1D, constant coefficients)
#  lowest mode on [0,R], u'(0)=0, u(R)=0: instability iff R > pi V V_inf / q_d
def lowest(Vc, R, qd, n=800):
    # cell-centred grid: Neumann at 0 (u_{-1} = u_0), Dirichlet at R on the face (u_n = -u_{n-1})
    h = R / n
    a = KU * Vc**4 / qd**2; b = np.pi**2 * SIGS**2 * Vc**2 / (8 * np.pi * G)
    main = np.full(n, 2 * a / h**2); main[0] = a / h**2; main[-1] = 3 * a / h**2
    off = np.full(n - 1, -a / h**2)
    H = np.diag(main) + np.diag(off, 1) + np.diag(off, -1)
    ev = eigh(H, eigvals_only=True, subset_by_index=[0, 0])[0]
    return ev - b
for qd_a0 in [0.1, 0.3]:
    qd = qd_a0 * A0
    for Vc in [10.0, 16.5, 30.0]:
        Rc = np.pi * Vc * Vinf / qd
        e_lo, e_hi = lowest(Vc, 0.9 * Rc, qd), lowest(Vc, 1.1 * Rc, qd)
        print(f"   q_d = {qd_a0} a0, V = {Vc:5.1f}: R_crit = pi V V_inf/q_d = {Rc:.2f} kpc ; "
              f"lowest eigenvalue at 0.9 R_crit: {'+' if e_lo>0 else '-'} ; at 1.1 R_crit: {'+' if e_hi>0 else '-'}")
print("   constant K_u (article): threshold V > V_inf for any size (Hardy).  K ~ q^2: threshold R > pi V V_inf/q_d,")
print("   which DEcreases with V: small, slow halos are no longer protected -> the sorting by V is lost.")
print("   pure cohesion stiffness (K ~ lam^2(1-lam)): K ~ u^4 at the pole -> no gradient barrier at all: V_inf -> 0.")

print("\n=== F. cohesion cross term at the wall ===")
# (kappa/2)4piG lam * 2 lam lam' P P'  = 4piG kappa lam^2 lam' P P' ; with W = lam^3/3, integrate by parts:
#   phi_x = -(lam^3/3) (kappa/4piG) (1/r^2) d/dr( r^2 q q' )  ; beyond r_ex (q = GN/r^2): phi_x = -2 kappa lam^3 q^2/(4piG r^2)
for r in [180.0, 300.0, 500.0]:
    q = G * N_MW / r**2
    print(f"   r = {r:.0f} kpc: q = {q/A0:.4f} a0 ; |d phi_x/d lam| (lam=1) = 6 kappa q^2/(4piG r^2) = {6*KAPPA*q**2/(FOURPIG*r**2)/PI0:.2e} PI0 ;"
          f" q^2/8piG = {q**2/(2*FOURPIG)/PI0:.3f} PI0")
