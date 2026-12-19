"""1234 / V - Q1: minimal order parameter (activity pseudo-spin).

Checks:
 (a) classical Heisenberg exchange J between unit pseudo-spins n = (sin(pi u) cos phi, sin(pi u) sin phi, cos(pi u))
     on a lattice of pitch d: energy per area -> (K/2) int u'^2 with K = pi^2 J / d  (azimuth frozen).
 (b) pole theorem: any proper anisotropy f(n_z) (n_z = 1 - 2 lam) leaves u = 0 and u = 1 stationary.
 (c) rotor coupling: lam enters F(y) = y^2/2 + lam G(y) linearly; F''(0) = 1 - lam ; at lam = 1, F ~ y^3 (criticality).
     At y = 0 the free and blocked rotor have the same energy: the rotors supply no anisotropy f.
 (d) transverse field (tunnel) Gamma on the activity qubit: interior deficit 1 - lam and fond leakage.
 (e) scales: Pi0/eps_L, ell, sqrt(kappa), ell/sqrt(kappa) (two-length structure), width with a rotor-scale anisotropy.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1234/V")
import numpy as np
from scipy.integrate import quad
from lib1234 import PI0, KU, ELL, KAPPA, EPS_L, SIGS, RHOBAR, UNIT_P

out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))

# (a) Heisenberg chain -> Fisher-Rao stiffness
P('(a) Heisenberg exchange, classical unit spins, wall u(x) = 1/(1+exp(x/w))')
J, d = 1.0, 1.0
for w in (5.0, 20.0, 80.0):
    x = np.arange(-40 * w, 40 * w + d, d)
    u = 1 / (1 + np.exp(x / w))
    E_lat = np.sum(J * (1 - np.cos(np.pi * np.diff(u)))) / d**2          # energy per area (links per area 1/d^2)
    up = np.gradient(u, x)
    K = np.pi**2 * J / d
    E_cont = np.trapezoid(0.5 * K * up**2, x) / d**2 * d                 # (K/2) int u'^2 dx, per area (K per area: J/d)
    P('   w/d = %5.1f  E_lattice = %.6e  (pi^2 J/2d) int u^2 = %.6e  ratio = %.6f' % (w, E_lat, E_cont, E_lat / E_cont))
P('   -> K = pi^2 J / d (classical unit spin); spin 1/2 gives pi^2 J/4d (1233).')

# anisotropic exchange -> bulk term (J_xy - J_z) lam(1-lam)-type
P('(a2) anisotropic exchange J_xy != J_z on a UNIFORM state: per link energy')
for lam in (0.0, 0.25, 0.5, 1.0):
    th = 2 * np.arcsin(np.sqrt(lam))   # n_z = cos th = 1 - 2 lam
    for (Jxy, Jz) in ((1.0, 1.0), (1.1, 1.0)):
        e = -(Jxy * np.sin(th)**2 + Jz * np.cos(th)**2)
        P('   lam=%.2f Jxy=%.1f Jz=%.1f  e_link = %+.4f   -(Jxy-Jz)*4lam(1-lam) - Jz = %+.4f' %
          (lam, Jxy, Jz, e, -(Jxy - Jz) * 4 * lam * (1 - lam) - Jz))

# (b) pole theorem
P('(b) pole theorem: d f(n_z(u))/du at u = 0 and u = 1 for random polynomial anisotropies')
rng = np.random.default_rng(1)
mx = 0
for _ in range(200):
    c = rng.normal(size=6)
    f = lambda u: np.polyval(c, np.cos(np.pi * u))
    for u0 in (0.0, 1.0):
        h = 1e-6
        der = (f(u0 + h) - f(u0 - h)) / (2 * h)
        mx = max(mx, abs(der))
P('   max |df/du| at the poles over 200 anisotropies: %.2e  (vs O(1) elsewhere)' % mx)

# (c) rotor coupling and criticality
P('(c) rotors: F(y,lam) = y^2/2 + lam*G(y), G = 3 int_0^1/3 D (D - sqrt(D^2+y^2)) dD')
G_ = lambda y: quad(lambda D: 3 * D * (D - np.sqrt(D * D + y * y)), 0, 1 / 3, epsabs=1e-15, epsrel=1e-13)[0]
for lam in (0.0, 0.5, 1.0):
    hh = 1e-3
    F = lambda y: 0.5 * y * y + lam * G_(y)
    F2 = (F(hh) - 2 * F(0) + F(-hh)) / hh**2
    P('   lam=%.1f  F2(0) = %.5f  (1 - lam = %.1f)   F(0) = %.1e' % (lam, F2, 1 - lam, F(0)))
for y in (1e-2, 1e-3):
    P('   lam=1: F(y)/y^3 at y=%.0e : %.5f' % (y, (0.5 * y * y + G_(y)) / y**3))
P('   free rotor E_f = (sqrt(y^2+D^2)-D)^2/2, blocked E_b = y^2/2 : at y=0 both vanish -> no proper anisotropy from rotors [D].')
P('   activity-qubit Zeeman field h_z(y) = <E_b - E_f> = -G(y) : y=0.01 -> %.3e ; y=0.1 -> %.3e (>=0: favours free at fixed field)'
  % (-G_(0.01), -G_(0.1)))

# (d) transverse (tunnel) field on the activity qubit
P('(d) transverse field Gamma vs longitudinal field h (energy per volume): 1 - lam = (1 - h/sqrt(h^2+Gamma^2))/2')
epsG_max = 1.3e-4                     # article bound on the criticality offset
for h_over in (1.0, 20.0, 1e3):       # h in PI0 : fond (birth margin ~ PI0), charge edge (~20 PI0), inner charge
    g = np.sqrt(2 * (epsG_max / 2)) * h_over  # small-angle: 1-lam ~ Gamma^2/4h^2 ; eps_G = 2(1-lam)/lam
    P('   h = %7.1f PI0 : Gamma_max (eps_G < 1.3e-4) = %.3g PI0' % (h_over, 2 * h_over * np.sqrt(epsG_max / 2)))
P('   fond: lam_fond = Gamma^2/(4 PI0^2) <= 1e-3 (Lyman-alpha, 1227) -> Gamma <= %.3f PI0' % (2 * np.sqrt(1e-3)))

# (e) scales
sk = np.sqrt(KAPPA)
P('(e) scales')
P('   PI0/eps_L = %.3e ; eps_L = %.3e J/m^3' % (PI0 / EPS_L, EPS_L * UNIT_P))
P('   ell = sqrt(K_u/PI0) = %.1f kpc ; sqrt(kappa) = %.3f kpc ; ell/sqrt(kappa) = %.0f' % (ELL, sk, ELL / sk))
P('   K_u/(kappa eps_L) = %.3f  (3 pi^2/4 = %.3f)' % (KU / (KAPPA * EPS_L), 3 * np.pi**2 / 4))
P('   wall width with a rotor-scale anisotropy K_a = eps_L : sqrt(K_u/eps_L) = %.2f kpc' % np.sqrt(KU / EPS_L))
P('   3He-A analogue: xi_d ~ 10 um (verified), xi_0 ~ 10-80 nm (from memory) -> ratio ~ 1e2-1e3 ; here %.0f' % (ELL / sk))
P('   birth barrier if K_a = eps_L : sigma*^2 rho > PI0 + 2 eps_L -> rho/rho_birth > %.2e' % (1 + 2 * EPS_L / PI0))

open('/home/claude/gkr/dossier_1234/V/v1_order_param_out.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
