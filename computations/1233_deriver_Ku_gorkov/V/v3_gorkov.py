"""Q5 - Gor'kov's relation, checked numerically from the verified coefficients, and its GKR reading.

Verified (Vagov et al., PRB 85, 014502 (2012), arXiv:1110.4772, eq. 12 and text): GL functional from BCS,
    a = -N(0), b = N(0) 7 zeta(3)/(8 pi^2 T_c^2), K = (b/6) hbar^2 v_F^2, N(0) = m k_F/(2 pi^2 hbar^2) (per spin),
    f = a tau|D|^2 ... written here as f = -N(0) tau |D|^2 + (b/2)|D|^4 + K |grad D|^2 , tau = 1 - T/T_c.
Units: hbar = k_B = m = 1, k_F = 1.
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1233/V")
import numpy as np
from scipy.special import zeta
from scipy.integrate import quad
from lib1233 import KAPPA, KU, EPS_L, PI0, OL, ALPHA, A0, SIGS, G, V_inf

z3 = zeta(3)
kF, m = 1.0, 1.0
vF = kF / m
N0 = m * kF / (2 * np.pi**2)               # per spin
n = kF**3 / (3 * np.pi**2)                 # total density (both spins)
Tc = 1e-3
b = N0 * 7 * z3 / (8 * np.pi**2 * Tc**2)
K = b / 6 * vF**2
print("=== Gor'kov coefficients ===")
print(f"K = 7 zeta(3) N(0) v_F^2/(48 pi^2 T_c^2): {K:.6e} vs {7*z3*N0*vF**2/(48*np.pi**2*Tc**2):.6e}")
D0 = np.pi * np.exp(-np.euler_gamma) * Tc  # BCS weak coupling Delta(0) = pi e^-gamma T_c (= 1.764 T_c), from memory
xi0 = vF / (np.pi * D0)
for tau in [0.01, 0.1]:
    xi2 = K / (N0 * tau)
    epsc = N0**2 * tau**2 / (2 * b)
    D2 = N0 * tau / b
    Kn = K * D2                            # stiffness of the normalised order parameter psi = D/D_inf
    print(f"tau = {tau}: xi_GL = {np.sqrt(xi2):.4e} ; xi_GL sqrt(tau)/xi0 = {np.sqrt(xi2*tau)/xi0:.4f} (0.74) ;"
          f" K|D_inf|^2 = {Kn:.4e} ; 2 xi^2 eps_c = {2*xi2*epsc:.4e} ; tau n/(4m) = {tau*n/(4*m):.4e}")
print(f"Delta(0)/T_c = pi e^-gamma = {np.pi*np.exp(-np.euler_gamma):.4f} ; xi0 = {xi0:.4e} = {xi0*Tc:.4f} v_F/T_c")

print("\n=== GL N/S tension, kappa_GL << 1 ===")
# g = (H_c^2/8pi)[(1-f^2)^2 + 2 xi^2 f'^2], f = tanh(x/sqrt2 xi): sigma = (H_c^2/8pi) * 2 sqrt2 xi * int_0^1 (1-f^2) df
val = 2 * np.sqrt(2) * quad(lambda f: 1 - f**2, 0, 1)[0]
print(f"sigma_ns / (xi H_c^2/8pi) = {val:.4f}  (4 sqrt2/3 = {4*np.sqrt(2)/3:.4f})")

print("\n=== GKR in Gor'kov variables ===")
# K_u (grad u)^2/2 with lam = sin^2(pi u/2) ~ (2 K_u/pi^2)|grad psi|^2, psi = sqrt(lam), near lam = 0  -> K_u = pi^2 xi^2 eps_c
ell = np.sqrt(KU / PI0)
print(f"(a) 'condensation' reading, eps_c = Pi0 (birth density x sigma*^2): xi = sqrt(K_u/pi^2 Pi0) = ell/pi = {ell/np.pi:.1f} kpc")
print(f"(b) 1173 reading: K_u = pi^2 (3 kappa/4) eps_L : xi^2 eps_c = (3/4) kappa eps_L ; with xi^2 = kappa: eps_c = 0.75 eps_L = {0.75*EPS_L/PI0:.3e} Pi0")
print(f"(c) 'kinetic' (T = 0 Gor'kov) reading: K = (energy density present in both phases) x (microscopic length)^2,"
      f" here eps_L x kappa x 3pi^2/4 ; scale ratio (ell/sqrt kappa)^2 = {ell**2/KAPPA:.3e} vs eps_L/Pi0 = {EPS_L/PI0:.3e}")
print(f"    analogue of Delta/E_F: sqrt(Pi0/eps_L) = {np.sqrt(PI0/EPS_L):.3e}")
print(f"ell^2 from 1173: (pi^2/2) kappa Omega_L/alpha = {(np.pi**2/2)*KAPPA*OL/ALPHA:.4e} kpc^2 -> ell = {np.sqrt((np.pi**2/2)*KAPPA*OL/ALPHA):.1f} kpc"
      f" (with K_u = 4e29: {ell:.1f})")

print("\n=== Q4 predictions if K_u = (3 pi^2/4) kappa eps_L ===")
for kap in [0.05, 0.1, 0.2, 0.3]:
    Kd = 0.75 * np.pi**2 * kap * EPS_L
    print(f"kappa = {kap:4.2f} kpc^2: K = {Kd/KU:.3f} K_u ; V_inf = {V_inf(Kd):6.2f} km/s ; ell = {np.sqrt(Kd/PI0):6.1f} kpc")
print(f"identity V_inf^2 sigma*^2 = (3/16) kappa Lambda c^4 = (27/2) kappa a0^2: V_inf = {np.sqrt(13.5*KAPPA)*A0/SIGS:.3f} km/s")
for a0si in [1.105e-10, 1.114e-10, 1.132e-10]:
    a0 = a0si * 3.0857e19 / 1e6
    print(f"   a0 = {a0si:.3e}: V_inf = {np.sqrt(13.5*KAPPA)*a0/SIGS:.3f} km/s")
