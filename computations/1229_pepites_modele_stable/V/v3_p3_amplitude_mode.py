"""P3 - amplitude mode of the state field u around its poles.
L = (K_u/2)(udot^2/c^2 - grad u^2) - E(lambda(u)); near u=1: lambda = 1 - (pi^2/4) eta^2, near u=0: lambda = (pi^2/4) u^2.
=> omega^2 = c^2 k^2 + c^2 pi^2 |dE/dlambda|_pole /(2 K_u);  dE/dlam(1) = Pi0/4 + V(q)/4piG - sig*^2 rho ;
                                                         dE/dlam(0) = Pi0 + (U1+q^2/2)/4piG - sig*^2 rho.
Range L_u = c/omega(k=0).  Coherence length of the article xi_u = sqrt(K_u/(sig*^2 rho)).
Also P2 Ginzburg estimate and P6 khronometric shift.
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from lib1229 import *
KPC_C_YR = KPC_M / C_SI / 3.156e7      # light-travel time across 1 kpc, in yr

def mode(dEdl):
    """range c/omega (kpc) and period 2 pi/omega (yr) for |dE/dlambda| in Msun (km/s)^2/kpc^3"""
    L = np.sqrt(2 * KU / (np.pi**2 * abs(dEdl)))
    return L, 2 * np.pi * L * KPC_C_YR

print("=== background (u = 0, q = 0) ===")
rhobar = Pi0(0) / (25.1 * SIGS**2)
for z in [0, 1, 3]:
    rb = rhobar * (1 + z)**3
    L, T = mode(Pi0(z) - SIGS**2 * rb)
    print(f"z={z}: range c/omega = {L:6.1f} kpc (= {L/(np.sqrt(KU/Pi0(z))):.3f} ell(z)), period {T/1e6:.2f} Myr, half-period {T/2e6:.2f} Myr, omega/H = {C_KMS/L/(H0_KPC*Ez(z)):.0f}")
print("  check: sqrt(2)/pi / sqrt(1 - 1/25.1) =", np.sqrt(2) / np.pi / np.sqrt(1 - 1 / 25.1))

print("\n=== inside a polarised domain (u = 1), Milky-Way-like law state (Hernquist Mb=6e10, a=3 kpc) ===")
Mb, a = 6e10, 3.0
r = np.logspace(0, np.log10(300), 400)
gb = G * Mb * r**2 / (r + a)**2 / r**2
q = q_law_v(gb); Mc = q * r**2 / G
rho = np.gradient(Mc, r) / (4 * np.pi * r**2)
for R in [2, 8, 20, 50, 100, 180]:
    i = np.argmin(abs(r - R))
    dEdl = Pi0() / 4 + V(q[i]) / FOURPIG - SIGS**2 * rho[i]
    L, T = mode(dEdl)
    xi = np.sqrt(KU / (SIGS**2 * rho[i]))
    print(f"  r={R:>4} kpc: rho_c={rho[i]:.2e} Msun/kpc3, c/omega={L:7.2f} kpc, xi_u={xi:7.2f} kpc, ratio={L/xi:.3f}, period {T/1e3:8.1f} kyr")
print("  sqrt(2)/pi =", np.sqrt(2) / np.pi)
# charge oscillation frequency omega0 for comparison (longitudinal): omega0^2 = 4 pi G rho V''(q)
for R in [8, 50]:
    i = np.argmin(abs(r - R))
    Vpp = (dV(q[i] * 1.001) - dV(q[i] * 0.999)) / (0.002 * q[i])
    w0 = np.sqrt(FOURPIG * rho[i] * Vpp)              # km/s/kpc
    L, T = mode(Pi0() / 4 + V(q[i]) / FOURPIG - SIGS**2 * rho[i])
    print(f"  r={R}: charge period 2pi/omega0 = {2*np.pi/w0*0.97779*1e3:.0f} Myr ; u-mode period {T/1e3:.0f} kyr ; ratio {2*np.pi/w0*0.97779*1e9/T:.0f}")

print("\n=== P2: Ginzburg estimate ===")
lP = 1.616e-35
d = np.sqrt(np.pi) * lP          # kappa_l d^2 = pi lP^2 with kappa_l = 1
xi0 = np.sqrt(0.1) * KPC_M       # bare length from cohesion kappa = 0.1 kpc^2
N = (xi0 / d)**3
print(f"rotor pitch d = {d:.2e} m ; xi0 = sqrt(kappa) = {xi0:.2e} m ; rotors per coherence volume N = {N:.1e}")
print(f"Gi0 ~ 1/N = {1/N:.1e} ; crossover |eps| ~ Gi0^(2/(6-d)) (d=3) = {(1/N)**(2/3):.1e}  (upper critical dimension 6 for |q|^3 Landau)")
print("   with smoothing length ell_Psi = 0.5 pc as xi0:", f"{(1/((0.5e-3*KPC_M/d)**3))**(2/3):.1e}")

print("\n=== P6: khronometric shift of the domain Newton constant ===")
Cin = 2 * LKH / (1 + 4 * LKH); Cout = ALPHA
print(f"C_hat inside = {Cin:.3e}, outside = {Cout:.3e}; G_N(in)/G - 1 = {1/(1-Cin/2)-1:.2e}; G_N(in)/G_N(out) - 1 = {(1-Cout/2)/(1-Cin/2)-1:.2e}")
print(f"if the rotor stiffness were tied to bare G: eps_G = G/G_N - 1 = {(1-Cin/2)-1:.2e} (sub-critical), residual field {Cin/2*A0_SI:.1e} m/s2;"
      f" tolerance 1.3e-4 -> margin x{1.3e-4/(Cin/2):.0f}; crossover g_b ~ eps^2 a0 = {(Cin/2)**2:.1e} a0")
