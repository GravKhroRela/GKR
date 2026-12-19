"""P5, P6, P7: scales in SI.  Inputs from gkr_v27.tex (tables 'Constantes' and annexe C)."""
import numpy as np

G = 6.674e-11; c = 2.99792458e8; Mpc = 3.0857e22; kpc = Mpc / 1e3; kms = 1e3
a0 = 1.132e-10
sig = 248 * kms; Vinf = 16.5 * kms; Ku = 4e29; alpha = 3e-6; Pi0_art = 3.45e-15
H0 = 67.36 * kms / Mpc   # Planck 2018 (article's footnote)
rho_crit = 3 * H0**2 / (8 * np.pi * G)

print("=== P5: vacuum energy vs rotor energies ===")
Bf = 6 * a0
eps_L = Bf**2 / (4 * np.pi * G)
print(f"eps_Lambda = B^2/4piG = {eps_L:.4e} J/m^3 ; Lambda c^4/8piG with N=72: {72*a0**2/(8*np.pi*G):.4e}")
print(f"U1(a0)/4piG = (13/6) a0^2/4piG = {13/6*a0**2/(4*np.pi*G):.4e} = {13/216:.5f} eps_Lambda")
print(f"saturation energy 2<D^2> eps_Lambda = {2/27:.5f} eps_Lambda ; condensation energy at lam=1: 0 (prop. |lam-1|^3)")
Pi0 = 1.5 * alpha * rho_crit * c**2
print(f"Pi0 = (3/2) alpha rho_crit c^2 = {Pi0:.3e} J/m^3 (article 3.45e-15);  Pi0/eps_Lambda = {Pi0/eps_L:.2e}")

print("\n=== P6: coherence length of the state field ===")
Ku_from_Vinf = np.pi * sig**2 * Vinf**2 / (2 * G)
print(f"K_u from V_inf = (2 G K_u/pi sigma*^2)^1/2 : {Ku_from_Vinf:.3e} J/m (table: ~4e29)")
ell = np.sqrt(Ku / Pi0_art)
ell2 = np.sqrt(Ku_from_Vinf / Pi0_art)
print(f"ell = sqrt(K_u/Pi0) = {ell/kpc:.1f} kpc (K_u=4e29) ; {ell2/kpc:.1f} kpc (K_u from V_inf)")
rho_b = Pi0_art / sig**2
print(f"rho_birth = Pi0/sigma*^2 = {rho_b:.3e} kg/m^3 = {rho_b/rho_crit:.4f} rho_crit (= 25.1 x 0.262 = {25.1*0.262:.3f})")
print(f"exact: ell^2 G rho_birth / V_inf^2 = {ell2**2*G*rho_b/Vinf**2:.6f}  (pi/2 = {np.pi/2:.6f})")
print("wall thickness sqrt(K_u/sigma^2 rho) in an isothermal halo rho = V^2/4piG r^2 :")
print(f"   = pi sqrt2 (V_inf/V) r ; pi sqrt2 = {np.pi*np.sqrt(2):.4f} (article: 4.4)")
rb = Vinf / np.sqrt(4 * np.pi * G * rho_b)
print(f"birth radius of an isothermal halo at the Hardy threshold V = V_inf: r_b = {rb/kpc:.1f} kpc ; ell/r_b = {ell2/rb:.4f} (pi sqrt2)")
for V in [50, 100, 200]:
    print(f"   V={V} km/s: r_b = {(V*kms/np.sqrt(4*np.pi*G*rho_b))/kpc:.0f} kpc ; wall thickness there = ell = {ell2/kpc:.0f} kpc")
print("minimal radius of a uniform domain at density rho: R_min = sqrt2 ell / sqrt(rho/rho_birth - 1)")
for x in [2, 5, 25, 100]:
    print(f"   rho = {x} rho_birth: R_min = {np.sqrt(2)*ell2/np.sqrt(x-1)/kpc:.0f} kpc")
ratio = ell2 * H0 / Vinf
print(f"\ncoincidence check: ell H0 / V_inf = {ratio:.4f} (sqrt2 = 1.4142)")
print(f"  exact form: (ell H0/V_inf)^2 = (8 pi^2/9) sigma*^2/(alpha c^2) = {(8*np.pi**2/9)*sig**2/(alpha*c**2):.4f}")
print(f"  equivalent to alpha = (2 pi sigma*/3c)^2 = {(2*np.pi*sig/(3*c))**2:.4e} (adopted 3e-6)")
for s_ in [235, 248, 260]:
    for a_ in [3e-6, 5e-6]:
        r = np.sqrt((8*np.pi**2/9)*(s_*kms)**2/(a_*c**2))
        print(f"   sigma*={s_}, alpha={a_:.0e}: ell H0/V_inf = {r:.3f}")

print("\n=== P7: a0 = c H_Lambda / sqrt24 against Planck 2018 ===")
h, sh = 67.36, 0.54; OL, sOL = 0.6847, 0.0073; om, som = 0.1430, 0.0011
HL = h * np.sqrt(OL)
a0p = c * HL * kms / Mpc / np.sqrt(24)
# errors: (i) H0, Omega_L independent; (ii) H_L^2 = 1e4 (h^2/1e4 ... ) = h^2 - 1e4 omega_m with anti-correlated h, omega_m
s1 = HL * np.sqrt((sh / h)**2 + (0.5 * sOL / OL)**2)
s2 = (2 * h * sh + 1e4 * som) / (2 * HL)
print(f"H_Lambda = {HL:.2f} km/s/Mpc ; via h^2 - omega_m: {np.sqrt(h**2 - 1e4*om):.2f}")
print(f"a0(Planck) = {a0p:.4e} m/s^2 ; sigma(H_L) = {s1:.2f} (indep.) to {s2:.2f} (anti-corr.) km/s/Mpc"
      f" -> sigma(a0) = {a0p*s1/HL:.2e} to {a0p*s2/HL:.2e}")
print(f"adopted a0 = 1.132e-10: offset = {(a0-a0p)/a0p*100:.1f} % = {(a0-a0p)/(a0p*s2/HL):.1f}-{(a0-a0p)/(a0p*s1/HL):.1f} sigma (Planck only)")
print(f"H_Lambda implied by 1.132e-10: {a0*np.sqrt(24)/c*Mpc/kms:.2f} km/s/Mpc")
for z in [1, 2]:
    Ez = np.sqrt(0.3153 * (1 + z)**3 + 0.6847)
    print(f"z={z}: H(z)/H0 = {Ez:.3f}  (an a0 tied to H(z) would be {Ez:.2f} a0; GKR: a0 constant)")
