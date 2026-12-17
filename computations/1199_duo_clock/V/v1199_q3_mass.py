"""Q3: mass constraints for a duo of 1-2 eV (dossier 1199, verifier V). CGS units."""
import numpy as np

G = 6.674e-8
hbar = 1.0546e-27
c = 2.9979e10
eV = 1.6022e-12          # erg
eV_g = eV / c ** 2       # g
kpc = 3.0857e21
Msun = 1.989e33
pc = 3.0857e18
hbarc_eVcm = hbar * c / eV  # eV cm

print('=' * 78)
print('Q3.1 Cohesion contact: g = 4 pi G kappa lambda^3 m^2 ; a = m g/(4 pi hbar^2) ; sigma = 8 pi a^2')
print('=' * 78)
kappa = 0.1 * kpc ** 2
for mc2 in (6e-3, 1.2e-2, 1.0, 2.0):
    m = mc2 * eV_g
    a = G * kappa * m ** 3 / hbar ** 2
    sig = 8 * np.pi * a ** 2
    print(f'  mc2 = {mc2:7.3g} eV: a = {a:.3e} cm, sigma/m = {sig/m:.3e} cm^2/g '
          f'(formula 1.5e15 (mc2/1eV)^5 = {1.5e15*mc2**5:.3e})')
for mc2 in (1.0, 2.0):
    m = mc2 * eV_g
    sm = 8 * np.pi * (G * kappa * m ** 3 / hbar ** 2) ** 2 / m
    for rho_msun_pc3 in (0.01, 0.1):
        rho = rho_msun_pc3 * Msun / pc ** 3
        mfp = 1 / (rho * sm)
        print(f'  mc2 = {mc2} eV, rho = {rho_msun_pc3} Msun/pc^3: mean free path = {mfp:.2e} cm = {mfp/1e5:.2e} km')
    # Born parameter k a for v = 200 km/s
    k = m * 2e7 / hbar
    print(f'  mc2 = {mc2} eV: k a at v = 200 km/s = {k * G*kappa*m**3/hbar**2:.2e} (Born regime if << 1)')
print('  bar-driven push a_P/g ~ 0.03 at 1e-2 eV (v26), scaling m^5:')
for mc2 in (1.0, 2.0):
    print(f'     mc2 = {mc2} eV: a_P/g ~ {0.03 * (mc2/1e-2)**5:.1e}')

print('\n' + '=' * 78)
print('Q3.2 Primordial production (Affleck-Dine, Psi^6 operator): n/s = 0.38 N_q (M_UV/M_Pl,red)^(3/2)')
print('=' * 78)
h = 0.6766
Och2 = 0.1200
rho_crit_h2 = 1.05375e-5 * 1e9  # eV/cm^3
s0 = 2891.2                     # cm^-3
rho_c = Och2 * rho_crit_h2
print(f'  rho_DM/s0 = {rho_c/s0:.4f} eV  (Planck 2018: Omega_c h^2 = {Och2})')
for mc2 in (6e-3, 1.2e-2, 0.5, 1.0, 2.0, 3.0):
    ns = rho_c / s0 / mc2
    out = []
    for Nq in (0.13, 0.38):
        out.append((ns / (0.38 * Nq)) ** (2 / 3))
    print(f'  mc2 = {mc2:7.3g} eV: required n/s = {ns:.3e} -> M_UV/M_Pl,red = {out[1]:.2f} (N_q=0.38) .. {out[0]:.2f} (N_q=0.13);'
          f'  T_osc ~ {15*np.sqrt(mc2):.1f} TeV')
print('  check: the window 6e-3..1.2e-2 eV must give 40..130 (article)')

print('\n' + '=' * 78)
print('Q3.3 Occupation numbers (1196, m = 2 eV, n lambda^3 propto m^-4)')
print('=' * 78)
tab = {'SPARC significant points, min': (140,), 'X-COP 0.1 R500': (24, 111), 'X-COP R500': (0.09, 0.36),
       'X-COP R200': (0.03, 0.10), 'Gastaldello groups at r_D': (0.79, 23.5), 'dwarfs': (1e7, 5e9)}
for k, v in tab.items():
    v1 = [x * 16 for x in v]
    print(f'  {k:32s}: 2 eV {v}  ->  1 eV {tuple(float(f"{x:.3g}") for x in v1)}')
# direct order of magnitude in a galaxy
for mc2 in (1.0, 2.0):
    m = mc2 * eV_g
    rho = 0.01 * Msun / pc ** 3
    n = rho / m
    sig = 200e5 / np.sqrt(2)
    lam = 2 * np.pi * hbar / (np.sqrt(2 * np.pi) * m * sig)
    ldb = 2 * np.pi * hbar / (m * 200e5)
    print(f'  mc2 = {mc2} eV, rho = 0.01 Msun/pc^3, sigma = 141 km/s: n = {n:.2e} cm^-3, spacing = {n**(-1/3)*1e4:.1f} micron,'
          f' thermal lambda = {lam:.3f} cm, n lambda^3 = {n*lam**3:.2e}, h/(m 200 km/s) = {ldb:.3f} cm')

print('\n' + '=' * 78)
print('Q3.4 Other bounds')
print('=' * 78)
print('  v26 Bose route (lens radii, charge condensed where it carries the law): mc2 <~ 3.4-4.5 eV')
print('  1075 (v21): domain charge condenses only for sigma < 344 km/s (m/1eV)^(-4/3):')
for mc2 in (1.0, 1.4, 1.8, 2.0):
    print(f'     mc2 = {mc2}: sigma_c = {344*mc2**(-4/3):.0f} km/s')
print('  thermal relic (decoupled relativistic, g = 2 bosonic dof):')
for mc2 in (1.0, 2.0):
    for gs in (10.75, 106.75):
        # Omega h^2 = (m/eV) * g * (3/4)^{-1}... use n/s = 45 zeta(3) g/(2 pi^4 g*s) for bosons
        zeta3 = 1.2020569
        ns = 45 * zeta3 * 2 / (2 * np.pi ** 4 * gs)
        Oh2 = ns * s0 * mc2 / rho_crit_h2
        print(f'     mc2 = {mc2} eV, g*s(dec) = {gs}: Omega h^2 = {Oh2:.2e}  (charge needs {Och2})')

print('\n' + '=' * 78)
print('Q4 orders of magnitude (same species for vacuum and charge rotors)')
print('=' * 78)
OL = 0.6889
rho_L = OL * h ** 2 * rho_crit_h2
print(f'  rho_Lambda c^2 = {rho_L:.0f} eV/cm^3 ; rho_DM c^2 = {rho_c:.0f} eV/cm^3 ; ratio = {rho_L/rho_c:.2f}')
for mc2 in (1.0, 2.0):
    eps = mc2 / 6
    print(f'  duo {mc2} eV: cosmic duo density {rho_c/mc2:.0f} cm^-3 -> rotors {6*rho_c/mc2:.0f} cm^-3;'
          f' vacuum rotors if each carried {eps:.2f} eV of rest energy: {rho_L/eps:.0f} cm^-3')
a0 = 1.132e-8  # cm/s^2
B = 6 * a0
print(f'  B^2/(4 pi G) = {B**2/(4*np.pi*G):.3e} erg/cm^3 = {B**2/(4*np.pi*G)/eV:.0f} eV/cm^3 (should match rho_Lambda c^2)')
P = a0 / (4 * np.pi * G)  # g/cm^2, polarisation scale
print(f'  polarisation scale a0/(4 pi G) = {P:.3e} g/cm^2')
for n in (1e4, 4e8):
    d = P / n
    for mc2 in (1.0,):
        print(f'   mass dipole per rotor at n = {n:.0e} cm^-3: {d:.2e} g cm -> separation for {mc2} eV/c^2: '
              f'{d/(mc2*eV_g):.2e} cm = {d/(mc2*eV_g)/kpc:.2e} kpc')
# galactic potential depth in units of mc^2
for V in (50, 200):
    print(f'  V = {V} km/s: V^2/c^2 = {(V*1e5/c)**2:.1e} (compare gamma = 1e-7, 2 gamma = 2e-7)')
