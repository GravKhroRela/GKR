"""Q2-Q3: stopping length and times over the m window; Bose/condensate considerations."""
import sys; sys.path.insert(0, '.')
import numpy as np
from v1101_core import *

ms = np.array([4e-3, 6e-3, 1e-2, 2e-2, 5e-2, 0.1, 1.0, 1.8])
dens = [1e3, 1e4, 1e5]
print(f'rho_bar_c = {RHO_CBAR:.1f} Msun/kpc^3 = {RHO_CBAR*MSUN_KPC3_GCM3:.3e} g/cm^3 (Planck18 Omega_c h^2=0.120)')
print('\nell (kpc) = 1/(rho sigma/m):')
print('   m(eV)  ' + '  '.join(f'{f:8.0e}' for f in dens))
for m in ms:
    print(f'  {m:7.3g} ' + '  '.join(f'{ell_kpc(f*RHO_CBAR, m):8.2e}' for f in dens))
print('\nm_min (eV) for ell < 0.1 R:')
for R in [10, 50, 200]:
    row = []
    for f in dens:
        mm = (10.0 / (f * RHO_CBAR * MSUN_KPC3_GCM3 * SIG0 * R * 3.0857e21))**0.2
        row.append(mm)
    print(f'  R={R:4d} kpc: ' + '  '.join(f'{x:.2e}' for x in row))
# if rho_bar_c meant critical density
fac = (1/0.264)  # rho_crit / rho_cbar for Omega_c = 0.264
print(f'  (if rho_bar_c = critical density: rho x{fac:.2f}, m_min x{fac**-0.2:.3f})')

print('\nQ3: t_stop = ell/V vs runaway e-fold 1/Gamma (nu = 0.2) and oscillator period 2pi/sqrt(4piG rho nu):')
for f in dens:
    rho = f * RHO_CBAR
    Gam = np.sqrt(4 * np.pi * G * rho * 0.8); W = np.sqrt(4 * np.pi * G * rho)
    tP = 2 * np.pi / np.sqrt(4 * np.pi * G * rho * 0.2) * KPC_KMS_GYR
    print(f' rho={f:.0e}: 1/Gamma={KPC_KMS_GYR/Gam*1e3:.0f} Myr, P_osc={tP:.2f} Gyr, two-stream stable for V > 0.73 W R = {0.73*W:.2f} R km/s (R in kpc)')
    for m in [4e-3, 6e-3, 1e-2, 2e-2]:
        l = ell_kpc(rho, m)
        ts = [l / V * KPC_KMS_GYR * 1e3 for V in (100, 400)]
        print(f'    m={m:.0e}: t_stop = {ts[1]:9.3g} - {ts[0]:9.3g} Myr   ratio t_stop*Gamma = {ts[1]/1e3/KPC_KMS_GYR*Gam:.3g} - {ts[0]/1e3/KPC_KMS_GYR*Gam:.3g}')
# m where t_stop(V=100) = 1/Gamma  (worst case)
print('\nm where ell/V = 1/Gamma (V=100 km/s, nu=0.2):')
for f in dens:
    rho = f * RHO_CBAR; Gam = np.sqrt(4 * np.pi * G * rho * 0.8)
    # ell = V/Gamma -> m^5 = Gamma/(V rho sig0 conv)
    m = (Gam / (100 * rho * MSUN_KPC3_GCM3 * SIG0 * 3.0857e21))**0.2
    print(f'  rho={f:.0e} rhobar_c: m = {m:.2e} eV ; with V=400: {(Gam/(400*rho*MSUN_KPC3_GCM3*SIG0*3.0857e21))**0.2:.2e}')

print('\nCondensate / Bose checks:')
hbar = 1.0546e-27; hP = 6.626e-27; eVg = 1.783e-33
for m in [4e-3, 1e-2, 1.0, 1.8]:
    mg = m * eVg
    for V in [100, 400]:
        k = mg * V * 1e5 / hbar
        a = np.sqrt(SIG0 * m**5 * mg / (8 * np.pi))
        rho = 1e4 * RHO_CBAR * MSUN_KPC3_GCM3
        n = rho / mg
        # degeneracy of a thermalised normal component at sigma = V/2 (1D), n lambda_T^3
        sig = V / 2 * 1e5
        lamT = hP / (np.sqrt(2 * np.pi) * mg * sig)
        D = n * lamT**3
        print(f'  m={m:6.0e} V={V}: ka={k*a:.1e} (Born), n*lambda_T^3 (rho=1e4, sigma=V/2) = {D:.1e} -> normal fraction at equilibrium <= {min(1,2.612/D):.1e}')
# sound speed of condensate with the cohesion contact (c_s^2 = 4 pi G kappa rho), kappa = 0.1 kpc^2
for f in dens:
    cs = np.sqrt(4 * np.pi * G * 0.1 * f * RHO_CBAR)
    print(f'  c_s (rho={f:.0e}) = {cs:.2f} km/s -> V/c_s = {100/cs:.0f}-{400/cs:.0f}; mean-field deflection dV ~ c_s^2/V = {cs**2/100:.2e}-{cs**2/400:.2e} km/s')
