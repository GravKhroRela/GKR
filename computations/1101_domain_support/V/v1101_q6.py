"""Q6: charge-star offset in a merger of two polarisable galaxies; energy budget of the stopped charge."""
import sys; sys.path.insert(0, '.')
import numpy as np
from v1101_core import *

print('Offset: stars leave the stopped (merged) charge at V_rel/2 and climb a cored isothermal potential')
print('Phi = Vc^2/2 ln(1 + x^2/rc^2); x_max = rc sqrt(exp((V_rel/2)^2/Vc^2) - 1); also x ~ (V_rel/2) t_resp')
for Vc in [120, 180, 250]:
    for Vrel in [300, 450, 600]:
        q = np.exp((Vrel / 2)**2 / Vc**2) - 1
        xs = [rc * np.sqrt(q) for rc in (3, 10)]
        # time to reach x_max: integrate dt = dx / v
        rc = 5.0
        x = np.linspace(0, rc * np.sqrt(q) * 0.9999, 20000)
        v = np.sqrt(np.maximum((Vrel / 2)**2 - Vc**2 * np.log(1 + x**2 / rc**2), 1e-9))
        t = np.trapezoid(1 / v, x) * KPC_KMS_GYR * 1e3
        print(f'  Vc={Vc} Vrel={Vrel}: x_max = {xs[0]:.1f} (rc=3) - {xs[1]:.1f} (rc=10) kpc ; time to x_max (rc=5) = {t:.0f} Myr')
for tr in [18, 100, 300]:
    print(f'  charge response time {tr} Myr: offset ~ (V_rel/2) t = {150*tr/KPC_KMS_GYR/1e3:.1f} - {300*tr/KPC_KMS_GYR/1e3:.1f} kpc (V_rel 300-600)')

print('\nEnergy of the stopped charge: eps = V_rel^2/8 per unit mass (equal masses), ideal Bose gas below Tc:')
print('E/N = 0.770 kT (T/Tc)^1.5  -> sigma_T^5 = eps sigma_c^3 / 0.770, normal fraction f_n = (sigma_T/sigma_c)^3')
hbar = 1.0546e-27; eVg = 1.783e-33
rho = 1e4 * RHO_CBAR * MSUN_KPC3_GCM3
for m in [4e-3, 1e-2, 0.1, 1.0, 1.8]:
    mg = m * eVg; n = rho / mg
    sc2 = 2 * np.pi * hbar**2 / mg**2 * (n / 2.612)**(2 / 3)   # (cm/s)^2 = kTc/m
    sc = np.sqrt(sc2) / 1e5
    for Vrel in [300, 500]:
        eps = Vrel**2 / 8
        sT = (eps * sc**3 / 0.770)**0.2
        fn = (sT / sc)**3
        print(f'  m={m:6.0e} eV Vrel={Vrel}: sigma_c={sc:.2e} km/s, sigma_T={sT:.2e} km/s ({sT/2.998e5:.1e} c), f_n={fn:.1e}')
